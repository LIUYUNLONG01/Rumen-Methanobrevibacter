#!/usr/bin/env python3
from pathlib import Path
import argparse, csv
import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.spatial import cKDTree

VDW={"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80,"F":1.47,"CL":1.75,"BR":1.85,"I":1.98,"NI":1.63}
LABELS={"REP01":"paired MCRI","REP02":"paired MCRII","REP03":"C452A MCRII","REP04":"mcrDG-fusion MCRII","REP05":"MCRI-only","REP06":"MCRII-only"}
SPACING=0.25; SIZE=40.0; TARGET_R=1.0; LOCAL_R=13.5; COMMON=1.0

def elem(line):
    e=line[76:78].strip().upper()
    if e: return e
    s=''.join(c for c in line[12:16].strip() if c.isalpha()).upper()
    for x in ("CL","BR","NI"):
        if s.startswith(x): return x
    return s[:1]

def atoms(path, recs=("ATOM","HETATM")):
    out=[]
    for line in path.read_text().splitlines():
        if line[:6].strip() not in recs: continue
        e=elem(line)
        if e in ("H","D"): continue
        out.append(dict(record=line[:6].strip(),chain=line[21:22],resseq=line[22:26].strip(),
                        resname=line[17:20].strip(),name=line[12:16].strip(),element=e,
                        xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])))
    return out

def site_f430(path):
    a=[x for x in atoms(path,("HETATM",)) if x["resname"]=="F43" and x["chain"]=="H" and x["resseq"]=="700"]
    if len(a)!=62: raise RuntimeError(f"{path}: expected 62 F430 heavy atoms, found {len(a)}")
    ni=[x for x in a if x["element"]=="NI" or x["name"].upper()=="NI"]
    if len(ni)!=1: raise RuntimeError(f"{path}: expected one Ni")
    return a,ni[0]["xyz"]

def com_target(path):
    a=atoms(path)
    if len(a)!=7: raise RuntimeError(f"{path}: expected 7 COM heavy atoms")
    s2=[x for x in a if x["name"].upper()=="S2"]
    if len(s2)!=1: raise RuntimeError("COM S2 not uniquely identified")
    oxy=[x for x in a if x["element"]=="O"]; car=[x for x in a if x["element"]=="C"]
    c=min(car,key=lambda x:np.linalg.norm(x["xyz"]-s2[0]["xyz"]))
    return np.mean([s2[0]["xyz"]]+[x["xyz"] for x in oxy]+[c["xyz"]],axis=0)

def center_from_registry(path):
    t=pd.read_csv(path,sep="\t")
    r=t[(t.representative_id=="REP01")&(t.box_type=="calibration")].iloc[0]
    return np.array([float(r.center_x),float(r.center_y),float(r.center_z)])

def axes(center):
    n=int(round(SIZE/SPACING))+1
    return [np.linspace(center[i]-SIZE/2,center[i]+SIZE/2,n) for i in range(3)]

def flat_xyz(idx,ax):
    ny,nz=len(ax[1]),len(ax[2]); ix=idx//(ny*nz); rem=idx%(ny*nz); iy=rem//nz; iz=rem%nz
    return np.column_stack([ax[0][ix],ax[1][iy],ax[2][iz]])

def clearance(obs,ax):
    xyz=np.array([x["xyz"] for x in obs]); rad=np.array([VDW.get(x["element"],1.70) for x in obs])
    tree=cKDTree(xyz); shape=tuple(len(x) for x in ax); total=int(np.prod(shape)); out=np.empty(total,np.float32)
    k=min(24,len(obs))
    for start in range(0,total,200000):
        stop=min(start+200000,total); pts=flat_xyz(np.arange(start,stop,dtype=np.int64),ax)
        d,i=tree.query(pts,k=k,workers=-1)
        if k==1: d=d[:,None]; i=i[:,None]
        out[start:stop]=(d-rad[i]).min(axis=1).astype(np.float32)
    return out.reshape(shape)

def sphere_mask(ax,c,r):
    x=ax[0][:,None,None]-c[0]; y=ax[1][None,:,None]-c[1]; z=ax[2][None,None,:]-c[2]
    return x*x+y*y+z*z<=r*r

def boundary_labels(lbl):
    v=np.concatenate([lbl[0].ravel(),lbl[-1].ravel(),lbl[:,0].ravel(),lbl[:,-1].ravel(),lbl[:,:,0].ravel(),lbl[:,:,-1].ravel()])
    return set(int(x) for x in np.unique(v) if int(x)!=0)

def masks_at(clr,threshold,target,local):
    acc=clr>=threshold
    lbl,_=ndimage.label(acc,structure=ndimage.generate_binary_structure(3,3))
    tl=set(int(x) for x in np.unique(lbl[target]) if int(x)!=0)
    ol=sorted(tl & boundary_labels(lbl))
    open_mask=np.isin(lbl,np.array(ol,dtype=lbl.dtype))&local if ol else np.zeros_like(acc)
    local_mask=np.isin(lbl,np.array(sorted(tl),dtype=lbl.dtype))&local if (tl and not ol) else np.zeros_like(acc)
    return open_mask,local_mask,len(ol)

def local_zero(clr,target,local):
    acc=clr>=0.0; lbl,_=ndimage.label(acc,structure=ndimage.generate_binary_structure(3,3))
    tl=[int(x) for x in np.unique(lbl[target]) if int(x)!=0]
    if tl: return np.isin(lbl,np.array(tl,dtype=lbl.dtype))&local
    inds=np.argwhere(acc&local)
    if len(inds)==0: return np.zeros_like(acc)
    tc=np.argwhere(target).mean(axis=0); seed=inds[np.argmin(np.linalg.norm(inds-tc,axis=1))]
    return (lbl==int(lbl[tuple(seed)]))&local

def write_dx(path,data,ax):
    path.parent.mkdir(parents=True,exist_ok=True)
    nx,ny,nz=data.shape; vals=data.astype(np.float32).ravel(order="C")
    dx=float(ax[0][1]-ax[0][0]); dy=float(ax[1][1]-ax[1][0]); dz=float(ax[2][1]-ax[2][0])
    with path.open("w") as h:
        h.write(f"object 1 class gridpositions counts {nx} {ny} {nz}\n")
        h.write(f"origin {ax[0][0]:.6f} {ax[1][0]:.6f} {ax[2][0]:.6f}\n")
        h.write(f"delta {dx:.6f} 0 0\ndelta 0 {dy:.6f} 0\ndelta 0 0 {dz:.6f}\n")
        h.write(f"object 2 class gridconnections counts {nx} {ny} {nz}\n")
        h.write(f"object 3 class array type float rank 0 items {vals.size} data follows\n")
        for i in range(0,vals.size,3): h.write(" ".join(f"{x:.6f}" for x in vals[i:i+3])+"\n")
        h.write('attribute "dep" string "positions"\nobject "density" class field\n')
        h.write('component "positions" value 1\ncomponent "connections" value 2\ncomponent "data" value 3\n')

def smooth(mask):
    if not mask.any(): return mask.astype(np.float32)
    x=ndimage.gaussian_filter(mask.astype(np.float32),sigma=1.0)
    return x/x.max()

def main():
    p=argparse.ArgumentParser(); p.add_argument("--run-dir",required=True); p.add_argument("--outroot",required=True); p.add_argument("--representative-id",required=True)
    a=p.parse_args(); run=Path(a.run_dir); out=Path(a.outroot); rep=a.representative_id
    prot=run/"Figure6c_phase2c_geometry_robustness_v02"/"aligned_relaxed"/f"{rep}_protein_relaxed_aligned_v02.pdb"
    full=run/"results_pending"/"anchored_hexamers"/f"{rep}_anchored_A2B2G2.pdb"
    com=run/"Figure6c_phase2a_v03_catalyticS1"/"calibration_inputs"/"ligands"/"1MRO_site1_COM_reference_pose.pdb"
    box=run/"Figure6c_phase2a_v03_catalyticS1"/"source_data"/"Figure6c_docking_box_registry_v01.tsv"
    geom=run/"Figure6c_phase2c_geometry_robustness_v02"/"source_data"/"Figure6c_access_geometry_robustness_long_v02.tsv"
    for x in (prot,full,com,box,geom):
        if not x.is_file(): raise FileNotFoundError(x)
    pa=atoms(prot,("ATOM",)); fa,ni=site_f430(full); target=com_target(com); c=center_from_registry(box); ax=axes(c)
    lower=c-SIZE/2-4; upper=c+SIZE/2+4
    obs=[x for x in pa+fa if np.all(x["xyz"]>=lower) and np.all(x["xyz"]<=upper)]
    clr=clearance(obs,ax); tm=sphere_mask(ax,target,TARGET_R); lm=sphere_mask(ax,ni,LOCAL_R)
    gt=pd.read_csv(geom,sep="\t")
    r=gt[(gt.representative_id==rep)&(gt.grid_spacing_A==SPACING)&(gt.target_definition=="distal_group_centroid")].iloc[0]
    bott=float(r.base_maximum_connected_probe_radius_A)
    common_open,common_local,nopen=masks_at(clr,COMMON,tm,lm)
    local_probe=COMMON
    if not common_open.any() and not common_local.any():
        common_local=local_zero(clr,tm,lm); local_probe=0.0
    if bott>0: core,_,ncore=masks_at(clr,bott-1e-6,tm,lm)
    else: core=np.zeros_like(clr,dtype=bool); ncore=0
    mapdir=out/"maps"; audit=out/"audit_masks"; statedir=out/"per_state"
    for d in (mapdir,audit,statedir): d.mkdir(parents=True,exist_ok=True)
    rows=[]
    def save(name,mask,role,probe):
        if not mask.any(): return
        dx=mapdir/f"{rep}_{name}_v01.dx"; npz=audit/f"{rep}_{name}_raw_v01.npz"
        write_dx(dx,smooth(mask),ax); np.savez_compressed(npz,mask=mask.astype(np.uint8),x=ax[0],y=ax[1],z=ax[2])
        rows.append(dict(representative_id=rep,display_label=LABELS[rep],map_name=name,map_role=role,probe_radius_A=probe,raw_voxel_count=int(mask.sum()),render_dx=str(dx),raw_mask_npz=str(npz)))
    save("common_probe_1p0_open",common_open,"common_1.0A_target_to_exterior_path",COMMON)
    save("common_probe_local_closed",common_local,"closed_local_target_pocket" if local_probe==COMMON else "point_accessible_local_void_left_censored",local_probe)
    save("measured_bottleneck_core",core,"state_specific_measured_connected_core",bott)
    reg=pd.DataFrame(rows); reg.to_csv(statedir/f"{rep}_channel_map_registry_v01.tsv",sep="\t",index=False)
    summ=pd.DataFrame([dict(representative_id=rep,display_label=LABELS[rep],common_probe_A=COMMON,common_open_component_count=nopen,common_open_voxel_count=int(common_open.sum()),common_local_probe_A=local_probe,common_local_voxel_count=int(common_local.sum()),reported_bottleneck_A=bott,bottleneck_open_component_count=ncore,bottleneck_core_voxel_count=int(core.sum()),site1_Ni_x=ni[0],site1_Ni_y=ni[1],site1_Ni_z=ni[2],target_x=target[0],target_y=target[1],target_z=target[2])])
    summ.to_csv(statedir/f"{rep}_channel_map_summary_v01.tsv",sep="\t",index=False)
    if reg.empty or not (common_open.any() or common_local.any()) or (bool(core.any()) != bool(bott>0)):
        raise RuntimeError(f"{rep}: map QA failed")
    print(f"[PASS] {rep} real channel maps created")

if __name__=="__main__": main()
