from __future__ import annotations

import json
import math
import os
import shutil
import hashlib
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from Bio.PDB import PDBParser
from Bio import Align
from Bio.Align import substitution_matrices
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
UP = ROOT / 'inputs/upstream_root'
P10N = ROOT / 'inputs/upstream_root'

BLUE = '#3B6E9E'
ORANGE = '#D96B3B'
PURPLE = '#7B4FA3'
GREEN = '#2F8F7B'
GRAY = '#7C858C'
LIGHTGRAY = '#D9DEE2'
DARK = '#222A31'
RED = '#B43C4E'
GOLD = '#D19A2A'


def reset_dirs():
    # Preserve frozen inputs, scripts and documentation; regenerate derived outputs only.
    for rel in ['source_data','outputs/panels','QA']:
        p=ROOT/rel
        if p.exists():
            shutil.rmtree(p)
        p.mkdir(parents=True,exist_ok=True)
    (ROOT/'outputs').mkdir(parents=True,exist_ok=True)

def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def copy_inputs():
    # Inputs are frozen inside the package.
    return

def read_pdb(path: Path):
    parser=PDBParser(QUIET=True)
    structure=parser.get_structure(path.stem, str(path))
    chain=next(structure.get_chains())
    residues=[r for r in chain if r.id[0]==' ']
    seq=''.join(three_to_one(r.resname) for r in residues)
    ca=np.array([r['CA'].coord for r in residues], dtype=float)
    resid=[r.id[1] for r in residues]
    return structure, chain, residues, seq, ca, resid


def three_to_one(resname: str) -> str:
    table={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','SEC':'U'}
    return table.get(resname,'X')


def sequence_mapping(seq1: str, seq2: str) -> List[Tuple[int,int]]:
    aligner=Align.PairwiseAligner()
    aligner.mode='global'
    aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score=-10
    aligner.extend_gap_score=-0.5
    aln=aligner.align(seq1,seq2)[0]
    coords=aln.coordinates
    pairs=[]
    for k in range(coords.shape[1]-1):
        a0,a1=int(coords[0,k]),int(coords[0,k+1])
        b0,b1=int(coords[1,k]),int(coords[1,k+1])
        if (a1-a0)==(b1-b0) and (a1-a0)>0:
            pairs.extend((a0+i,b0+i) for i in range(a1-a0))
    return pairs


def kabsch(mobile: np.ndarray, target: np.ndarray):
    mc=mobile.mean(axis=0); tc=target.mean(axis=0)
    X=mobile-mc; Y=target-tc
    H=X.T@Y
    U,S,Vt=np.linalg.svd(H)
    R=Vt.T@U.T
    if np.linalg.det(R)<0:
        Vt[-1,:]*=-1
        R=Vt.T@U.T
    t=tc-mc@R
    return R,t


def transform_coords(coords, R,t):
    return coords@R+t


def apply_transform_to_residues(residues, R,t):
    out={}
    for r in residues:
        atoms={a.name: transform_coords(np.array([a.coord]),R,t)[0] for a in r}
        out[r.id[1]]=atoms
    return out


def equal_3d(ax, coords_list, pad=0.08):
    allc=np.concatenate(coords_list,axis=0)
    mins=allc.min(axis=0); maxs=allc.max(axis=0)
    center=(mins+maxs)/2
    radius=max(maxs-mins)/2*(1+pad)
    ax.set_xlim(center[0]-radius,center[0]+radius)
    ax.set_ylim(center[1]-radius,center[1]+radius)
    ax.set_zlim(center[2]-radius,center[2]+radius)
    try: ax.set_box_aspect((1,1,1))
    except Exception: pass


def clean3d(ax):
    ax.set_axis_off()
    ax.grid(False)


def plot_trace(ax, coords, color, lw=2.5, alpha=1, label=None):
    ax.plot(coords[:,0],coords[:,1],coords[:,2], color=color, lw=lw, alpha=alpha, label=label, solid_capstyle='round')


def plot_residue_sidechain(ax, atoms: Dict[str,np.ndarray], color, alpha=1.0, size=30):
    bonds=[('CA','CB'),('CB','SG'),('N','CA'),('CA','C')]
    for a,b in bonds:
        if a in atoms and b in atoms:
            p,q=atoms[a],atoms[b]
            ax.plot([p[0],q[0]],[p[1],q[1]],[p[2],q[2]],color=color,lw=2,alpha=alpha)
    if 'SG' in atoms:
        p=atoms['SG']; ax.scatter([p[0]],[p[1]],[p[2]],s=size,color='#D4A017',edgecolor='black',linewidth=0.4,depthshade=True,zorder=8)
    if 'CA' in atoms:
        p=atoms['CA']; ax.scatter([p[0]],[p[1]],[p[2]],s=size*0.45,color=color,edgecolor='white',linewidth=0.3,depthshade=True,zorder=7)


def prepare_source_data():
    # reference pair
    pair=pd.read_csv(UP/'04_structure_analysis/same_genome_canonical_linked_structure_pairs_v03.tsv',sep='\t')
    ref=pair[(pair['CANONICAL']=='CANONICAL__HYPA_CANON_HAP0041')&(pair['LINKED']=='LINKED__HYPA_LINKED_HAP0007')].iloc[0]
    qa=pd.read_csv(UP/'04_structure_analysis/HypA_structure_model_QA_and_metal_geometry_v01.tsv',sep='\t')
    qa_ref=qa[qa['structure_query_id'].isin(['CANONICAL__HYPA_CANON_HAP0041','LINKED__HYPA_LINKED_HAP0007'])]
    ref_rows=[]
    for _,r in qa_ref.iterrows():
        ref_rows.append({
            'structure_query_id':r.structure_query_id,
            'paralog_class':r.paralog_class,
            'haplotype_id':r.haplotype_id,
            'sequence_length_aa':r.sequence_length_aa,
            'mean_pLDDT':r.mean_pLDDT,
            'pTM':r.pTM,
            'rank1_Cys_SASA_A2':r.cysteine_mean_residue_SASA,
            'rank1_quartet_max_distance_A':r.quartet_max_distance_A,
            'quartet_positions':r.best_quartet_positions,
            'pair_sequence_identity':ref.canonical_linked_sequence_identity,
            'pair_core_CA_RMSD_A':ref.core_CA_RMSD_A,
            'pair_core_fraction':ref.core_fraction,
        })
    pd.DataFrame(ref_rows).to_csv(ROOT/'source_data/Figure4ab_reference_pair_source_data_v01.tsv',sep='\t',index=False)

    # RMSD distribution
    rms=pd.read_csv(UP/'04_structure_analysis/HypA_pairwise_structure_RMSD_v03.tsv',sep='\t')
    if 'global_fold_summary_include' in rms.columns:
        rms=rms[rms['global_fold_summary_include'].astype(str).str.lower().isin(['true','1'])].copy()
    rms.to_csv(ROOT/'source_data/Figure4c_pairwise_core_RMSD_source_data_v01.tsv',sep='\t',index=False)
    summ=pd.read_csv(UP/'04_structure_analysis/HypA_structure_RMSD_summary_v03.tsv',sep='\t')
    summ.to_csv(ROOT/'source_data/Figure4c_RMSD_summary_v01.tsv',sep='\t',index=False)

    # paired values joined from ensemble
    deltas=pd.read_csv(UP/'04_structure_analysis/unique_paired_HypA_5model_feature_deltas_v03.tsv',sep='\t')
    ens=pd.read_csv(UP/'04_structure_analysis/HypA_5model_ensemble_stability_v03.tsv',sep='\t')
    em=ens.set_index('structure_query_id')
    rows=[]
    for i,r in deltas.iterrows():
        c=em.loc[r.CANONICAL]; l=em.loc[r.LINKED]
        rows.append({
            'pair_index':i+1,
            'canonical_id':r.CANONICAL,
            'linked_id':r.LINKED,
            'canonical_median_Cys_SASA_A2':c.median_Cys_SASA,
            'linked_median_Cys_SASA_A2':l.median_Cys_SASA,
            'delta_Cys_SASA_A2':r.delta_linked_minus_canonical_Cys_SASA,
            'canonical_median_quartet_max_distance_A':c.median_quartet_max_distance_A,
            'linked_median_quartet_max_distance_A':l.median_quartet_max_distance_A,
            'delta_quartet_max_distance_A':r.delta_linked_minus_canonical_quartet_max_distance_A,
            'includes_HAP0036':bool(c.exclude_from_global_fold_summary) or bool(l.exclude_from_global_fold_summary),
        })
    pd.DataFrame(rows).to_csv(ROOT/'source_data/Figure4d_paired_Cys_features_v01.tsv',sep='\t',index=False)

    # fixed shifts + reference mapping
    shifts=pd.read_csv(UP/'04_structure_analysis/paired_fixed_amino_acid_shifts_v01.tsv',sep='\t')
    fasta={rec.id:str(rec.seq) for rec in SeqIO.parse(UP/'02_sequence_analysis/paired_HypA_15_unique_haplotypes_alignment_v01.faa','fasta')}
    refaln=fasta['CANONICAL__HYPA_CANON_HAP0041']
    posmap={}
    rp=0
    for ap,ch in enumerate(refaln, start=1):
        if ch!='-': rp+=1
        if ch!='-': posmap[ap]=rp
    shifts['reference_HAP0041_residue']=shifts['alignment_position_1based'].map(posmap)
    def cat(row):
        if row['canonical_consensus']=='C' or row['linked_consensus']=='C': return 'Cys change'
        charged=set('DEKR')
        if (row['canonical_consensus'] in charged)!=(row['linked_consensus'] in charged): return 'Charge change'
        if row['alignment_position_1based'] in [43,46,48,52,68,71,101]: return 'Priority shift'
        return 'Other shift'
    shifts['category']=shifts.apply(cat,axis=1)
    shifts['priority']=shifts['alignment_position_1based'].isin([43,46,48,52,68,71,101])
    shifts['shift_label']=shifts['canonical_consensus']+shifts['alignment_position_1based'].astype(str)+shifts['linked_consensus']
    shifts.to_csv(ROOT/'source_data/Figure4e_fixed_shifts_source_data_v01.tsv',sep='\t',index=False)

    key=pd.read_csv(UP/'05_summary/phase10m_key_findings_v03.tsv',sep='\t')
    key.to_csv(ROOT/'source_data/Figure4_key_findings_v01.tsv',sep='\t',index=False)

    registry=pd.read_csv(UP/'01_inputs/paired_HypA_15_structure_query_registry_v01.tsv',sep='\t')
    registry.to_csv(ROOT/'source_data/Figure4_structure_query_registry_v01.tsv',sep='\t',index=False)


def render_figure():
    mpl.rcParams.update({
        'font.family':'sans-serif',
        'font.sans-serif':['Arial','Arimo','DejaVu Sans'],
        'font.size':8.4,
        'axes.titlesize':10.0,
        'axes.labelsize':8.6,
        'xtick.labelsize':7.4,
        'ytick.labelsize':7.4,
        'pdf.fonttype':42,
        'ps.fonttype':42,
        'svg.fonttype':'none',
        'axes.linewidth':0.7,
    })
    # structures and alignment
    cp=ROOT/'inputs/selected_rank1_models/CANONICAL__HYPA_CANON_HAP0041_rank1.pdb'
    lp=ROOT/'inputs/selected_rank1_models/LINKED__HYPA_LINKED_HAP0007_rank1.pdb'
    cs,cchain,cres,cseq,cca,cids=read_pdb(cp)
    ls,lchain,lres,lseq,lca,lids=read_pdb(lp)
    pairs=sequence_mapping(cseq,lseq)
    ci=np.array([a for a,b in pairs]); li=np.array([b for a,b in pairs])
    R,t=kabsch(lca[li],cca[ci])
    lca_t=transform_coords(lca,R,t)
    c_atom={r.id[1]:{a.name:a.coord.copy() for a in r} for r in cres}
    l_atom=apply_transform_to_residues(lres,R,t)

    fig=plt.figure(figsize=(7.2,8.0), constrained_layout=False)
    gs=GridSpec(3,2,figure=fig,height_ratios=[1.05,0.92,1.05],width_ratios=[1,1],hspace=0.30,wspace=0.24,left=0.07,right=0.98,top=0.94,bottom=0.06)
    fig.suptitle('MCRII-linked HypA retains the global fold but increases predicted Cys-region exposure',x=0.5,y=0.984,fontsize=11.6,fontweight='bold')

    # a overlay
    axa=fig.add_subplot(gs[0,0],projection='3d')
    plot_trace(axa,cca,BLUE,lw=3,label='Canonical HAP0041')
    plot_trace(axa,lca_t,ORANGE,lw=3,label='Linked HAP0007')
    for rp in [73,76,96,99]:
        if rp in c_atom and 'SG' in c_atom[rp]:
            p=c_atom[rp]['SG']; axa.scatter([p[0]],[p[1]],[p[2]],s=22,color=BLUE,edgecolor='white',linewidth=.4)
    for rp in [73,76,95,98]:
        if rp in l_atom and 'SG' in l_atom[rp]:
            p=l_atom[rp]['SG']; axa.scatter([p[0]],[p[1]],[p[2]],s=22,color=ORANGE,edgecolor='white',linewidth=.4)
    equal_3d(axa,[cca,lca_t],0.03); clean3d(axa); axa.view_init(elev=18,azim=-55)
    axa.set_title('a  Reference-pair structural overlay',loc='left',fontweight='bold',pad=5)
    axa.legend(loc='lower left',bbox_to_anchor=(-0.02,-0.01),frameon=False,fontsize=7.2,handlelength=1.5)
    axa.text2D(0.02,0.96,'47.9% sequence identity\ncore Cα RMSD = 1.59 Å\n92.4% aligned core',transform=axa.transAxes,va='top',fontsize=7.4,color=DARK,bbox=dict(boxstyle='round,pad=0.25',fc='white',ec=LIGHTGRAY,lw=.6,alpha=.9))

    # b two mini 3d axes nested
    axb_frame=fig.add_subplot(gs[0,1]); axb_frame.axis('off'); axb_frame.set_title('b  Conserved Cys-rich core',loc='left',fontweight='bold',pad=5)
    sub=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[0,1],wspace=0.02)
    axbc=fig.add_subplot(sub[0,0],projection='3d'); axbl=fig.add_subplot(sub[0,1],projection='3d')
    csel=np.array([c_atom[r]['CA'] for r in range(66,106) if r in c_atom and 'CA' in c_atom[r]])
    lsel=np.array([l_atom[r]['CA'] for r in range(66,106) if r in l_atom and 'CA' in l_atom[r]])
    plot_trace(axbc,csel,BLUE,lw=2.3)
    for r in [73,76,96,99]:
        if r in c_atom: plot_residue_sidechain(axbc,c_atom[r],BLUE,size=34)
    plot_trace(axbl,lsel,ORANGE,lw=2.3)
    for r in [73,76,95,98]:
        if r in l_atom: plot_residue_sidechain(axbl,l_atom[r],ORANGE,size=34)
    equal_3d(axbc,[csel],0.3); equal_3d(axbl,[lsel],0.3)
    for ax in (axbc,axbl): clean3d(ax); ax.view_init(elev=15,azim=-50)
    axbc.text2D(.05,.94,'Canonical\nC73/C76/C96/C99',transform=axbc.transAxes,va='top',color=BLUE,fontweight='bold',fontsize=7.4)
    axbl.text2D(.05,.94,'Linked\nC73/C76/C95/C98',transform=axbl.transAxes,va='top',color=ORANGE,fontweight='bold',fontsize=7.4)
    axb_frame.text(.5,.02,'Rank-1 apo AlphaFold2-ptm models; metal identity and occupancy unresolved',ha='center',va='bottom',fontsize=6.8,color=GRAY,transform=axb_frame.transAxes)

    # c boxplot
    axc=fig.add_subplot(gs[1,0])
    rms=pd.read_csv(ROOT/'source_data/Figure4c_pairwise_core_RMSD_source_data_v01.tsv',sep='\t')
    order=['WITHIN_CANONICAL','WITHIN_LINKED','BETWEEN_PARALOGS']
    labels=['Within\ncanonical','Within\nlinked','Between\nparalogs']
    colors=[BLUE,ORANGE,GRAY]
    vals=[rms.loc[rms.comparison_class==o,'core_CA_RMSD_A'].dropna().values for o in order]
    bp=axc.boxplot(vals,positions=[1,2,3],widths=.55,showfliers=False,patch_artist=True,medianprops=dict(color='black',lw=1.2),whiskerprops=dict(lw=.8),capprops=dict(lw=.8))
    for patch,col in zip(bp['boxes'],colors): patch.set_facecolor(col); patch.set_alpha(.22); patch.set_edgecolor(col)
    rng=np.random.default_rng(20260731)
    for i,(v,col) in enumerate(zip(vals,colors),1):
        jitter=rng.normal(i,.055,len(v)); axc.scatter(jitter,v,s=10,color=col,alpha=.65,edgecolor='none')
    axc.set_xticks([1,2,3],labels); axc.set_ylabel('Structural-core Cα RMSD (Å)')
    axc.set_title('c  Core structural divergence',loc='left',fontweight='bold',fontsize=9.6)
    axc.spines[['top','right']].set_visible(False); axc.grid(axis='y',color='#E8EBED',lw=.5)
    meds=[np.median(v) for v in vals]
    axc.text(.02,.96,'Medians: '+', '.join(f'{x:.2f}' for x in meds)+' Å',transform=axc.transAxes,va='top',fontsize=7.7)

    # d paired SASA
    axd=fig.add_subplot(gs[1,1])
    pf=pd.read_csv(ROOT/'source_data/Figure4d_paired_Cys_features_v01.tsv',sep='\t')
    for _,r in pf.iterrows():
        marker='s' if r.includes_HAP0036 else 'o'
        ec=GRAY if r.includes_HAP0036 else 'white'
        axd.plot([0,1],[r.canonical_median_Cys_SASA_A2,r.linked_median_Cys_SASA_A2],color='#BFC5C9',lw=.9,zorder=1)
        axd.scatter([0],[r.canonical_median_Cys_SASA_A2],s=28,color=BLUE,marker=marker,edgecolor=ec,linewidth=.7,zorder=2)
        axd.scatter([1],[r.linked_median_Cys_SASA_A2],s=28,color=ORANGE,marker=marker,edgecolor=ec,linewidth=.7,zorder=2)
    axd.set_xlim(-.35,1.35); axd.set_xticks([0,1],['Canonical','Linked']); axd.set_ylabel('Median Cys-residue SASA (Å²)')
    axd.set_title('d  Paired Cys-region exposure',loc='left',fontweight='bold',fontsize=9.6)
    axd.spines[['top','right']].set_visible(False); axd.grid(axis='y',color='#E8EBED',lw=.5)
    axd.text(.02,.96,'Median paired Δ = +7.25 Å²\nExploratory paired Wilcoxon P = 0.0156',transform=axd.transAxes,va='top',fontsize=7.6)
    axd.text(.98,.04,'Square marker: HAP0036 extension anomaly',transform=axd.transAxes,ha='right',fontsize=6.6,color=GRAY)

    # e split structure + lollipop
    sube=GridSpecFromSubplotSpec(1,2,subplot_spec=gs[2,:],width_ratios=[.85,1.65],wspace=.10)
    axe3=fig.add_subplot(sube[0,0],projection='3d')
    shifts=pd.read_csv(ROOT/'source_data/Figure4e_fixed_shifts_source_data_v01.tsv',sep='\t')
    plot_trace(axe3,cca,'#AEB5BA',lw=2.7)
    category_colors={'Charge change':PURPLE,'Cys change':GREEN,'Priority shift':GOLD,'Other shift':GRAY}
    for _,r in shifts.iterrows():
        rp=r.reference_HAP0041_residue
        if pd.notna(rp) and int(rp) in c_atom and 'CA' in c_atom[int(rp)]:
            p=c_atom[int(rp)]['CA']; col=category_colors.get(r.category,GRAY)
            axe3.scatter([p[0]],[p[1]],[p[2]],s=30 if r.priority else 16,color=col,edgecolor='white',linewidth=.35)
    equal_3d(axe3,[cca],0.03); clean3d(axe3); axe3.view_init(elev=20,azim=-55)
    axe3.set_title('e  Fixed shifts and structural localization',loc='left',fontweight='bold',pad=5,fontsize=9.6)

    axel=fig.add_subplot(sube[0,1])
    for _,r in shifts.iterrows():
        x=r.alignment_position_1based; col=category_colors.get(r.category,GRAY)
        h=1.0 if r.priority else .62
        axel.vlines(x,0,h,color=col,lw=1.25)
        axel.scatter([x],[h],s=30 if r.priority else 18,color=col,zorder=3)
        rot=90 if r.priority else 90
        axel.text(x,h+.04,r.shift_label,ha='center',va='bottom',rotation=rot,fontsize=6.3,fontweight='bold' if r.priority else 'normal',color=DARK)
    axel.axhline(0,color=DARK,lw=.8); axel.set_xlim(0,126); axel.set_ylim(-.08,1.45); axel.set_xlabel('Multiple-sequence-alignment position'); axel.set_yticks([])
    axel.spines[['left','right','top']].set_visible(False)
    handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor=v,label=k,markersize=5) for k,v in category_colors.items()]
    axel.legend(handles=handles,loc='upper right',bbox_to_anchor=(1.0,1.01),frameon=False,ncol=2,fontsize=6.3,columnspacing=.7,handletextpad=.25)
    axel.text(.01,.98,'Priority: Q43K, F46Y, L48F, C52S, I68T, E71K, E101G',transform=axel.transAxes,va='top',fontsize=6.8)

    # panel label positioning already in title; save
    for ext in ['pdf','svg','png']:
        dpi=600 if ext=='png' else None
        fig.savefig(ROOT/f'outputs/Figure4_HypA_structural_divergence_v01.{ext}',dpi=dpi,bbox_inches='tight',facecolor='white')
    fig.savefig(ROOT/'outputs/Figure4_HypA_structural_divergence_v01_preview.png',dpi=180,bbox_inches='tight',facecolor='white')

    # independent panels by crop via re-rendering simple figures not needed; save full axes screenshots from PDF difficult. Make separate c/d/e data plots and structure images using bbox.
    # Save panel a and b as separate minimal figures
    make_panel_a(cp,lp,ROOT/'outputs/panels/Figure4a_reference_overlay_v01.png')
    make_panel_b(cp,lp,ROOT/'outputs/panels/Figure4b_Cys_core_v01.png')
    make_panel_c(ROOT/'outputs/panels/Figure4c_RMSD_v01.png')
    make_panel_d(ROOT/'outputs/panels/Figure4d_Cys_SASA_v01.png')
    make_panel_e(cp,ROOT/'outputs/panels/Figure4e_fixed_shifts_v01.png')
    plt.close(fig)


def make_panel_a(cp,lp,out):
    cs,cchain,cres,cseq,cca,cids=read_pdb(cp); ls,lchain,lres,lseq,lca,lids=read_pdb(lp)
    pairs=sequence_mapping(cseq,lseq); ci=np.array([a for a,b in pairs]); li=np.array([b for a,b in pairs]); R,t=kabsch(lca[li],cca[ci]); lca=transform_coords(lca,R,t)
    fig=plt.figure(figsize=(4,3.5)); ax=fig.add_subplot(111,projection='3d'); plot_trace(ax,cca,BLUE,3,label='Canonical'); plot_trace(ax,lca,ORANGE,3,label='Linked'); equal_3d(ax,[cca,lca]); clean3d(ax); ax.view_init(18,-55); ax.legend(frameon=False,loc='lower left'); fig.savefig(out,dpi=300,bbox_inches='tight'); plt.close(fig)

def make_panel_b(cp,lp,out):
    cs,cchain,cres,cseq,cca,cids=read_pdb(cp); ls,lchain,lres,lseq,lca,lids=read_pdb(lp)
    pairs=sequence_mapping(cseq,lseq); ci=np.array([a for a,b in pairs]); li=np.array([b for a,b in pairs]); R,t=kabsch(lca[li],cca[ci]); lat=apply_transform_to_residues(lres,R,t); cat={r.id[1]:{a.name:a.coord.copy() for a in r} for r in cres}
    fig=plt.figure(figsize=(6,3)); gs=GridSpec(1,2,figure=fig,wspace=.02)
    for ax,atoms,rs,col,title in [(fig.add_subplot(gs[0,0],projection='3d'),cat,[73,76,96,99],BLUE,'Canonical'),(fig.add_subplot(gs[0,1],projection='3d'),lat,[73,76,95,98],ORANGE,'Linked')]:
        sel=np.array([atoms[r]['CA'] for r in range(66,106) if r in atoms and 'CA' in atoms[r]]); plot_trace(ax,sel,col,2.5)
        for r in rs: plot_residue_sidechain(ax,atoms[r],col,size=35)
        equal_3d(ax,[sel],.3); clean3d(ax); ax.view_init(15,-50); ax.set_title(title,color=col,fontweight='bold')
    fig.savefig(out,dpi=300,bbox_inches='tight'); plt.close(fig)

def make_panel_c(out):
    rms=pd.read_csv(ROOT/'source_data/Figure4c_pairwise_core_RMSD_source_data_v01.tsv',sep='\t'); order=['WITHIN_CANONICAL','WITHIN_LINKED','BETWEEN_PARALOGS']; cols=[BLUE,ORANGE,GRAY]
    fig,ax=plt.subplots(figsize=(4.2,3.4)); vals=[rms.loc[rms.comparison_class==o,'core_CA_RMSD_A'].values for o in order]; bp=ax.boxplot(vals,patch_artist=True,showfliers=False)
    for p,c in zip(bp['boxes'],cols): p.set_facecolor(c); p.set_alpha(.25)
    rng=np.random.default_rng(1)
    for i,(v,c) in enumerate(zip(vals,cols),1): ax.scatter(rng.normal(i,.05,len(v)),v,s=10,color=c,alpha=.6)
    ax.set_xticks([1,2,3],['Within\ncanonical','Within\nlinked','Between\nparalogs']); ax.set_ylabel('Core Cα RMSD (Å)'); ax.spines[['top','right']].set_visible(False); fig.savefig(out,dpi=300,bbox_inches='tight'); plt.close(fig)

def make_panel_d(out):
    pf=pd.read_csv(ROOT/'source_data/Figure4d_paired_Cys_features_v01.tsv',sep='\t'); fig,ax=plt.subplots(figsize=(4.2,3.4))
    for _,r in pf.iterrows(): ax.plot([0,1],[r.canonical_median_Cys_SASA_A2,r.linked_median_Cys_SASA_A2],color='#C1C6CA',lw=.9); ax.scatter([0],[r.canonical_median_Cys_SASA_A2],color=BLUE,s=25); ax.scatter([1],[r.linked_median_Cys_SASA_A2],color=ORANGE,s=25)
    ax.set_xticks([0,1],['Canonical','Linked']); ax.set_ylabel('Median Cys SASA (Å²)'); ax.spines[['top','right']].set_visible(False); fig.savefig(out,dpi=300,bbox_inches='tight'); plt.close(fig)

def make_panel_e(cp,out):
    cs,cchain,cres,cseq,cca,cids=read_pdb(cp); cat={r.id[1]:{a.name:a.coord.copy() for a in r} for r in cres}; shifts=pd.read_csv(ROOT/'source_data/Figure4e_fixed_shifts_source_data_v01.tsv',sep='\t'); cc={'Charge change':PURPLE,'Cys change':GREEN,'Priority shift':GOLD,'Other shift':GRAY}
    fig=plt.figure(figsize=(6,3)); gs=GridSpec(1,2,figure=fig,width_ratios=[1,1.7],wspace=.1); ax=fig.add_subplot(gs[0,0],projection='3d'); plot_trace(ax,cca,'#B0B7BC',2.5)
    for _,r in shifts.iterrows():
        if pd.notna(r.reference_HAP0041_residue) and int(r.reference_HAP0041_residue) in cat:
            p=cat[int(r.reference_HAP0041_residue)]['CA']; ax.scatter([p[0]],[p[1]],[p[2]],s=28 if r.priority else 16,color=cc.get(r.category,GRAY))
    equal_3d(ax,[cca]); clean3d(ax); ax.view_init(20,-55)
    al=fig.add_subplot(gs[0,1]);
    for _,r in shifts.iterrows():
        x=r.alignment_position_1based; col=cc.get(r.category,GRAY); h=1 if r.priority else .6; al.vlines(x,0,h,color=col); al.scatter(x,h,s=25 if r.priority else 15,color=col); al.text(x,h+.03,r.shift_label,rotation=90,ha='center',va='bottom',fontsize=6)
    al.axhline(0,color=DARK,lw=.7); al.set_xlim(0,126); al.set_ylim(-.05,1.4); al.set_yticks([]); al.spines[['top','right','left']].set_visible(False); al.set_xlabel('Alignment position'); fig.savefig(out,dpi=300,bbox_inches='tight'); plt.close(fig)


def write_scripts_docs():
    # Scripts and documentation are frozen in the distributed package.
    return

def validate():
    checks=[]
    def add(name,ok,value=''):
        checks.append({'check':name,'status':'PASS' if ok else 'FAIL','value':value})
    add('rank1_PDB_count',len(list((ROOT/'inputs/selected_rank1_models').glob('*.pdb')))==15,len(list((ROOT/'inputs/selected_rank1_models').glob('*.pdb'))))
    rms=pd.read_csv(ROOT/'source_data/Figure4c_pairwise_core_RMSD_source_data_v01.tsv',sep='\t')
    add('RMSD_groups',set(rms.comparison_class)=={'WITHIN_CANONICAL','WITHIN_LINKED','BETWEEN_PARALOGS'},','.join(sorted(rms.comparison_class.unique())))
    pf=pd.read_csv(ROOT/'source_data/Figure4d_paired_Cys_features_v01.tsv',sep='\t')
    add('unique_pair_count',len(pf)==8,len(pf))
    add('median_delta_Cys_SASA',abs(pf.delta_Cys_SASA_A2.median()-7.24630588026473)<1e-6,pf.delta_Cys_SASA_A2.median())
    sh=pd.read_csv(ROOT/'source_data/Figure4e_fixed_shifts_source_data_v01.tsv',sep='\t')
    add('fixed_shift_count',len(sh)==16,len(sh))
    for ext in ['pdf','svg','png']:
        p=ROOT/f'outputs/Figure4_HypA_structural_divergence_v01.{ext}'
        add(f'output_{ext}',p.exists() and p.stat().st_size>1000,p.stat().st_size if p.exists() else 0)
    add('panel_png_count',len(list((ROOT/'outputs/panels').glob('*.png')))==5,len(list((ROOT/'outputs/panels').glob('*.png'))))
    pd.DataFrame(checks).to_csv(ROOT/'QA/Figure4_final_validation_v01.tsv',sep='\t',index=False)
    if any(c['status']=='FAIL' for c in checks): raise RuntimeError('Validation failed')
    # manifests
    rows=[]
    for p in sorted(ROOT.rglob('*')):
        if p.is_file() and 'QA/Figure4_file_manifest_v01.tsv' not in str(p): rows.append({'relative_path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha256(p)})
    pd.DataFrame(rows).to_csv(ROOT/'QA/Figure4_file_manifest_v01.tsv',sep='\t',index=False)


def main():
    reset_dirs(); copy_inputs(); prepare_source_data(); render_figure(); write_scripts_docs(); validate()
    print(ROOT)

if __name__=='__main__': main()
