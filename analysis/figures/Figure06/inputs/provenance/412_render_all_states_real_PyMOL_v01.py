#!/usr/bin/env python3
from pathlib import Path
import csv, os
from pymol import cmd

RUN=Path(os.environ["RUN_DIR"]); OUT=Path(os.environ["OUTROOT"])
REPS=["REP01","REP02","REP03","REP04","REP05","REP06"]
STATE_COLORS={"REP01":(0.23,0.30,0.62),"REP02":(0.38,0.70,0.46),"REP03":(0.48,0.75,0.42),
              "REP04":(0.95,0.57,0.12),"REP05":(0.16,0.64,0.65),"REP06":(0.20,0.42,0.78)}
SELFILE=OUT/"source_data"/"Figure6cd_gate_render_selections_v01.tsv"
RENDER=OUT/"rendered_states"; SESS=OUT/"sessions"; MAPS=OUT/"maps"
RENDER.mkdir(parents=True,exist_ok=True); SESS.mkdir(parents=True,exist_ok=True)
if not SELFILE.is_file(): raise FileNotFoundError(SELFILE)

rows=list(csv.DictReader(SELFILE.open(),delimiter="\t"))

def global_settings():
    cmd.set("orthoscopic",1); cmd.set("ray_opaque_background",1); cmd.bg_color("white")
    cmd.set("antialias",2); cmd.set("ray_shadows",0); cmd.set("ambient",0.48); cmd.set("direct",0.52)
    cmd.set("specular",0.18); cmd.set("shininess",18); cmd.set("depth_cue",0); cmd.set("fog",0)
    cmd.set("cartoon_fancy_helices",1); cmd.set("cartoon_smooth_loops",1); cmd.set("surface_quality",1)
    cmd.set("mesh_quality",2); cmd.set("stick_radius",0.18); cmd.set("sphere_scale",0.26)
    cmd.set("transparency_mode",2); cmd.set("ray_trace_mode",1); cmd.set("ray_trace_gain",0.08)
    cmd.set("ray_trace_color","gray70")
    colors={"mcr_alpha":(0.72,0.78,0.84),"mcr_beta":(0.86,0.78,0.66),"mcr_gamma":(0.62,0.74,0.72),
            "surface_gray":(0.88,0.89,0.90),"f430_gold":(0.92,0.56,0.05),"ni_dark":(0.38,0.22,0.08),
            "gate_magenta":(0.78,0.08,0.42),"state_teal":(0.00,0.52,0.55),
            "common_channel":(0.42,0.78,0.88),"closed_mesh":(0.30,0.43,0.70)}
    for name,rgb in colors.items(): cmd.set_color(name,list(rgb))
    for rep,rgb in STATE_COLORS.items(): cmd.set_color(rep+"_core",list(rgb))

def setup(rep):
    prot=RUN/"Figure6c_phase2c_geometry_robustness_v02"/"aligned_relaxed"/f"{rep}_protein_relaxed_aligned_v02.pdb"
    full=RUN/"results_pending"/"anchored_hexamers"/f"{rep}_anchored_A2B2G2.pdb"
    for p in (prot,full):
        if not p.is_file(): raise FileNotFoundError(p)
    cmd.load(str(prot),"prot"); cmd.load(str(full),"cof_source")
    cmd.remove("cof_source and not (resn F43 and chain H and resi 700)")
    cmd.hide("everything","all"); cmd.show("cartoon","prot")
    cmd.color("mcr_alpha","prot and (chain A or chain D)")
    cmd.color("mcr_beta","prot and (chain B or chain E)")
    cmd.color("mcr_gamma","prot and (chain C or chain F)")
    cmd.select("f430","cof_source and resn F43 and chain H and resi 700")
    cmd.show("sticks","f430"); cmd.color("f430_gold","f430")
    cmd.select("f430_ni","f430 and (name NI or elem NI)")
    cmd.show("spheres","f430_ni"); cmd.color("ni_dark","f430_ni"); cmd.set("sphere_scale",0.38,"f430_ni")
    cmd.select("pocket_shell","prot within 14.0 of f430")
    cmd.show("surface","pocket_shell"); cmd.color("surface_gray","pocket_shell"); cmd.set("transparency",0.58,"pocket_shell")
    shared=[]; diff=[]
    for r in rows:
        if r["representative_id"]!=rep: continue
        s=f"(prot and chain {r['chain']} and resi {r['resseq']} and resn {r['resname']})"
        (shared if r["category"]=="shared_gate_scaffold" else diff).append(s)
    if shared:
        cmd.select("shared_gates"," or ".join(shared)); cmd.show("sticks","shared_gates"); cmd.color("gate_magenta","shared_gates")
        cmd.select("shared_gate_markers","shared_gates and name CA"); cmd.show("spheres","shared_gate_markers")
        cmd.color("gate_magenta","shared_gate_markers"); cmd.set("sphere_scale",0.23,"shared_gate_markers")
    else: cmd.select("shared_gates","none")
    if diff:
        cmd.select("difference_gates"," or ".join(diff)); cmd.show("sticks","difference_gates"); cmd.color("state_teal","difference_gates")
        cmd.select("difference_gate_markers","difference_gates and name CA"); cmd.show("spheres","difference_gate_markers")
        cmd.color("state_teal","difference_gate_markers"); cmd.set("sphere_scale",0.31,"difference_gate_markers")
    else: cmd.select("difference_gates","none")
    common=MAPS/f"{rep}_common_probe_1p0_open_v01.dx"
    local=MAPS/f"{rep}_common_probe_local_closed_v01.dx"
    core=MAPS/f"{rep}_measured_bottleneck_core_v01.dx"
    if common.is_file():
        cmd.load(str(common),"map_common"); cmd.isosurface("surf_common","map_common",0.45)
        cmd.color("common_channel","surf_common"); cmd.set("transparency",0.48,"surf_common")
    if local.is_file():
        cmd.load(str(local),"map_local"); cmd.isomesh("mesh_local","map_local",0.45)
        cmd.color("closed_mesh","mesh_local"); cmd.set("mesh_width",1.8,"mesh_local")
    if core.is_file():
        cmd.load(str(core),"map_core"); cmd.isosurface("surf_core","map_core",0.45)
        cmd.color(rep+"_core","surf_core"); cmd.set("transparency",0.10,"surf_core")
    if rep=="REP01":
        tsv=RUN/"Figure6c_phase2d_gate_attribution_v01"/"source_data"/"Figure6c_gate_state_summary_v01.tsv"
        rec=next(x for x in csv.DictReader(tsv.open(),delimiter="\t") if x["representative_id"]=="REP01")
        cmd.pseudoatom("occlusion_point",pos=[float(rec["gate_centroid_x"]),float(rec["gate_centroid_y"]),float(rec["gate_centroid_z"])])
        cmd.show("spheres","occlusion_point"); cmd.color("state_teal","occlusion_point"); cmd.set("sphere_scale",0.48,"occlusion_point")
    cmd.select("view_selection","(prot within 17 of f430) or f430 or shared_gates or difference_gates")
    cmd.set("cartoon_transparency",0.08,"prot")

def main():
    cmd.reinitialize(); global_settings()
    setup("REP01"); cmd.orient("view_selection",animate=-1); cmd.turn("y",-18); cmd.turn("x",8); cmd.zoom("view_selection",3.5)
    fixed_view=cmd.get_view()
    for i,rep in enumerate(REPS):
        if i>0:
            cmd.delete("all"); setup(rep); cmd.set_view(fixed_view)
        cmd.deselect()
        png=RENDER/f"{rep}_real_pocket_channel_v01.png"; pse=SESS/f"{rep}_real_pocket_channel_v01.pse"
        cmd.ray(2200,2050); cmd.png(str(png),dpi=300); cmd.save(str(pse))
        print(f"[PASS] {rep}: {png}")
    print("[PASS] all six real PyMOL states rendered")

if __name__=="__main__": main()
