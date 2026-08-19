reinitialize
load 04_source_data/FigureS3/REP04_HAP0127_McrABG_2F430_table11_corrected_candidate_v01.pdb, rep04

bg_color white
hide everything, all
show cartoon, rep04 and polymer.protein
color teal, rep04 and chain A+D
color slate, rep04 and chain B+E
color orange, rep04 and chain C+F
show sticks, rep04 and resn F43
color yelloworange, rep04 and resn F43 and not elem NI
show spheres, rep04 and resn F43 and elem NI
color purple, rep04 and resn F43 and elem NI

set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14
set stick_radius, 0.18
set sphere_scale, 0.35
set antialias, 2
set depth_cue, 0
set ray_shadows, 0
set ray_trace_mode, 1
set ray_trace_gain, 0.0
set opaque_background, 1

orient rep04
zoom rep04, 4
python
from pymol import cmd
out = "work/rendered"
base = cmd.get_view()
orientations = [
    ("default", None, 0),
    ("x90", "x", 90),
    ("xm90", "x", -90),
    ("y90", "y", 90),
    ("ym90", "y", -90),
    ("z90", "z", 90),
    ("x90_z90", "x", 90),
]
for name, axis, angle in orientations:
    cmd.set_view(base)
    if axis:
        cmd.turn(axis, angle)
    if name == "x90_z90":
        cmd.turn("z", 90)
    cmd.zoom("rep04", 4)
    cmd.ray(960, 720)
    cmd.png(f"{out}/REP04_orientation_{name}_v05.png", dpi=180)
python end
quit
