reinitialize
load 04_source_data/FigureS3/REP04_HAP0127_McrABG_2F430_table11_corrected_candidate_v01.pdb, rep04

bg_color white
hide everything, all
show cartoon, rep04 and polymer.protein
set_color mcrA_col, [0.078, 0.427, 0.439]
set_color mcrB_col, [0.310, 0.420, 0.549]
set_color mcrG_col, [0.910, 0.549, 0.176]
set_color f430_col, [0.949, 0.722, 0.078]
set_color nickel_col, [0.353, 0.169, 0.478]
color mcrA_col, rep04 and chain A+D
color mcrB_col, rep04 and chain B+E
color mcrG_col, rep04 and chain C+F
show sticks, rep04 and resn F43
color f430_col, rep04 and resn F43 and not elem NI
show spheres, rep04 and resn F43 and elem NI
color nickel_col, rep04 and resn F43 and elem NI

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
set ray_trace_color, black
set opaque_background, 1

orient rep04
zoom rep04, 4
ray 1920, 1440
png work/rendered/REP04_corrected_full_complex_test_v05.png, dpi=300
quit
