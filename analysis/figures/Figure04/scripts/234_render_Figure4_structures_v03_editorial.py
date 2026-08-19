#!/usr/bin/env python3
"""Render coordinate-faithful Figure 4 structure assets with headless PyMOL."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", required=True, type=Path)
    parser.add_argument(
        "--pymol-bin",
        type=Path,
        default=Path(os.environ.get("PYMOL_BIN", "/Applications/PyMOL.app/Contents/bin/pymol")),
    )
    return parser.parse_args()


def q(path: Path) -> str:
    return str(path.resolve()).replace("\\", "/")


def build_pml(root: Path, output: Path) -> str:
    canonical = root / "inputs/selected_rank1_models/CANONICAL__HYPA_CANON_HAP0041_rank1.pdb"
    linked = root / "inputs/selected_rank1_models/LINKED__HYPA_LINKED_HAP0007_rank1.pdb"
    for path in [canonical, linked]:
        if not path.exists():
            raise FileNotFoundError(path)

    return f"""
reinitialize
load {q(canonical)}, canonical
load {q(linked)}, linked
remove solvent
align linked and name CA, canonical and name CA, cycles=5, cutoff=2.0

bg_color white
set orthoscopic, 1
set antialias, 2
set ray_opaque_background, 1
set ray_trace_mode, 1
set ray_shadows, 0
set ambient, 0.55
set direct, 0.45
set specular, 0.18
set shininess, 18
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14
set cartoon_loop_radius, 0.23
set stick_radius, 0.16
set sphere_scale, 0.24
set_color canonical_blue, [0.18, 0.39, 0.58]
set_color linked_orange, [0.88, 0.33, 0.10]
set_color scaffold_gold, [0.94, 0.61, 0.02]
set_color shift_purple, [0.48, 0.28, 0.62]
set_color shift_teal, [0.09, 0.50, 0.41]
set_color shift_bluegray, [0.32, 0.47, 0.58]
set_color fold_gray, [0.68, 0.71, 0.73]

# Panel a: complete reference-pair overlay.
hide everything, all
show cartoon, canonical or linked
color canonical_blue, canonical
color linked_orange, linked
select four_cys, (canonical and resi 73+76+96+99) or (linked and resi 73+76+95+98)
show sticks, four_cys
color scaffold_gold, four_cys
orient canonical or linked
turn x, -8
turn y, 20
turn z, -7
zoom canonical or linked, 3.2
png {q(output / 'Figure4a_full_fold_overlay_v03_editorial.png')}, width=3000, height=1750, dpi=450, ray=1

# Panel b: aligned four-Cys region, two orthogonal views.
hide everything, all
select cys_region, (canonical or linked) and resi 64-106
show cartoon, cys_region
color canonical_blue, canonical and resi 64-106
color linked_orange, linked and resi 64-106
set cartoon_transparency, 0.08, linked and resi 64-106
show sticks, four_cys
color scaffold_gold, four_cys
orient cys_region
turn x, -4
turn y, 15
zoom cys_region, 3.0
png {q(output / 'Figure4b_four_Cys_view1_v03_editorial.png')}, width=1900, height=1500, dpi=450, ray=1
turn y, 90
png {q(output / 'Figure4b_four_Cys_view2_v03_editorial.png')}, width=1900, height=1500, dpi=450, ray=1

# Panel e: seven priority fixed shifts on canonical HAP0041.
hide everything, all
show cartoon, canonical
color fold_gray, canonical
select priority_charge, canonical and resi 43+70+100
select priority_hydrophobic, canonical and resi 46+48
select priority_cys, canonical and resi 52
select priority_polar, canonical and resi 67
select priority_all, priority_charge or priority_hydrophobic or priority_cys or priority_polar
show sticks, priority_all
show spheres, priority_all and name CA
color shift_purple, priority_charge
color scaffold_gold, priority_hydrophobic
color shift_teal, priority_cys
color shift_bluegray, priority_polar
select canonical_scaffold, canonical and resi 73+76+96+99
show sticks, canonical_scaffold
color scaffold_gold, canonical_scaffold
orient canonical
turn x, -8
turn y, 20
turn z, -7
zoom canonical, 3.2
png {q(output / 'Figure4e_priority_shifts_view1_v03_editorial.png')}, width=2100, height=1700, dpi=450, ray=1
turn y, 90
png {q(output / 'Figure4e_priority_shifts_view2_v03_editorial.png')}, width=2100, height=1700, dpi=450, ray=1

save {q(output / 'Figure4_HypA_structures_v03_editorial.pse')}
quit
""".strip() + "\n"


def main() -> None:
    args = parse_args()
    root = args.project_dir.resolve()
    output = root / "outputs/structure_renders_v03_editorial"
    output.mkdir(parents=True, exist_ok=True)
    if not args.pymol_bin.exists():
        raise FileNotFoundError(args.pymol_bin)
    pml = output / "Figure4_v03_editorial_generated.pml"
    pml.write_text(build_pml(root, output), encoding="utf-8")
    subprocess.run([str(args.pymol_bin), "-cq", str(pml)], check=True, cwd=root)
    expected = [
        output / "Figure4a_full_fold_overlay_v03_editorial.png",
        output / "Figure4b_four_Cys_view1_v03_editorial.png",
        output / "Figure4b_four_Cys_view2_v03_editorial.png",
        output / "Figure4e_priority_shifts_view1_v03_editorial.png",
        output / "Figure4e_priority_shifts_view2_v03_editorial.png",
        output / "Figure4_HypA_structures_v03_editorial.pse",
    ]
    missing = [path for path in expected if not path.exists() or path.stat().st_size == 0]
    if missing:
        raise RuntimeError(f"PyMOL did not create expected structure assets: {missing}")
    for path in expected:
        print(path)


if __name__ == "__main__":
    main()
