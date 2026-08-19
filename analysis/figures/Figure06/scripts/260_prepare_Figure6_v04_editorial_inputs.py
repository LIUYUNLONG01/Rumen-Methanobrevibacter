#!/usr/bin/env python3
from __future__ import annotations

import shutil
from pathlib import Path


BUNDLE = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]

UPSTREAM_SOURCE = ROOT / "08_in_vivo_3NOP_validation/source_data/Figure6_REP04_corrected_v03"
UPSTREAM_RENDERS = ROOT / "07_publication_release_v01/00_working/Figure6_v03/rendered_states"
UPSTREAM_REVALIDATION = (
    ROOT
    / "08_in_vivo_3NOP_validation/results/REP04_structure_correction_v01/static_channel_v01"
)
UPSTREAM_PROTOCOL = (
    UPSTREAM_REVALIDATION
    / "server_evidence/protocol_frozen/Mb_MCR_Figure6cd_real_PyMOL_v01/scripts"
)

SOURCE_FILES = [
    "Figure6_receptor_display_labels_v03.tsv",
    "Figure6c_access_geometry_probe_curves_v03.tsv",
    "Figure6c_access_geometry_robustness_long_v03.tsv",
    "Figure6c_access_geometry_robustness_summary_v03.tsv",
    "Figure6c_connectivity_robustness_matrix_v03.tsv",
    "Figure6c_gate_residue_contacts_v03.tsv",
    "Figure6c_gate_state_summary_v03.tsv",
    "Figure6c_gate_top_residues_v03.tsv",
    "Figure6c_open_fraction_by_probe_v03.tsv",
    "Figure6c_publication_metrics_v03.tsv",
    "Figure6d_gate_contacts_collapsed_by_state_v03.tsv",
    "Figure6d_gate_contacts_homology_mapped_v03.tsv",
    "Figure6d_gate_heatmap_matrix_v03.tsv",
    "REP04_static_channel_revalidation_comparison_v01.tsv",
]
REPRESENTATIVES = ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]


def copy_required(source: Path, destination: Path) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def main() -> None:
    for name in SOURCE_FILES:
        copy_required(
            UPSTREAM_SOURCE / name,
            BUNDLE / "inputs/corrected_source_tables" / name,
        )

    for representative in REPRESENTATIVES:
        name = f"{representative}_real_pocket_channel_v01.png"
        copy_required(
            UPSTREAM_RENDERS / name,
            BUNDLE / "inputs/structure_renders_frozen" / name,
        )

    copy_required(
        UPSTREAM_REVALIDATION / "QA/REP04_static_channel_revalidation_QA_v01.tsv",
        BUNDLE / "inputs/revalidation_QA/REP04_static_channel_revalidation_QA_v01.tsv",
    )
    copy_required(
        UPSTREAM_REVALIDATION / "REP04_static_channel_revalidation_report_v01.md",
        BUNDLE / "inputs/revalidation_QA/REP04_static_channel_revalidation_report_v01.md",
    )
    copy_required(
        ROOT / "08_in_vivo_3NOP_validation/scripts/31_assemble_Figure6_REP04_corrected_v03.py",
        BUNDLE / "inputs/provenance/31_assemble_Figure6_REP04_corrected_v03.py",
    )
    copy_required(
        UPSTREAM_PROTOCOL / "412_render_all_states_real_PyMOL_v01.py",
        BUNDLE / "inputs/provenance/412_render_all_states_real_PyMOL_v01.py",
    )
    copy_required(
        UPSTREAM_PROTOCOL / "410_build_real_channel_maps_v01.py",
        BUNDLE / "inputs/provenance/410_build_real_channel_maps_v01.py",
    )
    print(BUNDLE / "inputs")


if __name__ == "__main__":
    main()
