#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1


STANDARD_AA = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}


def read_tsv(
    path: Path,
    dtype: object | None = None,
) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(
            f"Required input missing: {path}"
        )

    return pd.read_csv(
        path,
        sep="\t",
        dtype=dtype,
        keep_default_na=False,
    )


def bool_value(
    value: object,
) -> bool:
    return str(
        value
    ).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def write_metrics(
    path: Path,
    rows: list[
        tuple[str, object]
    ],
) -> None:
    with path.open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(
            [
                "metric",
                "value",
            ]
        )
        writer.writerows(
            rows
        )


def find_rank1_structure(
    result_dir: Path,
    query_id: str,
) -> Path:
    candidates = sorted(
        result_dir.glob(
            f"{query_id}_*rank_001*.pdb"
        )
    )

    if not candidates:
        raise FileNotFoundError(
            f"Rank-1 PDB not found for {query_id}"
        )

    relaxed = [
        path
        for path in candidates
        if "_relaxed_" in path.name
    ]

    return (
        relaxed[
            0
        ]
        if relaxed
        else candidates[
            0
        ]
    )


def find_rank1_score(
    result_dir: Path,
    query_id: str,
) -> Path | None:
    candidates = sorted(
        result_dir.glob(
            f"{query_id}_scores_rank_001*.json"
        )
    )

    return (
        candidates[
            0
        ]
        if candidates
        else None
    )


def structure_residues(
    pdb_path: Path,
) -> tuple[
    object,
    list[object],
    str,
]:
    parser = PDBParser(
        QUIET=True
    )
    structure = parser.get_structure(
        pdb_path.stem,
        pdb_path,
    )
    residues = [
        residue
        for residue in structure.get_residues()
        if (
            residue.get_resname()
            in STANDARD_AA
            and "CA" in residue
        )
    ]
    sequence = "".join(
        seq1(
            residue.get_resname(),
            custom_map={
                "MSE": "M",
            },
        )
        for residue in residues
    )

    return (
        structure,
        residues,
        sequence,
    )


def pairwise_distances(
    coordinates: list[np.ndarray],
) -> list[float]:
    return [
        float(
            np.linalg.norm(
                coordinates[
                    first
                ]
                - coordinates[
                    second
                ]
            )
        )
        for first, second in combinations(
            range(
                len(
                    coordinates
                )
            ),
            2,
        )
    ]


def best_cysteine_quartet(
    residues: list[object],
) -> dict[str, object]:
    cysteine = [
        (
            index,
            residue,
        )
        for index, residue in enumerate(
            residues,
            start=1,
        )
        if (
            residue.get_resname()
            == "CYS"
            and "SG" in residue
        )
    ]

    if len(
        cysteine
    ) < 4:
        return {
            "cysteine_SG_atoms": len(
                cysteine
            ),
            "best_quartet_positions": "",
            "quartet_min_distance_A": (
                np.nan
            ),
            "quartet_median_distance_A": (
                np.nan
            ),
            "quartet_max_distance_A": (
                np.nan
            ),
        }

    candidates = []

    for quartet in combinations(
        cysteine,
        4,
    ):
        positions = [
            item[
                0
            ]
            for item in quartet
        ]
        coordinates = [
            item[
                1
            ][
                "SG"
            ].coord
            for item in quartet
        ]
        distances = pairwise_distances(
            coordinates
        )
        candidates.append(
            {
                "positions": (
                    positions
                ),
                "minimum": min(
                    distances
                ),
                "median": float(
                    np.median(
                        distances
                    )
                ),
                "maximum": max(
                    distances
                ),
            }
        )

    best = min(
        candidates,
        key=lambda row: (
            row[
                "maximum"
            ],
            row[
                "median"
            ],
        ),
    )

    return {
        "cysteine_SG_atoms": len(
            cysteine
        ),
        "best_quartet_positions": ";".join(
            str(
                position
            )
            for position in (
                best[
                    "positions"
                ]
            )
        ),
        "quartet_min_distance_A": (
            best[
                "minimum"
            ]
        ),
        "quartet_median_distance_A": (
            best[
                "median"
            ]
        ),
        "quartet_max_distance_A": (
            best[
                "maximum"
            ]
        ),
    }


def nearest_cys_histidine_distance(
    residues: list[object],
) -> float:
    cys_atoms = [
        residue[
            "SG"
        ].coord
        for residue in residues
        if (
            residue.get_resname()
            == "CYS"
            and "SG" in residue
        )
    ]
    his_atoms = []

    for residue in residues:
        if residue.get_resname() != "HIS":
            continue

        for atom_name in (
            "ND1",
            "NE2",
        ):
            if atom_name in residue:
                his_atoms.append(
                    residue[
                        atom_name
                    ].coord
                )

    if (
        not cys_atoms
        or not his_atoms
    ):
        return np.nan

    return min(
        float(
            np.linalg.norm(
                cys
                - histidine
            )
        )
        for cys in cys_atoms
        for histidine in his_atoms
    )


def aligned_position_map(
    aligned_sequence: str,
) -> dict[int, int]:
    output = {}
    sequence_position = 0

    for alignment_position, amino_acid in enumerate(
        aligned_sequence,
        start=1,
    ):
        if amino_acid == "-":
            continue

        sequence_position += 1
        output[
            alignment_position
        ] = sequence_position

    return output


def kabsch_rmsd(
    first: np.ndarray,
    second: np.ndarray,
) -> float:
    first_centered = (
        first
        - first.mean(
            axis=0
        )
    )
    second_centered = (
        second
        - second.mean(
            axis=0
        )
    )
    covariance = (
        first_centered.T
        @ second_centered
    )
    u, _, vt = np.linalg.svd(
        covariance
    )
    rotation = (
        vt.T
        @ u.T
    )

    if np.linalg.det(
        rotation
    ) < 0:
        vt[
            -1,
            :
        ] *= -1
        rotation = (
            vt.T
            @ u.T
        )

    rotated = (
        first_centered
        @ rotation
    )

    return float(
        np.sqrt(
            np.mean(
                np.sum(
                    (
                        rotated
                        - second_centered
                    )
                    ** 2,
                    axis=1,
                )
            )
        )
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    base = (
        analysis
        / "20_rumen_pangenome"
        / "15_paired_HypA_structure"
    )
    input_dir = (
        base
        / "01_inputs"
    )
    sequence_dir = (
        base
        / "02_sequence_analysis"
    )
    prediction_dir = (
        base
        / "03_colabfold_predictions"
    )
    analysis_dir = (
        base
        / "04_structure_analysis"
    )
    model_dir = (
        analysis_dir
        / "selected_rank1_models"
    )
    summary_dir = (
        base
        / "05_summary"
    )
    qa_dir = (
        base
        / "00_QA"
    )

    for directory in (
        analysis_dir,
        model_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    query_registry = read_tsv(
        input_dir
        / "paired_HypA_15_structure_query_registry_v01.tsv",
        dtype=str,
    )
    paired_registry = read_tsv(
        input_dir
        / "paired_16_genome_HypA_registry_v01.tsv",
        dtype=str,
    )
    reference_pair = read_tsv(
        input_dir
        / "HypA_structure_figure_reference_pair_v01.tsv",
        dtype=str,
    )
    unique_alignment = {
        record.id: str(
            record.seq
        )
        for record in SeqIO.parse(
            sequence_dir
            / "paired_HypA_15_unique_haplotypes_alignment_v01.faa",
            "fasta",
        )
    }
    paired_alignment = {
        record.id: str(
            record.seq
        )
        for record in SeqIO.parse(
            sequence_dir
            / "paired_32_same_genome_HypA_alignment_v01.faa",
            "fasta",
        )
    }

    structure_rows = []
    structures = {}
    residue_lists = {}

    for _, query in (
        query_registry.iterrows()
    ):
        query_id = query[
            "structure_query_id"
        ]
        pdb_path = find_rank1_structure(
            prediction_dir,
            query_id,
        )
        score_path = find_rank1_score(
            prediction_dir,
            query_id,
        )
        structure, residues, (
            pdb_sequence
        ) = structure_residues(
            pdb_path
        )
        expected_length = int(
            query[
                "length_aa"
            ]
        )

        if len(
            residues
        ) != expected_length:
            raise RuntimeError(
                f"Structure length mismatch for "
                f"{query_id}: expected={expected_length}, "
                f"observed={len(residues)}"
            )

        ShrakeRupley().compute(
            structure,
            level="R",
        )
        plddt = [
            float(
                residue[
                    "CA"
                ].get_bfactor()
            )
            for residue in residues
        ]
        cys_sasa = [
            float(
                getattr(
                    residue,
                    "sasa",
                    np.nan,
                )
            )
            for residue in residues
            if residue.get_resname()
            == "CYS"
        ]
        his_sasa = [
            float(
                getattr(
                    residue,
                    "sasa",
                    np.nan,
                )
            )
            for residue in residues
            if residue.get_resname()
            == "HIS"
        ]
        score_data = {}

        if score_path is not None:
            score_data = json.loads(
                score_path.read_text(
                    encoding="utf-8"
                )
            )

        selected_path = (
            model_dir
            / f"{query_id}_rank1.pdb"
        )
        shutil.copy2(
            pdb_path,
            selected_path,
        )
        structures[
            query_id
        ] = (
            selected_path
        )
        residue_lists[
            query_id
        ] = residues
        quartet = best_cysteine_quartet(
            residues
        )
        structure_rows.append(
            {
                "structure_query_id": (
                    query_id
                ),
                "family_id": (
                    query[
                        "family_id"
                    ]
                ),
                "paralog_class": (
                    query[
                        "paralog_class"
                    ]
                ),
                "haplotype_id": (
                    query[
                        "haplotype_id"
                    ]
                ),
                "rank1_PDB": str(
                    selected_path
                ),
                "sequence_length_aa": len(
                    residues
                ),
                "mean_pLDDT": float(
                    np.mean(
                        plddt
                    )
                ),
                "median_pLDDT": float(
                    np.median(
                        plddt
                    )
                ),
                "minimum_pLDDT": float(
                    np.min(
                        plddt
                    )
                ),
                "pTM": (
                    score_data.get(
                        "ptm",
                        np.nan,
                    )
                ),
                "cysteine_mean_residue_SASA": (
                    float(
                        np.nanmean(
                            cys_sasa
                        )
                    )
                    if cys_sasa
                    else np.nan
                ),
                "histidine_mean_residue_SASA": (
                    float(
                        np.nanmean(
                            his_sasa
                        )
                    )
                    if his_sasa
                    else np.nan
                ),
                "nearest_Cys_His_sidechain_distance_A": (
                    nearest_cys_histidine_distance(
                        residues
                    )
                ),
                **quartet,
            }
        )

    structure_table = pd.DataFrame(
        structure_rows
    )
    structure_table.to_csv(
        analysis_dir
        / "HypA_structure_model_QA_and_metal_geometry_v01.tsv",
        sep="\t",
        index=False,
    )

    # Pairwise structural comparison using sequence-aligned C-alpha atoms.
    pair_rows = []

    for first_id, second_id in combinations(
        sorted(
            unique_alignment
        ),
        2,
    ):
        first_alignment = (
            unique_alignment[
                first_id
            ]
        )
        second_alignment = (
            unique_alignment[
                second_id
            ]
        )
        first_map = aligned_position_map(
            first_alignment
        )
        second_map = aligned_position_map(
            second_alignment
        )
        common_alignment_positions = [
            position
            for position in sorted(
                set(
                    first_map
                )
                & set(
                    second_map
                )
            )
            if (
                first_alignment[
                    position
                    - 1
                ]
                != "-"
                and second_alignment[
                    position
                    - 1
                ]
                != "-"
            )
        ]
        first_residues = residue_lists[
            first_id
        ]
        second_residues = residue_lists[
            second_id
        ]
        first_coordinates = []
        second_coordinates = []

        for position in (
            common_alignment_positions
        ):
            first_index = (
                first_map[
                    position
                ]
                - 1
            )
            second_index = (
                second_map[
                    position
                ]
                - 1
            )
            first_coordinates.append(
                first_residues[
                    first_index
                ][
                    "CA"
                ].coord
            )
            second_coordinates.append(
                second_residues[
                    second_index
                ][
                    "CA"
                ].coord
            )

        if len(
            first_coordinates
        ) < 20:
            rmsd = np.nan
        else:
            rmsd = kabsch_rmsd(
                np.asarray(
                    first_coordinates
                ),
                np.asarray(
                    second_coordinates
                ),
            )

        first_class = query_registry.set_index(
            "structure_query_id"
        ).loc[
            first_id,
            "paralog_class",
        ]
        second_class = query_registry.set_index(
            "structure_query_id"
        ).loc[
            second_id,
            "paralog_class",
        ]
        pair_rows.append(
            {
                "structure_1": (
                    first_id
                ),
                "structure_2": (
                    second_id
                ),
                "comparison_class": (
                    (
                        "BETWEEN_PARALOGS"
                    )
                    if first_class
                    != second_class
                    else (
                        f"WITHIN_{first_class}"
                    )
                ),
                "aligned_CA_positions": len(
                    first_coordinates
                ),
                "CA_RMSD_A": (
                    rmsd
                ),
            }
        )

    pair_table = pd.DataFrame(
        pair_rows
    )
    pair_table.to_csv(
        analysis_dir
        / "HypA_pairwise_structure_RMSD_v01.tsv",
        sep="\t",
        index=False,
    )
    structure_summary = (
        structure_table.groupby(
            "paralog_class",
            as_index=False,
        )
        .agg(
            models=(
                "structure_query_id",
                "size",
            ),
            median_mean_pLDDT=(
                "mean_pLDDT",
                "median",
            ),
            median_pTM=(
                "pTM",
                "median",
            ),
            median_Cys_quartet_max_distance_A=(
                "quartet_max_distance_A",
                "median",
            ),
            median_nearest_Cys_His_distance_A=(
                "nearest_Cys_His_sidechain_distance_A",
                "median",
            ),
            median_Cys_SASA=(
                "cysteine_mean_residue_SASA",
                "median",
            ),
        )
    )
    structure_summary.to_csv(
        analysis_dir
        / "HypA_paralog_structure_feature_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    rmsd_summary = (
        pair_table.groupby(
            "comparison_class",
            as_index=False,
        )
        .agg(
            comparisons=(
                "CA_RMSD_A",
                "size",
            ),
            median_CA_RMSD_A=(
                "CA_RMSD_A",
                "median",
            ),
            minimum_CA_RMSD_A=(
                "CA_RMSD_A",
                "min",
            ),
            maximum_CA_RMSD_A=(
                "CA_RMSD_A",
                "max",
            ),
        )
    )
    rmsd_summary.to_csv(
        analysis_dir
        / "HypA_structure_RMSD_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Same-genome structural comparison through the paired haplotype mapping.
    paired_query = (
        paired_registry.pivot(
            index=[
                "paired_genome_id",
                "analysis_id",
                "cluster_id",
            ],
            columns="paralog_class",
            values="structure_query_id",
        )
        .reset_index()
    )
    pair_lookup = {}

    for _, row in pair_table.iterrows():
        key = tuple(
            sorted(
                [
                    row[
                        "structure_1"
                    ],
                    row[
                        "structure_2"
                    ],
                ]
            )
        )
        pair_lookup[
            key
        ] = row[
            "CA_RMSD_A"
        ]

    paired_query[
        "canonical_linked_CA_RMSD_A"
    ] = [
        pair_lookup[
            tuple(
                sorted(
                    [
                        canonical,
                        linked,
                    ]
                )
            )
        ]
        for canonical, linked in zip(
            paired_query[
                "CANONICAL"
            ],
            paired_query[
                "LINKED"
            ],
        )
    ]
    paired_query.to_csv(
        analysis_dir
        / "same_genome_canonical_linked_structure_pairs_v01.tsv",
        sep="\t",
        index=False,
    )

    # Paired fixed residue shifts from all 16 genomes.
    paired_meta = paired_registry.set_index(
        "paired_sequence_id"
    )
    alignment_length = len(
        next(
            iter(
                paired_alignment.values()
            )
        )
    )
    shift_rows = []
    canonical_ids = [
        identifier
        for identifier in paired_alignment
        if identifier.endswith(
            "__CANONICAL"
        )
    ]
    linked_ids = [
        identifier
        for identifier in paired_alignment
        if identifier.endswith(
            "__LINKED"
        )
    ]

    for position in range(
        alignment_length
    ):
        canonical_residues = [
            paired_alignment[
                identifier
            ][
                position
            ]
            for identifier in canonical_ids
            if paired_alignment[
                identifier
            ][
                position
            ]
            != "-"
        ]
        linked_residues = [
            paired_alignment[
                identifier
            ][
                position
            ]
            for identifier in linked_ids
            if paired_alignment[
                identifier
            ][
                position
            ]
            != "-"
        ]

        if (
            len(
                canonical_residues
            )
            < 14
            or len(
                linked_residues
            )
            < 14
        ):
            continue

        canonical_counter = Counter(
            canonical_residues
        )
        linked_counter = Counter(
            linked_residues
        )
        canonical_consensus, (
            canonical_count
        ) = canonical_counter.most_common(
            1
        )[
            0
        ]
        linked_consensus, (
            linked_count
        ) = linked_counter.most_common(
            1
        )[
            0
        ]

        if (
            canonical_consensus
            == linked_consensus
            or canonical_count
            / len(
                canonical_residues
            )
            < 0.875
            or linked_count
            / len(
                linked_residues
            )
            < 0.875
        ):
            continue

        shift_rows.append(
            {
                "alignment_position_1based": (
                    position
                    + 1
                ),
                "canonical_consensus": (
                    canonical_consensus
                ),
                "canonical_frequency": (
                    canonical_count
                    / len(
                        canonical_residues
                    )
                ),
                "linked_consensus": (
                    linked_consensus
                ),
                "linked_frequency": (
                    linked_count
                    / len(
                        linked_residues
                    )
                ),
                "canonical_nongap_genomes": len(
                    canonical_residues
                ),
                "linked_nongap_genomes": len(
                    linked_residues
                ),
            }
        )

    shifts = pd.DataFrame(
        shift_rows
    )
    shifts.to_csv(
        analysis_dir
        / "paired_fixed_amino_acid_shifts_v01.tsv",
        sep="\t",
        index=False,
    )

    # PyMOL rendering script for the reference pair.
    reference_map = dict(
        zip(
            reference_pair[
                "reference_role"
            ],
            reference_pair[
                "structure_query_id"
            ],
        )
    )
    canonical_reference = (
        reference_map[
            "CANONICAL"
        ]
    )
    linked_reference = (
        reference_map[
            "LINKED"
        ]
    )
    pymol_script = (
        f"load {model_dir / (canonical_reference + '_rank1.pdb')}, canonical\n"
        f"load {model_dir / (linked_reference + '_rank1.pdb')}, linked\n"
        "align linked, canonical\n"
        "hide everything\n"
        "show cartoon, canonical or linked\n"
        "show sticks, (canonical or linked) and resn CYS+HIS\n"
        "select canonical_metal_residues, canonical and resn CYS+HIS\n"
        "select linked_metal_residues, linked and resn CYS+HIS\n"
        "set cartoon_transparency, 0.15\n"
        "set stick_radius, 0.18\n"
        "bg_color white\n"
        "orient canonical or linked\n"
        "zoom canonical or linked\n"
    )
    (
        analysis_dir
        / "render_reference_canonical_linked_HypA_v01.pml"
    ).write_text(
        pymol_script,
        encoding="utf-8",
    )

    key_rows = [
        (
            "structure_models",
            len(
                structure_table
            ),
        ),
        (
            "canonical_models",
            int(
                structure_table[
                    "paralog_class"
                ].eq(
                    "CANONICAL"
                ).sum()
            ),
        ),
        (
            "linked_models",
            int(
                structure_table[
                    "paralog_class"
                ].eq(
                    "LINKED"
                ).sum()
            ),
        ),
        (
            "models_mean_pLDDT_ge80",
            int(
                pd.to_numeric(
                    structure_table[
                        "mean_pLDDT"
                    ],
                    errors="coerce",
                ).ge(
                    80
                ).sum()
            ),
        ),
        (
            "paired_fixed_amino_acid_shifts",
            len(
                shifts
            ),
        ),
        (
            "same_genome_pairs",
            len(
                paired_query
            ),
        ),
        (
            "same_genome_median_CA_RMSD_A",
            float(
                pd.to_numeric(
                    paired_query[
                        "canonical_linked_CA_RMSD_A"
                    ],
                    errors="coerce",
                ).median()
            ),
        ),
        (
            "between_paralog_median_CA_RMSD_A",
            float(
                rmsd_summary.loc[
                    rmsd_summary[
                        "comparison_class"
                    ].eq(
                        "BETWEEN_PARALOGS"
                    ),
                    "median_CA_RMSD_A",
                ].iloc[
                    0
                ]
            ),
        ),
    ]
    write_metrics(
        summary_dir
        / "phase10m_key_findings_v01.tsv",
        key_rows,
    )

    interpretation = """# Phase 10M interpretation framework v01

## Paired design

All sixteen linked-HypA-positive genomes contain exactly one
canonical OG0000680 copy and one linked OG0002535 copy. Same-genome
paralog comparisons therefore control much of the species and
assembly background.

## Structure confidence

Only models with adequate pLDDT in the relevant Cys/His region should
be used for metal-site interpretation. AlphaFold/ColabFold predicts
an apo protein structure and does not establish Ni or Zn occupancy.

## Metal-site geometry

Compact Cys quartets and Cys-His distances are structural
hypotheses. They should be described as putative metal-binding
geometries, not experimentally confirmed metal sites.

## Functional interpretation

A reproducible fold difference, altered Cys-cluster geometry or
surface exposure, together with fixed paired residue shifts, would
support functional divergence of the linked paralog.

A nearly identical fold with localized surface or loop changes would
instead support altered partner recognition or regulation without a
major change in metal-binding architecture.

## Experimental priorities

The seven linked haplotype representatives provide a nonredundant
experimental set. The ranking prioritizes genome quality and
reference-derived assemblies; it does not confirm that a physical
culture is currently available.

Recommended validation sequence:

1. recombinant canonical and linked HypA proteins from a paired
   genome;
2. Ni/Zn binding by ICP-MS, ITC or equivalent;
3. expression of linked HypA and MCRII under Ni, H2 and formate
   perturbations;
4. linked-positive versus unlinked-MCRII strain/enrichment
   comparison.
"""

    (
        summary_dir
        / "phase10m_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "rank1_models_found",
            len(
                structure_table
            ),
        ),
        (
            "structure_pair_comparisons",
            len(
                pair_table
            ),
        ),
        (
            "same_genome_pairs",
            len(
                paired_query
            ),
        ),
        (
            "fixed_residue_shifts",
            len(
                shifts
            ),
        ),
        (
            "selected_rank1_PDBs",
            len(
                list(
                    model_dir.glob(
                        "*_rank1.pdb"
                    )
                )
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10m_structure_analysis_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "fifteen_rank1_models": (
            len(
                structure_table
            )
            == 15
        ),
        "eight_canonical_models": (
            int(
                structure_table[
                    "paralog_class"
                ].eq(
                    "CANONICAL"
                ).sum()
            )
            == 8
        ),
        "seven_linked_models": (
            int(
                structure_table[
                    "paralog_class"
                ].eq(
                    "LINKED"
                ).sum()
            )
            == 7
        ),
        "sixteen_same_genome_pairs": (
            len(
                paired_query
            )
            == 16
        ),
        "all_selected_PDBs_copied": (
            len(
                list(
                    model_dir.glob(
                        "*_rank1.pdb"
                    )
                )
            )
            == 15
        ),
    }
    checks_table = pd.DataFrame(
        [
            {
                "check": name,
                "passed": bool(
                    value
                ),
            }
            for name, value in (
                checks.items()
            )
        ]
    )
    checks_table.to_csv(
        qa_dir
        / "phase10m_structure_expected_checks_v01.tsv",
        sep="\t",
        index=False,
    )

    if not checks_table[
        "passed"
    ].all():
        failed = checks_table.loc[
            ~checks_table[
                "passed"
            ],
            "check",
        ].tolist()
        raise SystemExit(
            "Phase 10M structure checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10M key findings:"
    )

    for metric, value in (
        key_rows
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Paired HypA structure analysis "
        "completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
