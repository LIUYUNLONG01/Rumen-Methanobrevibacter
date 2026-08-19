#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio import Align, Phylo, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


VARIANT_HAPLOTYPES = {
    "MCRA_HAP0021",
    "MCRA_HAP0025",
    "MCRA_HAP0054",
}

CONTROL_HAPLOTYPES = {
    "MCRA_HAP0108": "cultured_MCRII_C452_control",
    "MCRA_HAP0112": "cultured_MCRI_C452_control",
}

AA_CLASSES = {
    "A": "small_hydrophobic",
    "V": "hydrophobic",
    "I": "hydrophobic",
    "L": "hydrophobic",
    "M": "hydrophobic",
    "F": "aromatic_hydrophobic",
    "W": "aromatic_hydrophobic",
    "Y": "aromatic_polar",
    "S": "small_polar",
    "T": "small_polar",
    "N": "polar",
    "Q": "polar",
    "C": "thiol",
    "G": "glycine",
    "P": "proline",
    "D": "negative",
    "E": "negative",
    "K": "positive",
    "R": "positive",
    "H": "histidine",
    "-": "gap",
    "X": "unknown",
    "?": "unknown",
}


def sha256_text(value: str) -> str:
    return hashlib.sha256(
        value.encode("ascii")
    ).hexdigest()


def parse_support(value: object) -> tuple[float | None, float | None]:
    text = "" if value is None else str(value).strip()

    if "/" not in text:
        return None, None

    left, right = text.split("/", 1)

    try:
        return float(left), float(right)
    except ValueError:
        return None, None


def exact_unrooted_split(
    tree,
    target_tips: set[str],
) -> dict:
    all_tips = {
        tip.name
        for tip in tree.get_terminals()
    }

    candidates = []

    for clade in tree.find_clades(order="preorder"):
        if clade is tree.root:
            continue

        side = {
            tip.name
            for tip in clade.get_terminals()
        }
        complement = all_tips - side
        sh, uf = parse_support(clade.name)

        if side == target_tips:
            candidates.append(
                {
                    "orientation": "DESCENDANT_SIDE",
                    "tip_count": len(side),
                    "SH_aLRT": sh,
                    "UFBoot": uf,
                    "edge_label": clade.name or "",
                }
            )

        if complement == target_tips:
            candidates.append(
                {
                    "orientation": "COMPLEMENT_SIDE",
                    "tip_count": len(complement),
                    "SH_aLRT": sh,
                    "UFBoot": uf,
                    "edge_label": clade.name or "",
                }
            )

    if not candidates:
        return {
            "exact_unrooted_split": False,
            "orientation": "",
            "tip_count": 0,
            "SH_aLRT": "",
            "UFBoot": "",
            "edge_label": "",
        }

    candidates = sorted(
        candidates,
        key=lambda row: (
            -(
                row["UFBoot"]
                if row["UFBoot"] is not None
                else -1
            ),
            -(
                row["SH_aLRT"]
                if row["SH_aLRT"] is not None
                else -1
            ),
        ),
    )

    best = candidates[0]

    return {
        "exact_unrooted_split": True,
        **best,
    }


def map_reference_to_target(
    reference: str,
    target: str,
) -> tuple[dict[int, int], dict[int, int]]:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = (
        substitution_matrices.load("BLOSUM62")
    )
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(
        reference,
        target,
    )[0]

    coordinates = alignment.coordinates
    ref_to_target: dict[int, int] = {}
    target_to_ref: dict[int, int] = {}

    for index in range(
        coordinates.shape[1] - 1
    ):
        ref_start = int(
            coordinates[0, index]
        )
        ref_end = int(
            coordinates[0, index + 1]
        )
        target_start = int(
            coordinates[1, index]
        )
        target_end = int(
            coordinates[1, index + 1]
        )

        if (
            ref_end - ref_start
            == target_end - target_start
        ):
            for offset in range(
                ref_end - ref_start
            ):
                ref_position = (
                    ref_start + offset + 1
                )
                target_position = (
                    target_start + offset + 1
                )
                ref_to_target[
                    ref_position
                ] = target_position
                target_to_ref[
                    target_position
                ] = ref_position

    return ref_to_target, target_to_ref


def alignment_column_to_raw_position(
    aligned_sequence: str,
) -> dict[int, int]:
    result = {}
    raw_position = 0

    for column, residue in enumerate(
        aligned_sequence,
        start=1,
    ):
        if residue != "-":
            raw_position += 1
            result[column] = raw_position

    return result


def locate_cds_files(
    prodigal_root: Path,
    analysis_id: str,
) -> list[Path]:
    suffixes = (
        ".genes.fna",
        ".ffn",
        ".cds.fna",
        ".genes.fa",
        ".cds.fa",
    )

    candidates = []

    for path in prodigal_root.rglob("*"):
        if not path.is_file():
            continue

        lower = path.name.lower()

        if (
            analysis_id in path.name
            and lower.endswith(suffixes)
        ):
            candidates.append(path)

    return sorted(set(candidates))


def find_cds_record(
    prodigal_root: Path,
    analysis_id: str,
    protein_id: str,
) -> tuple[str, str]:
    candidates = locate_cds_files(
        prodigal_root=prodigal_root,
        analysis_id=analysis_id,
    )

    exact_records: list[
        tuple[str, str]
    ] = []

    for path in candidates:
        for record in SeqIO.parse(
            path,
            "fasta",
        ):
            record_id = record.id

            if record_id == protein_id:
                exact_records.append(
                    (
                        str(record.seq).upper(),
                        str(path),
                    )
                )

    if not exact_records:
        raise FileNotFoundError(
            f"CDS for {protein_id} was not found. "
            f"Candidate files={candidates}"
        )

    unique_sequences = {
        sequence
        for sequence, _ in exact_records
    }

    if len(unique_sequences) != 1:
        raise RuntimeError(
            f"Multiple different CDS sequences found "
            f"for {protein_id}"
        )

    sequence = next(iter(unique_sequences))
    source_files = ";".join(
        sorted(
            {
                path
                for _, path in exact_records
            }
        )
    )

    return sequence, source_files


def translate_cds(cds: str) -> str:
    translated = str(
        Seq(cds).translate(
            table=11,
            to_stop=False,
        )
    )

    return translated.rstrip("*")


def pairwise_identity(
    first: str,
    second: str,
) -> tuple[float, int, int]:
    length = min(
        len(first),
        len(second),
    )
    matches = sum(
        first[index] == second[index]
        for index in range(length)
    )

    denominator = max(
        len(first),
        len(second),
    )

    identity = (
        matches / denominator
        if denominator
        else float("nan")
    )

    return identity, matches, denominator


def select_control_row(
    proteins: pd.DataFrame,
    haplotype_id: str,
) -> pd.Series:
    group = proteins[
        proteins["haplotype_id"].eq(
            haplotype_id
        )
    ].copy()

    if group.empty:
        raise RuntimeError(
            f"Control haplotype missing: {haplotype_id}"
        )

    cultured = group[
        group["source_group"].eq(
            "cultured_isolate_reference"
        )
    ]

    if not cultured.empty:
        return cultured.iloc[0]

    hq = group[
        group["checkm2_quality_tier"].eq(
            "HQ_ANALYSIS_90_5"
        )
    ]

    if not hq.empty:
        return hq.iloc[0]

    return group.iloc[0]


def write_fasta(
    records: list[SeqRecord],
    path: Path,
) -> None:
    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            records,
            handle,
            "fasta",
        )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--reference-fasta",
        required=True,
    )
    parser.add_argument(
        "--reference-sites",
        required=True,
    )
    parser.add_argument(
        "--prodigal-root",
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    prodigal_root = Path(
        args.prodigal_root
        or (
            analysis
            / "05_mcr_extraction_v2_unique_ids"
            / "01_prodigal"
        )
    ).expanduser().resolve()

    phase7b = (
        analysis
        / "10_target_mcr_evolution"
    )
    phase8a = (
        analysis
        / "11_mcra_key_sites"
    )

    alignment_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA69_aligned_v01.faa"
    )
    haplotype_summary_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA69_haplotype_summary_v01.tsv"
    )
    protein_table_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )
    cluster_states_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    )
    tree_path = (
        phase7b
        / "02_gene_trees"
        / "McrA69"
        / "Methanobrevibacter_McrA69.treefile"
    )
    fixed_path = (
        phase8a
        / "01_tables"
        / "McrA69_MCRI_MCRII_fixed_differences_v01.tsv"
    )
    ptm_mapping_path = (
        phase8a
        / "01_tables"
        / "McrA_reference_PTM_site_mapping_v01.tsv"
    )
    ptm_variants_path = (
        phase8a
        / "01_tables"
        / "McrA69_PTM_site_variant_haplotypes_v01.tsv"
    )

    required = [
        alignment_path,
        haplotype_summary_path,
        protein_table_path,
        cluster_states_path,
        tree_path,
        fixed_path,
        ptm_mapping_path,
        ptm_variants_path,
        Path(args.reference_fasta),
        Path(args.reference_sites),
        prodigal_root,
    ]

    for path in required:
        if not path.exists():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = (
        analysis
        / "12_C452A_validation_structure"
    )
    table_dir = out / "01_tables"
    sequence_dir = out / "02_sequences"
    structure_dir = out / "03_structure"
    figure_dir = out / "04_figures"

    for directory in (
        table_dir,
        sequence_dir,
        structure_dir,
        figure_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    alignment = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(
            alignment_path,
            "fasta",
        )
    }

    haplotypes = pd.read_csv(
        haplotype_summary_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    ).set_index(
        "haplotype_id",
        drop=False,
    )

    proteins = pd.read_csv(
        protein_table_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    cluster_states = pd.read_csv(
        cluster_states_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    fixed = pd.read_csv(
        fixed_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    ptm_mapping = pd.read_csv(
        ptm_mapping_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    ptm_variants = pd.read_csv(
        ptm_variants_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    reference_record = next(
        SeqIO.parse(
            args.reference_fasta,
            "fasta",
        )
    )
    reference_sequence = str(
        reference_record.seq
    ).upper()

    reference_sites = pd.read_csv(
        args.reference_sites,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if set(
        ptm_variants["haplotype_id"]
    ) != VARIANT_HAPLOTYPES:
        raise SystemExit(
            "Unexpected C452A variant haplotypes"
        )

    tree = Phylo.read(
        tree_path,
        "newick",
    )

    clade_result = exact_unrooted_split(
        tree=tree,
        target_tips=VARIANT_HAPLOTYPES,
    )

    clade_table = pd.DataFrame(
        [
            {
                "variant_haplotypes": ";".join(
                    sorted(VARIANT_HAPLOTYPES)
                ),
                "variant_haplotype_count": len(
                    VARIANT_HAPLOTYPES
                ),
                **clade_result,
                "interpretation": (
                    "Single variant lineage is more "
                    "parsimonious than three independent "
                    "substitutions"
                    if clade_result[
                        "exact_unrooted_split"
                    ]
                    else (
                        "Variant haplotypes do not form "
                        "an exact unrooted split"
                    )
                ),
            }
        ]
    )

    clade_table.to_csv(
        table_dir
        / "C452A_variant_clade_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    selected_rows = []

    for haplotype_id in sorted(
        VARIANT_HAPLOTYPES
    ):
        group = proteins[
            proteins["haplotype_id"].eq(
                haplotype_id
            )
        ]

        if len(group) != 1:
            raise SystemExit(
                f"Expected one protein for variant "
                f"{haplotype_id}; observed {len(group)}"
            )

        row = group.iloc[0].copy()
        row["validation_role"] = (
            "C452A_variant"
        )
        selected_rows.append(row)

    for haplotype_id, role in (
        CONTROL_HAPLOTYPES.items()
    ):
        row = select_control_row(
            proteins=proteins,
            haplotype_id=haplotype_id,
        ).copy()
        row["validation_role"] = role
        selected_rows.append(row)

    selected = pd.DataFrame(
        selected_rows
    )

    codon_rows = []
    protein_records = []
    cds_records = []
    cds_by_haplotype = {}

    site_column = int(
        ptm_mapping.loc[
            ptm_mapping[
                "site_code"
            ].eq("SMC452"),
            "alignment_column",
        ].iloc[0]
    )

    for _, row in selected.iterrows():
        haplotype_id = row[
            "haplotype_id"
        ]
        protein_aligned = alignment[
            haplotype_id
        ]
        protein_ungapped = (
            protein_aligned.replace(
                "-",
                "",
            )
        )

        column_to_raw = (
            alignment_column_to_raw_position(
                protein_aligned
            )
        )
        raw_position = column_to_raw[
            site_column
        ]
        observed_protein_aa = (
            protein_ungapped[
                raw_position - 1
            ]
        )

        cds, cds_source_files = find_cds_record(
            prodigal_root=prodigal_root,
            analysis_id=row["analysis_id"],
            protein_id=row["protein_id"],
        )

        translated = translate_cds(cds)

        translation_matches = (
            translated == protein_ungapped
        )

        if not translation_matches:
            raise SystemExit(
                f"CDS translation does not match "
                f"{haplotype_id}"
            )

        codon_start = (
            raw_position - 1
        ) * 3
        codon = cds[
            codon_start:
            codon_start + 3
        ]
        codon_aa = str(
            Seq(codon).translate(
                table=11
            )
        )

        if codon_aa != observed_protein_aa:
            raise SystemExit(
                f"Codon translation mismatch for "
                f"{haplotype_id}"
            )

        flank_aa_start = max(
            0,
            raw_position - 16,
        )
        flank_aa_end = min(
            len(protein_ungapped),
            raw_position + 15,
        )
        flank_nt_start = (
            flank_aa_start * 3
        )
        flank_nt_end = (
            flank_aa_end * 3
        )

        cds_by_haplotype[
            haplotype_id
        ] = cds

        evidence_level = ""
        evidence_reason = ""

        if row["validation_role"] != "C452A_variant":
            evidence_level = "CONTROL"
            evidence_reason = row["validation_role"]

        elif (
            row[
                "checkm2_quality_tier"
            ]
            == "MQ_ANALYSIS_70_10"
            and row[
                "locus_type"
            ]
            == "MCRII_LIKE_BDGA"
        ):
            evidence_level = "A"
            evidence_reason = (
                "MQ genome; full-length McrA; "
                "complete MCRII-like BDGA locus"
            )

        elif (
            row["locus_type"]
            == "MCRII_LIKE_BDGA"
        ):
            evidence_level = "B"
            evidence_reason = (
                "Below-MQ genome but complete "
                "MCRII-like BDGA locus"
            )

        elif (
            row["locus_type"]
            == "MCRA_FRAGMENTED_LOCUS"
        ):
            evidence_level = "C"
            evidence_reason = (
                "Full-length McrA in a fragmented "
                "MCR locus and low-completeness genome"
            )

        else:
            evidence_level = "UNCLASSIFIED"
            evidence_reason = row["validation_role"]

        codon_rows.append(
            {
                "validation_role": row[
                    "validation_role"
                ],
                "evidence_level": evidence_level,
                "evidence_reason": (
                    evidence_reason
                ),
                "haplotype_id": haplotype_id,
                "analysis_id": row[
                    "analysis_id"
                ],
                "protein_id": row[
                    "protein_id"
                ],
                "cluster_id": row[
                    "cluster_id"
                ],
                "GTDB_species": row[
                    "assigned_species"
                ],
                "locus_id": row[
                    "locus_id"
                ],
                "locus_type": row[
                    "locus_type"
                ],
                "checkm2_quality_tier": row[
                    "checkm2_quality_tier"
                ],
                "checkm2_completeness": row[
                    "checkm2_completeness"
                ],
                "checkm2_contamination": row[
                    "checkm2_contamination"
                ],
                "alignment_column": (
                    site_column
                ),
                "raw_protein_position": (
                    raw_position
                ),
                "observed_protein_aa": (
                    observed_protein_aa
                ),
                "coding_codon": codon,
                "codon_translated_aa": (
                    codon_aa
                ),
                "translation_matches_McrA": (
                    translation_matches
                ),
                "ambiguous_bases_in_codon": (
                    sum(
                        base not in {
                            "A",
                            "C",
                            "G",
                            "T",
                        }
                        for base in codon
                    )
                ),
                "protein_length_aa": len(
                    protein_ungapped
                ),
                "cds_length_nt": len(cds),
                "cds_sha256": sha256_text(cds),
                "protein_sha256_recomputed": (
                    sha256_text(
                        protein_ungapped
                    )
                ),
                "peptide_context_15aa_each_side": (
                    protein_ungapped[
                        flank_aa_start:
                        flank_aa_end
                    ]
                ),
                "nucleotide_context_15codons_each_side": (
                    cds[
                        flank_nt_start:
                        flank_nt_end
                    ]
                ),
                "cds_source_files": (
                    cds_source_files
                ),
            }
        )

        protein_records.append(
            SeqRecord(
                seq=Seq(protein_ungapped),
                id=(
                    f"{haplotype_id}|"
                    f"{row['validation_role']}|"
                    f"{row['analysis_id']}"
                ),
                description=(
                    f"cluster={row['cluster_id']} "
                    f"species={row['assigned_species']} "
                    f"locus_type={row['locus_type']}"
                ),
            )
        )

        cds_records.append(
            SeqRecord(
                seq=Seq(cds),
                id=(
                    f"{haplotype_id}|"
                    f"{row['validation_role']}|"
                    f"{row['analysis_id']}"
                ),
                description=(
                    f"codon_at_C452={codon} "
                    f"aa={codon_aa}"
                ),
            )
        )

    codon_validation = pd.DataFrame(
        codon_rows
    )

    codon_validation.to_csv(
        table_dir
        / "C452A_variant_codon_validation_v01.tsv",
        sep="\t",
        index=False,
    )

    write_fasta(
        protein_records,
        sequence_dir
        / "C452A_variants_and_controls_McrA_v01.faa",
    )
    write_fasta(
        cds_records,
        sequence_dir
        / "C452A_variants_and_controls_McrA_CDS_v01.fna",
    )

    pairwise_rows = []

    for first, second in itertools.combinations(
        sorted(
            VARIANT_HAPLOTYPES
        ),
        2,
    ):
        identity, matches, denominator = (
            pairwise_identity(
                cds_by_haplotype[first],
                cds_by_haplotype[second],
            )
        )

        pairwise_rows.append(
            {
                "haplotype_1": first,
                "haplotype_2": second,
                "CDS_identity": identity,
                "matching_nucleotides": matches,
                "comparison_denominator": (
                    denominator
                ),
                "same_C452A_codon": (
                    codon_validation.loc[
                        codon_validation[
                            "haplotype_id"
                        ].eq(first),
                        "coding_codon",
                    ].iloc[0]
                    ==
                    codon_validation.loc[
                        codon_validation[
                            "haplotype_id"
                        ].eq(second),
                        "coding_codon",
                    ].iloc[0]
                ),
            }
        )

    pairwise = pd.DataFrame(
        pairwise_rows
    )
    pairwise.to_csv(
        table_dir
        / "C452A_variant_pairwise_CDS_identity_v01.tsv",
        sep="\t",
        index=False,
    )

    reference_to_target, target_to_reference = (
        map_reference_to_target(
            reference=reference_sequence,
            target=alignment[
                "MCRA_HAP0112"
            ].replace("-", ""),
        )
    )

    column_to_target = (
        alignment_column_to_raw_position(
            alignment[
                "MCRA_HAP0112"
            ]
        )
    )

    blosum62 = substitution_matrices.load(
        "BLOSUM62"
    )

    structure_rows = []

    for _, row in fixed.iterrows():
        column = int(
            row["alignment_column"]
        )
        target_raw = column_to_target.get(
            column
        )
        reference_index = (
            target_to_reference.get(
                target_raw
            )
            if target_raw is not None
            else None
        )
        pdb_auth_position = (
            reference_index + 1
            if reference_index is not None
            else None
        )

        mcri = row[
            "MCRI_fixed_aa"
        ]
        mcrii = row[
            "MCRII_fixed_aa"
        ]

        try:
            blosum_score = float(
                blosum62[
                    mcri,
                    mcrii,
                ]
            )
        except Exception:
            blosum_score = float("nan")

        structure_rows.append(
            {
                **row.to_dict(),
                "Molleyae_MCRI_raw_position": (
                    target_raw
                ),
                "reference_sequence_index": (
                    reference_index
                ),
                "PDB_auth_position": (
                    pdb_auth_position
                ),
                "mapped_to_1MRO": (
                    reference_index is not None
                ),
                "1MRO_reference_aa": (
                    reference_sequence[
                        reference_index - 1
                    ]
                    if reference_index
                    else ""
                ),
                "MCRI_chemical_class": (
                    AA_CLASSES.get(
                        mcri,
                        "other",
                    )
                ),
                "MCRII_chemical_class": (
                    AA_CLASSES.get(
                        mcrii,
                        "other",
                    )
                ),
                "chemical_class_changed": (
                    AA_CLASSES.get(
                        mcri,
                        "other",
                    )
                    != AA_CLASSES.get(
                        mcrii,
                        "other",
                    )
                ),
                "BLOSUM62_score": (
                    blosum_score
                ),
            }
        )

    structure_map = pd.DataFrame(
        structure_rows
    )

    structure_map.to_csv(
        table_dir
        / "McrA_fixed_differences_1MRO_structure_map_v01.tsv",
        sep="\t",
        index=False,
    )

    near_structure = structure_map[
        structure_map[
            "within_10_columns_of_PTM"
        ].astype(str).str.lower().eq(
            "true"
        )
        & structure_map[
            "mapped_to_1MRO"
        ]
    ].copy()

    near_structure.to_csv(
        table_dir
        / "McrA_fixed_differences_near_PTM_1MRO_v01.tsv",
        sep="\t",
        index=False,
    )

    matrix_rows = []

    ptm_site_rows = {
        row["site_code"]: row
        for _, row in ptm_mapping.iterrows()
    }

    for haplotype_id in sorted(
        alignment,
        key=lambda item: (
            haplotypes.loc[
                item,
                "paralog_class",
            ],
            item,
        ),
    ):
        matrix_row = {
            "haplotype_id": haplotype_id,
            "paralog_class": (
                haplotypes.loc[
                    haplotype_id,
                    "paralog_class",
                ]
            ),
            "GTDB_species": (
                haplotypes.loc[
                    haplotype_id,
                    "GTDB_species",
                ]
            ),
        }

        for site_code, site in (
            ptm_site_rows.items()
        ):
            column = int(
                site[
                    "alignment_column"
                ]
            )
            residue = alignment[
                haplotype_id
            ][column - 1]
            expected = site[
                "expected_parent_aa"
            ]

            matrix_row[
                f"{site_code}_residue"
            ] = residue
            matrix_row[
                f"{site_code}_is_variant"
            ] = int(
                residue != expected
            )

        matrix_rows.append(
            matrix_row
        )

    matrix = pd.DataFrame(
        matrix_rows
    )
    matrix.to_csv(
        table_dir
        / "McrA69_PTM_variant_matrix_v02.tsv",
        sep="\t",
        index=False,
    )

    priority_clusters = {
        "STAR_ANI99_AF50_CL0139": (
            "A",
            "Primary C452A candidate: MQ genome and "
            "complete MCRII-like BDGA locus",
        ),
        "STAR_ANI99_AF50_CL0164": (
            "B",
            "Secondary C452A candidate: complete MCRII-like "
            "BDGA locus but below-MQ genome",
        ),
        "STAR_ANI99_AF50_CL0024": (
            "C",
            "Exploratory C452A candidate: full-length McrA "
            "but fragmented locus and low completeness",
        ),
        "STAR_ANI99_AF50_CL0090": (
            "CONTROL",
            "Cultured Methanobrevibacter olleyae with "
            "canonical C452 MCRI and MCRII copies",
        ),
    }

    panel_rows = []

    for cluster_id, (
        level,
        rationale,
    ) in priority_clusters.items():
        state = cluster_states[
            cluster_states[
                "cluster_id"
            ].eq(cluster_id)
        ]

        if state.empty:
            continue

        state = state.iloc[0]

        panel_rows.append(
            {
                "cluster_id": cluster_id,
                "experimental_level": level,
                "GTDB_species": state[
                    "GTDB_species"
                ],
                "MCR_state": state[
                    "MCR_state_v01"
                ],
                "cluster_size": state[
                    "cluster_size"
                ],
                "genome_representative_analysis_id": (
                    state[
                        "genome_representative_analysis_id"
                    ]
                ),
                "MCR_context_representative_analysis_id": (
                    state[
                        "MCR_context_representative_analysis_id"
                    ]
                ),
                "primary_MCRI_McrA_haplotype": (
                    state[
                        "primary_MCRI_McrA_haplotype"
                    ]
                ),
                "primary_MCRII_McrA_haplotype": (
                    state[
                        "primary_MCRII_McrA_haplotype"
                    ]
                ),
                "rationale": rationale,
            }
        )

    panel = pd.DataFrame(
        panel_rows
    )

    panel.to_csv(
        table_dir
        / "C452A_experimental_validation_panel_v01.tsv",
        sep="\t",
        index=False,
    )

    ptm_positions = [
        int(value)
        for value in reference_sites[
            "PDB_auth_position"
        ]
    ]

    nearby_positions = sorted(
        {
            int(value)
            for value in near_structure[
                "PDB_auth_position"
            ]
            if str(value).strip()
            and str(value) != "nan"
        }
    )

    cxc = f"""open 1mro
hide atoms
cartoon
color gray
select :{','.join(map(str, ptm_positions))}
style sel stick
color sel gold
label :452 text "SMC452 / C452A"
select :452
color sel red
style sel stick
select :{','.join(map(str, nearby_positions))}
style sel stick
color sel dodgerblue
select :257,271,400,445,450,452
show sel atoms
view sel
"""

    (
        structure_dir
        / "1MRO_McrA_PTM_and_lineage_sites_v01.cxc"
    ).write_text(
        cxc,
        encoding="utf-8",
    )

    # Portable SVG figures without matplotlib.
    entropy = pd.read_csv(
        phase8a
        / "01_tables"
        / "McrA69_alignment_column_statistics_v01.tsv",
        sep="\t",
    )

    width = 1200
    height = 480
    margin_left = 70
    margin_right = 30
    margin_top = 35
    margin_bottom = 60

    plot_width = (
        width - margin_left - margin_right
    )
    plot_height = (
        height - margin_top - margin_bottom
    )

    x_values = entropy[
        "alignment_column"
    ].astype(float).to_numpy()
    y_values = entropy[
        "all_haplotype_entropy_bits"
    ].astype(float).fillna(0).to_numpy()

    y_max = max(
        0.1,
        float(y_values.max()) * 1.05,
    )

    def sx(value):
        return (
            margin_left
            + (
                value - x_values.min()
            )
            / (
                x_values.max()
                - x_values.min()
            )
            * plot_width
        )

    def sy(value):
        return (
            margin_top
            + plot_height
            - value / y_max
            * plot_height
        )

    polyline = " ".join(
        f"{sx(x):.2f},{sy(y):.2f}"
        for x, y in zip(
            x_values,
            y_values,
        )
    )

    svg_lines = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}">'
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        (
            f'<line x1="{margin_left}" y1="{margin_top + plot_height}" '
            f'x2="{margin_left + plot_width}" '
            f'y2="{margin_top + plot_height}" stroke="black"/>'
        ),
        (
            f'<line x1="{margin_left}" y1="{margin_top}" '
            f'x2="{margin_left}" '
            f'y2="{margin_top + plot_height}" stroke="black"/>'
        ),
        (
            f'<polyline points="{polyline}" fill="none" '
            f'stroke="#444444" stroke-width="1.2"/>'
        ),
    ]

    for _, row in fixed.iterrows():
        column = float(
            row["alignment_column"]
        )
        x = sx(column)
        svg_lines.append(
            (
                f'<circle cx="{x:.2f}" '
                f'cy="{sy(float(entropy.loc[entropy["alignment_column"].eq(column), "all_haplotype_entropy_bits"].iloc[0])):.2f}" '
                f'r="2.7" fill="#3B6FB6"/>'
            )
        )

    for _, row in ptm_mapping.iterrows():
        column = float(
            row["alignment_column"]
        )
        x = sx(column)
        svg_lines.extend(
            [
                (
                    f'<line x1="{x:.2f}" y1="{margin_top}" '
                    f'x2="{x:.2f}" '
                    f'y2="{margin_top + plot_height}" '
                    f'stroke="#B44A4A" stroke-width="1" '
                    f'stroke-dasharray="5,4"/>'
                ),
                (
                    f'<text x="{x + 4:.2f}" y="{margin_top + 12}" '
                    f'font-family="Arial" font-size="11" '
                    f'fill="#8A3030" '
                    f'transform="rotate(90 {x + 4:.2f},{margin_top + 12})">'
                    f'{row["site_code"]}</text>'
                ),
            ]
        )

    svg_lines.extend(
        [
            (
                f'<text x="{width/2:.1f}" y="{height-15}" '
                f'text-anchor="middle" font-family="Arial" '
                f'font-size="15">McrA alignment column</text>'
            ),
            (
                f'<text x="18" y="{height/2:.1f}" '
                f'text-anchor="middle" font-family="Arial" '
                f'font-size="15" '
                f'transform="rotate(-90 18,{height/2:.1f})">'
                f'Shannon entropy (bits)</text>'
            ),
            (
                f'<text x="{width/2:.1f}" y="22" '
                f'text-anchor="middle" font-family="Arial" '
                f'font-size="17" font-weight="bold">'
                f'McrA variation landscape and active-site PTM positions'
                f'</text>'
            ),
            '</svg>',
        ]
    )

    (
        figure_dir
        / "McrA_variation_landscape_v02.svg"
    ).write_text(
        "\n".join(svg_lines),
        encoding="utf-8",
    )

    qa = [
        (
            "C452A_variant_haplotypes",
            len(VARIANT_HAPLOTYPES),
        ),
        (
            "C452A_variant_ANI99_clusters",
            codon_validation.loc[
                codon_validation[
                    "validation_role"
                ].eq("C452A_variant"),
                "cluster_id",
            ].nunique(),
        ),
        (
            "C452A_exact_unrooted_clade",
            clade_result[
                "exact_unrooted_split"
            ],
        ),
        (
            "C452A_clade_SH_aLRT",
            clade_result["SH_aLRT"],
        ),
        (
            "C452A_clade_UFBoot",
            clade_result["UFBoot"],
        ),
        (
            "variant_CDS_translation_validated",
            int(
                codon_validation.loc[
                    codon_validation[
                        "validation_role"
                    ].eq("C452A_variant"),
                    "translation_matches_McrA",
                ].astype(bool).sum()
            ),
        ),
        (
            "variant_codons_without_ambiguity",
            int(
                codon_validation.loc[
                    codon_validation[
                        "validation_role"
                    ].eq("C452A_variant"),
                    "ambiguous_bases_in_codon",
                ].astype(int).eq(0).sum()
            ),
        ),
        (
            "fixed_MCRI_MCRII_sites",
            len(structure_map),
        ),
        (
            "fixed_sites_mapped_to_1MRO",
            int(
                structure_map[
                    "mapped_to_1MRO"
                ].astype(bool).sum()
            ),
        ),
        (
            "fixed_sites_near_PTM_10_columns",
            len(near_structure),
        ),
        (
            "chemical_class_changes_near_PTM",
            int(
                near_structure[
                    "chemical_class_changed"
                ].astype(bool).sum()
            ),
        ),
    ]

    with (
        table_dir
        / "phase8b_C452A_validation_QA_summary_v01.tsv"
    ).open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(["metric", "value"])
        writer.writerows(qa)

    for key, value in qa:
        print(f"{key}: {value}")

    print("\nCodon validation:")
    print(
        codon_validation[
            [
                "validation_role",
                "evidence_level",
                "haplotype_id",
                "analysis_id",
                "cluster_id",
                "locus_type",
                "checkm2_quality_tier",
                "raw_protein_position",
                "observed_protein_aa",
                "coding_codon",
                "translation_matches_McrA",
            ]
        ].to_string(index=False)
    )

    print(
        "\n[DONE] Phase 8B C452A validation and "
        "structure mapping completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
