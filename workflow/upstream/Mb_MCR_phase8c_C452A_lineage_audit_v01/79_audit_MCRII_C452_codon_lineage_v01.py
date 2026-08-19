#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


TRUE_VALUES = {"true", "1", "yes", "y"}
VARIANT_HAPLOTYPES = {
    "MCRA_HAP0021",
    "MCRA_HAP0025",
    "MCRA_HAP0054",
}


def as_bool(value: object) -> bool:
    return str(value).strip().lower() in TRUE_VALUES


def translate_cds(cds: str) -> str:
    return str(
        Seq(cds).translate(
            table=11,
            to_stop=False,
        )
    ).rstrip("*")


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
                    "SH_aLRT": sh,
                    "UFBoot": uf,
                    "edge_label": clade.name or "",
                }
            )

        if complement == target_tips:
            candidates.append(
                {
                    "orientation": "COMPLEMENT_SIDE",
                    "SH_aLRT": sh,
                    "UFBoot": uf,
                    "edge_label": clade.name or "",
                }
            )

    if not candidates:
        return {
            "exact_split": False,
            "orientation": "",
            "SH_aLRT": "",
            "UFBoot": "",
            "edge_label": "",
        }

    candidates.sort(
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
        )
    )

    return {
        "exact_split": True,
        **candidates[0],
    }


def alignment_column_to_raw_position(
    aligned_sequence: str,
) -> dict[int, int]:
    mapping = {}
    raw_position = 0

    for column, residue in enumerate(
        aligned_sequence,
        start=1,
    ):
        if residue != "-":
            raw_position += 1
            mapping[column] = raw_position

    return mapping


def locate_files(
    root: Path,
    analysis_id: str,
    suffixes: tuple[str, ...],
) -> list[Path]:
    candidates = []

    for path in root.rglob("*"):
        if not path.is_file():
            continue

        if analysis_id not in path.name:
            continue

        lower = path.name.lower()

        if lower.endswith(suffixes):
            candidates.append(path)

    return sorted(set(candidates))


def find_cds_record(
    prodigal_root: Path,
    analysis_id: str,
    protein_id: str,
) -> tuple[str, str]:
    files = locate_files(
        root=prodigal_root,
        analysis_id=analysis_id,
        suffixes=(
            ".genes.fna",
            ".ffn",
            ".cds.fna",
            ".genes.fa",
            ".cds.fa",
        ),
    )

    matches = []

    for path in files:
        for record in SeqIO.parse(path, "fasta"):
            if record.id == protein_id:
                matches.append(
                    (
                        str(record.seq).upper(),
                        str(path),
                    )
                )

    if not matches:
        raise FileNotFoundError(
            f"CDS not found: {protein_id}; "
            f"candidate_files={files}"
        )

    sequences = {
        sequence
        for sequence, _ in matches
    }

    if len(sequences) != 1:
        raise RuntimeError(
            f"Different CDS sequences found for {protein_id}"
        )

    return (
        next(iter(sequences)),
        ";".join(
            sorted(
                {
                    path
                    for _, path in matches
                }
            )
        ),
    )


def parse_gff_contig_lengths(
    path: Path,
) -> dict[str, int]:
    result = {}

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if line.startswith("##sequence-region"):
                fields = line.strip().split()

                if len(fields) >= 4:
                    result[fields[1]] = int(fields[3])

    return result


def locate_contig_length(
    prodigal_root: Path,
    analysis_id: str,
    contig_id: str,
) -> tuple[int | None, str]:
    files = locate_files(
        root=prodigal_root,
        analysis_id=analysis_id,
        suffixes=(".gff", ".gff3"),
    )

    observed = []

    for path in files:
        lengths = parse_gff_contig_lengths(path)

        if contig_id in lengths:
            observed.append(
                (
                    lengths[contig_id],
                    str(path),
                )
            )

    if not observed:
        return None, ""

    unique_lengths = {
        length
        for length, _ in observed
    }

    if len(unique_lengths) != 1:
        raise RuntimeError(
            f"Conflicting contig lengths for "
            f"{analysis_id} {contig_id}: {observed}"
        )

    return (
        next(iter(unique_lengths)),
        ";".join(
            sorted(
                {
                    path
                    for _, path in observed
                }
            )
        ),
    )


def counter_text(values: list[str]) -> str:
    counts = Counter(values)

    return ";".join(
        f"{key}:{count}"
        for key, count in sorted(
            counts.items(),
            key=lambda item: (-item[1], item[0]),
        )
    )


def pairwise_identity(
    first: str,
    second: str,
) -> tuple[float, int, int]:
    denominator = max(
        len(first),
        len(second),
    )
    overlap = min(
        len(first),
        len(second),
    )
    matches = sum(
        first[index] == second[index]
        for index in range(overlap)
    )

    return (
        matches / denominator,
        matches,
        denominator,
    )


def read_skani_matrix(
    path: Path,
) -> tuple[list[str], np.ndarray]:
    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        expected = int(
            handle.readline().strip()
        )
        names = []
        rows = []

        for line in handle:
            if not line.strip():
                continue

            fields = line.rstrip("\n").split()
            names.append(fields[0])
            rows.append(
                [
                    float(value)
                    for value in fields[1:]
                ]
            )

    matrix = np.asarray(
        rows,
        dtype=float,
    )

    if (
        len(names) != expected
        or matrix.shape
        != (expected, expected)
    ):
        raise ValueError(
            f"Malformed skani matrix: {path}; "
            f"expected={expected}, names={len(names)}, "
            f"shape={matrix.shape}"
        )

    return names, matrix


def normalize_path(value: object) -> str:
    text = str(value).strip()

    if not text:
        return ""

    return str(
        Path(text).expanduser().resolve()
    )


def map_matrix_names(
    matrix_names: list[str],
    manifest: pd.DataFrame,
) -> list[str]:
    path_map: defaultdict[str, set[str]] = defaultdict(set)
    basename_map: defaultdict[str, set[str]] = defaultdict(set)

    for _, row in manifest.iterrows():
        analysis_id = row["analysis_id"]

        for column in (
            "resolved_fasta",
            "analysis_symlink_fasta",
            "source_snapshot_fasta",
        ):
            if column not in manifest.columns:
                continue

            value = str(row[column]).strip()

            if not value:
                continue

            path_map[value].add(analysis_id)
            path_map[
                normalize_path(value)
            ].add(analysis_id)
            basename_map[
                Path(value).name
            ].add(analysis_id)

    mapped = []

    for matrix_name in matrix_names:
        candidates = set()

        for key in (
            matrix_name,
            normalize_path(matrix_name),
        ):
            candidates.update(
                path_map.get(key, set())
            )

        if not candidates:
            candidates.update(
                basename_map.get(
                    Path(matrix_name).name,
                    set(),
                )
            )

        if len(candidates) != 1:
            raise RuntimeError(
                f"Could not uniquely map skani name: "
                f"{matrix_name}; candidates={sorted(candidates)}"
            )

        mapped.append(
            next(iter(candidates))
        )

    return mapped


def safe_write_fasta(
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
    phase8b = (
        analysis
        / "12_C452A_validation_structure"
    )

    protein_table_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )
    alignment_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA69_aligned_v01.faa"
    )
    tree_path = (
        phase7b
        / "02_gene_trees"
        / "McrA69"
        / "Methanobrevibacter_McrA69.treefile"
    )
    ptm_mapping_path = (
        phase8a
        / "01_tables"
        / "McrA_reference_PTM_site_mapping_v01.tsv"
    )
    phase8b_codon_path = (
        phase8b
        / "01_tables"
        / "C452A_variant_codon_validation_v01.tsv"
    )

    required = [
        protein_table_path,
        alignment_path,
        tree_path,
        ptm_mapping_path,
        phase8b_codon_path,
        prodigal_root,
    ]

    for path in required:
        if not path.exists():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = (
        analysis
        / "13_C452A_lineage_audit"
    )
    table_dir = out / "01_tables"
    sequence_dir = out / "02_sequences"

    table_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    sequence_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    proteins = pd.read_csv(
        protein_table_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    alignment = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(
            alignment_path,
            "fasta",
        )
    }

    ptm_mapping = pd.read_csv(
        ptm_mapping_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    phase8b_codon = pd.read_csv(
        phase8b_codon_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    mcrii = proteins[
        proteins["is_MCRII_like"].map(
            as_bool
        )
    ].copy()

    if len(mcrii) != 27:
        raise SystemExit(
            f"Expected 27 MCRII/MrtA-like proteins; "
            f"observed {len(mcrii)}"
        )

    if mcrii["haplotype_id"].nunique() != 14:
        raise SystemExit(
            f"Expected 14 MCRII/MrtA-like amino-acid "
            f"haplotypes; observed "
            f"{mcrii['haplotype_id'].nunique()}"
        )

    site_column = int(
        ptm_mapping.loc[
            ptm_mapping[
                "site_code"
            ].eq("SMC452"),
            "alignment_column",
        ].iloc[0]
    )

    protein_rows = []
    flank_records = []
    cds_by_protein = {}

    for _, row in mcrii.iterrows():
        haplotype_id = row["haplotype_id"]
        aligned = alignment[haplotype_id]
        ungapped = aligned.replace("-", "")

        column_to_raw = (
            alignment_column_to_raw_position(
                aligned
            )
        )
        raw_position = column_to_raw[
            site_column
        ]

        cds, cds_sources = find_cds_record(
            prodigal_root=prodigal_root,
            analysis_id=row["analysis_id"],
            protein_id=row["protein_id"],
        )

        translated = translate_cds(cds)

        if translated != ungapped:
            raise SystemExit(
                f"CDS translation mismatch: "
                f"{row['protein_id']}"
            )

        codon_start = (
            raw_position - 1
        ) * 3
        codon = cds[
            codon_start:
            codon_start + 3
        ]
        codon_aa = str(
            Seq(codon).translate(table=11)
        )
        aligned_aa = aligned[
            site_column - 1
        ]

        if codon_aa != aligned_aa:
            raise SystemExit(
                f"Homologous codon mismatch: "
                f"{row['protein_id']}"
            )

        contig_length, gff_sources = (
            locate_contig_length(
                prodigal_root=prodigal_root,
                analysis_id=row["analysis_id"],
                contig_id=row["contig_id"],
            )
        )

        gene_start = int(row["gene_start"])
        gene_end = int(row["gene_end"])
        left_distance = min(
            gene_start,
            gene_end,
        ) - 1

        right_distance = (
            contig_length
            - max(
                gene_start,
                gene_end,
            )
            if contig_length is not None
            else None
        )

        minimum_edge_distance = (
            min(
                left_distance,
                right_distance,
            )
            if right_distance is not None
            else left_distance
        )

        flank_start = max(
            0,
            codon_start - 90,
        )
        flank_end = min(
            len(cds),
            codon_start + 3 + 90,
        )
        flank = cds[
            flank_start:
            flank_end
        ]

        protein_rows.append(
            {
                "haplotype_id": haplotype_id,
                "protein_id": row["protein_id"],
                "analysis_id": row["analysis_id"],
                "cluster_id": row["cluster_id"],
                "GTDB_species": row[
                    "assigned_species"
                ],
                "data_source": row["data_source"],
                "source_group": row["source_group"],
                "genome_id": row["genome_id"],
                "locus_id": row["locus_id"],
                "locus_type": row["locus_type"],
                "checkm2_quality_tier": row[
                    "checkm2_quality_tier"
                ],
                "checkm2_completeness": row[
                    "checkm2_completeness"
                ],
                "checkm2_contamination": row[
                    "checkm2_contamination"
                ],
                "contig_id": row["contig_id"],
                "contig_length_bp": (
                    contig_length
                    if contig_length is not None
                    else ""
                ),
                "gene_start": gene_start,
                "gene_end": gene_end,
                "gene_strand_numeric": row[
                    "gene_strand_numeric"
                ],
                "distance_to_left_contig_edge_bp": (
                    left_distance
                ),
                "distance_to_right_contig_edge_bp": (
                    right_distance
                    if right_distance is not None
                    else ""
                ),
                "minimum_distance_to_contig_edge_bp": (
                    minimum_edge_distance
                ),
                "alignment_column": site_column,
                "raw_protein_position": (
                    raw_position
                ),
                "homologous_residue": aligned_aa,
                "coding_codon": codon,
                "codon_translated_aa": codon_aa,
                "is_C452A_variant": (
                    aligned_aa == "A"
                ),
                "ambiguous_bases_in_codon": sum(
                    base not in {
                        "A",
                        "C",
                        "G",
                        "T",
                    }
                    for base in codon
                ),
                "ambiguous_bases_in_full_CDS": sum(
                    base not in {
                        "A",
                        "C",
                        "G",
                        "T",
                    }
                    for base in cds
                ),
                "CDS_translation_validated": True,
                "CDS_length_nt": len(cds),
                "protein_length_aa": len(
                    ungapped
                ),
                "CDS_sha256": sha256_text(cds),
                "CDS_source_files": cds_sources,
                "GFF_source_files": gff_sources,
            }
        )

        cds_by_protein[
            row["protein_id"]
        ] = cds

        flank_records.append(
            SeqRecord(
                seq=Seq(flank),
                id=(
                    f"{haplotype_id}|"
                    f"{row['analysis_id']}|"
                    f"{row['protein_id']}"
                ),
                description=(
                    f"cluster={row['cluster_id']} "
                    f"aa={aligned_aa} codon={codon} "
                    f"raw_position={raw_position}"
                ),
            )
        )

    protein_audit = pd.DataFrame(
        protein_rows
    )

    protein_audit.to_csv(
        table_dir
        / "MCRII_McrA27_C452_codon_and_contig_audit_v01.tsv",
        sep="\t",
        index=False,
    )

    safe_write_fasta(
        flank_records,
        sequence_dir
        / "MCRII_McrA27_C452_codon_flanks_183nt_v01.fna",
    )

    haplotype_summary = (
        protein_audit.groupby(
            "haplotype_id",
            dropna=False,
        )
        .agg(
            protein_count=("protein_id", "size"),
            ANI99_cluster_count=(
                "cluster_id",
                "nunique",
            ),
            ANI99_clusters=(
                "cluster_id",
                lambda values: ";".join(
                    sorted(set(values))
                ),
            ),
            GTDB_species=(
                "GTDB_species",
                lambda values: ";".join(
                    sorted(
                        {
                            value
                            for value in values
                            if value
                        }
                    )
                ),
            ),
            homologous_residue=(
                "homologous_residue",
                lambda values: ";".join(
                    sorted(set(values))
                ),
            ),
            codon_counts=(
                "coding_codon",
                lambda values: counter_text(
                    list(values)
                ),
            ),
            unique_codons=(
                "coding_codon",
                "nunique",
            ),
            data_sources=(
                "data_source",
                lambda values: ";".join(
                    sorted(set(values))
                ),
            ),
            source_groups=(
                "source_group",
                lambda values: ";".join(
                    sorted(set(values))
                ),
            ),
            minimum_contig_edge_distance_bp=(
                "minimum_distance_to_contig_edge_bp",
                "min",
            ),
            complete_MCRII_BDGA_proteins=(
                "locus_type",
                lambda values: sum(
                    value == "MCRII_LIKE_BDGA"
                    for value in values
                ),
            ),
            fusion_locus_proteins=(
                "locus_type",
                lambda values: sum(
                    value
                    == "MCRII_LIKE_BDGA_DG_FUSION"
                    for value in values
                ),
            ),
            fragmented_locus_proteins=(
                "locus_type",
                lambda values: sum(
                    value == "MCRA_FRAGMENTED_LOCUS"
                    for value in values
                ),
            ),
        )
        .reset_index()
    )

    haplotype_summary[
        "is_C452A_variant_haplotype"
    ] = haplotype_summary[
        "homologous_residue"
    ].eq("A")

    haplotype_summary.to_csv(
        table_dir
        / "MCRII_McrA14_haplotype_C452_codon_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    variant_rows = protein_audit[
        protein_audit[
            "haplotype_id"
        ].isin(VARIANT_HAPLOTYPES)
    ].copy()

    if len(variant_rows) != 3:
        raise SystemExit(
            f"Expected 3 C452A proteins; observed "
            f"{len(variant_rows)}"
        )

    if set(
        variant_rows["homologous_residue"]
    ) != {"A"}:
        raise SystemExit(
            "C452A variant proteins do not all encode Ala"
        )

    if set(
        variant_rows["coding_codon"]
    ) != {"GCT"}:
        raise SystemExit(
            "The three C452A proteins do not all use GCT"
        )

    canonical_rows = protein_audit[
        ~protein_audit[
            "haplotype_id"
        ].isin(VARIANT_HAPLOTYPES)
    ].copy()

    variant_vs_canonical = pd.DataFrame(
        [
            {
                "state": "C452A",
                "protein_count": len(
                    variant_rows
                ),
                "amino_acid_haplotype_count": (
                    variant_rows[
                        "haplotype_id"
                    ].nunique()
                ),
                "ANI99_cluster_count": (
                    variant_rows[
                        "cluster_id"
                    ].nunique()
                ),
                "codon_counts": counter_text(
                    list(
                        variant_rows[
                            "coding_codon"
                        ]
                    )
                ),
                "data_source_count": (
                    variant_rows[
                        "data_source"
                    ].nunique()
                ),
                "data_sources": ";".join(
                    sorted(
                        set(
                            variant_rows[
                                "data_source"
                            ]
                        )
                    )
                ),
                "source_group_count": (
                    variant_rows[
                        "source_group"
                    ].nunique()
                ),
                "source_groups": ";".join(
                    sorted(
                        set(
                            variant_rows[
                                "source_group"
                            ]
                        )
                    )
                ),
            },
            {
                "state": "canonical_Cys",
                "protein_count": len(
                    canonical_rows
                ),
                "amino_acid_haplotype_count": (
                    canonical_rows[
                        "haplotype_id"
                    ].nunique()
                ),
                "ANI99_cluster_count": (
                    canonical_rows[
                        "cluster_id"
                    ].nunique()
                ),
                "codon_counts": counter_text(
                    list(
                        canonical_rows[
                            "coding_codon"
                        ]
                    )
                ),
                "data_source_count": (
                    canonical_rows[
                        "data_source"
                    ].nunique()
                ),
                "data_sources": ";".join(
                    sorted(
                        set(
                            canonical_rows[
                                "data_source"
                            ]
                        )
                    )
                ),
                "source_group_count": (
                    canonical_rows[
                        "source_group"
                    ].nunique()
                ),
                "source_groups": ";".join(
                    sorted(
                        set(
                            canonical_rows[
                                "source_group"
                            ]
                        )
                    )
                ),
            },
        ]
    )

    variant_vs_canonical.to_csv(
        table_dir
        / "MCRII_C452_state_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    tree = Phylo.read(
        tree_path,
        "newick",
    )

    clade = exact_unrooted_split(
        tree=tree,
        target_tips=VARIANT_HAPLOTYPES,
    )

    codon_split = pd.DataFrame(
        [
            {
                "variant_haplotypes": ";".join(
                    sorted(VARIANT_HAPLOTYPES)
                ),
                "variant_codon": "GCT",
                "variant_amino_acid": "A",
                "canonical_amino_acid": "C",
                "exact_unrooted_split": (
                    clade["exact_split"]
                ),
                "orientation": clade[
                    "orientation"
                ],
                "SH_aLRT": clade[
                    "SH_aLRT"
                ],
                "UFBoot": clade[
                    "UFBoot"
                ],
                "edge_label": clade[
                    "edge_label"
                ],
                "support_interpretation": (
                    "moderate_support_below_80_95_joint_threshold"
                    if (
                        clade["exact_split"]
                        and float(
                            clade["SH_aLRT"]
                        ) >= 80
                        and float(
                            clade["UFBoot"]
                        ) < 95
                    )
                    else "other"
                ),
            }
        ]
    )

    codon_split.to_csv(
        table_dir
        / "C452A_codon_state_unrooted_split_v01.tsv",
        sep="\t",
        index=False,
    )

    variant_pairwise_rows = []

    for first, second in itertools.combinations(
        variant_rows.itertuples(
            index=False
        ),
        2,
    ):
        first_cds = cds_by_protein[
            first.protein_id
        ]
        second_cds = cds_by_protein[
            second.protein_id
        ]

        identity, matches, denominator = (
            pairwise_identity(
                first_cds,
                second_cds,
            )
        )

        variant_pairwise_rows.append(
            {
                "analysis_id_1": first.analysis_id,
                "analysis_id_2": second.analysis_id,
                "haplotype_1": first.haplotype_id,
                "haplotype_2": second.haplotype_id,
                "cluster_id_1": first.cluster_id,
                "cluster_id_2": second.cluster_id,
                "same_ANI99_cluster": (
                    first.cluster_id
                    == second.cluster_id
                ),
                "data_source_1": first.data_source,
                "data_source_2": second.data_source,
                "same_data_source": (
                    first.data_source
                    == second.data_source
                ),
                "source_group_1": first.source_group,
                "source_group_2": second.source_group,
                "same_source_group": (
                    first.source_group
                    == second.source_group
                ),
                "CDS_identity": identity,
                "matching_nucleotides": matches,
                "comparison_denominator": (
                    denominator
                ),
                "same_codon": (
                    first.coding_codon
                    == second.coding_codon
                ),
            }
        )

    variant_pairwise = pd.DataFrame(
        variant_pairwise_rows
    )

    ani_path = (
        analysis
        / "07_ani_dereplication"
        / "01_skani_triangle"
        / "skani_ANI_full_matrix_v01.tsv"
    )
    af_path = Path(
        str(ani_path) + ".af"
    )
    manifest_path = (
        analysis
        / "07_ani_dereplication"
        / "00_inputs"
        / "skani_validated_manifest_v01.tsv"
    )

    genome_ani_available = False

    if (
        ani_path.is_file()
        and af_path.is_file()
        and manifest_path.is_file()
    ):
        ani_names, ani_raw = read_skani_matrix(
            ani_path
        )
        af_names, af_raw = read_skani_matrix(
            af_path
        )

        if ani_names != af_names:
            raise SystemExit(
                "ANI and AF matrices have different orders"
            )

        manifest = pd.read_csv(
            manifest_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )

        matrix_ids = map_matrix_names(
            matrix_names=ani_names,
            manifest=manifest,
        )

        index = {
            analysis_id: position
            for position, analysis_id
            in enumerate(matrix_ids)
        }

        ani = np.minimum(
            ani_raw,
            ani_raw.T,
        )
        af = np.minimum(
            af_raw,
            af_raw.T,
        )

        if np.nanmax(af) <= 1.5:
            af = af * 100.0

        for row_index, row in (
            variant_pairwise.iterrows()
        ):
            first = row["analysis_id_1"]
            second = row["analysis_id_2"]

            if (
                first in index
                and second in index
            ):
                variant_pairwise.loc[
                    row_index,
                    "whole_genome_ANI_percent",
                ] = ani[
                    index[first],
                    index[second],
                ]
                variant_pairwise.loc[
                    row_index,
                    "whole_genome_AF_percent",
                ] = af[
                    index[first],
                    index[second],
                ]

        genome_ani_available = True

    variant_pairwise[
        "whole_genome_ANI_available"
    ] = genome_ani_available

    variant_pairwise.to_csv(
        table_dir
        / "C452A_variant_pairwise_independence_audit_v01.tsv",
        sep="\t",
        index=False,
    )

    comparison_to_phase8b = (
        variant_rows[
            [
                "haplotype_id",
                "analysis_id",
                "protein_id",
                "coding_codon",
                "homologous_residue",
                "CDS_translation_validated",
                "ambiguous_bases_in_codon",
            ]
        ]
        .merge(
            phase8b_codon[
                [
                    "haplotype_id",
                    "analysis_id",
                    "protein_id",
                    "coding_codon",
                    "observed_protein_aa",
                    "translation_matches_McrA",
                    "ambiguous_bases_in_codon",
                ]
            ],
            on=[
                "haplotype_id",
                "analysis_id",
                "protein_id",
            ],
            how="left",
            suffixes=(
                "_phase8c",
                "_phase8b",
            ),
            validate="one_to_one",
        )
    )

    comparison_to_phase8b[
        "phase8b_phase8c_concordant"
    ] = (
        comparison_to_phase8b[
            "coding_codon_phase8c"
        ].eq(
            comparison_to_phase8b[
                "coding_codon_phase8b"
            ]
        )
        &
        comparison_to_phase8b[
            "homologous_residue"
        ].eq(
            comparison_to_phase8b[
                "observed_protein_aa"
            ]
        )
    )

    comparison_to_phase8b.to_csv(
        table_dir
        / "C452A_phase8b_phase8c_concordance_v01.tsv",
        sep="\t",
        index=False,
    )

    # Evidence tiers.
    evidence_rows = []

    for _, row in variant_rows.iterrows():
        if (
            row["locus_type"]
            == "MCRII_LIKE_BDGA"
            and row[
                "checkm2_quality_tier"
            ]
            == "MQ_ANALYSIS_70_10"
        ):
            level = "A"
        elif (
            row["locus_type"]
            == "MCRII_LIKE_BDGA"
        ):
            level = "B"
        else:
            level = "C"

        edge_distance = int(
            row[
                "minimum_distance_to_contig_edge_bp"
            ]
        )

        evidence_rows.append(
            {
                "evidence_level": level,
                "haplotype_id": row[
                    "haplotype_id"
                ],
                "analysis_id": row[
                    "analysis_id"
                ],
                "cluster_id": row[
                    "cluster_id"
                ],
                "GTDB_species": row[
                    "GTDB_species"
                ],
                "data_source": row[
                    "data_source"
                ],
                "source_group": row[
                    "source_group"
                ],
                "locus_type": row[
                    "locus_type"
                ],
                "checkm2_quality_tier": (
                    row[
                        "checkm2_quality_tier"
                    ]
                ),
                "checkm2_completeness": (
                    row[
                        "checkm2_completeness"
                    ]
                ),
                "checkm2_contamination": (
                    row[
                        "checkm2_contamination"
                    ]
                ),
                "contig_id": row[
                    "contig_id"
                ],
                "contig_length_bp": row[
                    "contig_length_bp"
                ],
                "minimum_distance_to_contig_edge_bp": (
                    edge_distance
                ),
                "contig_edge_warning_lt500bp": (
                    edge_distance < 500
                ),
                "coding_codon": row[
                    "coding_codon"
                ],
                "full_CDS_no_ambiguity": (
                    int(
                        row[
                            "ambiguous_bases_in_full_CDS"
                        ]
                    ) == 0
                ),
                "translation_validated": (
                    row[
                        "CDS_translation_validated"
                    ]
                ),
                "exact_variant_clade": (
                    clade["exact_split"]
                ),
                "clade_SH_aLRT": clade[
                    "SH_aLRT"
                ],
                "clade_UFBoot": clade[
                    "UFBoot"
                ],
                "interpretation_guardrail": (
                    "assembled_CDS_supported; "
                    "raw_read_and_PTM_validation_pending"
                ),
            }
        )

    evidence = pd.DataFrame(
        evidence_rows
    ).sort_values(
        [
            "evidence_level",
            "haplotype_id",
        ]
    )

    evidence.to_csv(
        table_dir
        / "C452A_evidence_scorecard_v02.tsv",
        sep="\t",
        index=False,
    )

    guardrails = """# C452A interpretation guardrails

## Supported by current data

- Three MCRII/MrtA-like McrA proteins encode alanine at the
  1MRO-equivalent SMC452 parent-residue position.
- All three assembled CDS encode alanine with codon GCT.
- All three CDS translate exactly to the reported full-length McrA
  sequences and contain no ambiguous base at the focal codon.
- The three amino-acid haplotypes form an exact unrooted clade in the
  McrA tree, with SH-aLRT 83.1 and UFBoot 92.
- The variants occur in three distinct ANI99/AF50 clusters and two
  independent genome catalogues.

## Wording to use

“a lineage-restricted Cys-to-Ala substitution at the
1MRO-equivalent S-methyl-Cys parent-residue position”

## Wording to avoid before experimental validation

- “loss of S-methylcysteine was experimentally confirmed”
- “MCR activity is increased/decreased”
- “three independent mutations”
- “horizontal transfer is proven”
- “the substitution occurs at raw protein residue 452 in every copy”

## Remaining decisive validation

1. Map original metagenomic reads to each variant locus and quantify
   reference/alternative allele support.
2. Validate the peptide and PTM state by targeted LC-MS/MS.
3. Compare methane-forming activity of canonical-Cys and Ala variants
   in isolates, enrichments, or heterologous biochemical systems.
"""

    (
        table_dir
        / "C452A_interpretation_guardrails_v01.md"
    ).write_text(
        guardrails,
        encoding="utf-8",
    )

    qa = [
        ("MCRII_McrA_proteins", len(protein_audit)),
        (
            "MCRII_McrA_amino_acid_haplotypes",
            protein_audit[
                "haplotype_id"
            ].nunique(),
        ),
        (
            "MCRII_McrA_ANI99_clusters",
            protein_audit[
                "cluster_id"
            ].nunique(),
        ),
        (
            "C452A_proteins",
            len(variant_rows),
        ),
        (
            "C452A_amino_acid_haplotypes",
            variant_rows[
                "haplotype_id"
            ].nunique(),
        ),
        (
            "C452A_ANI99_clusters",
            variant_rows[
                "cluster_id"
            ].nunique(),
        ),
        (
            "C452A_data_sources",
            variant_rows[
                "data_source"
            ].nunique(),
        ),
        (
            "C452A_source_groups",
            variant_rows[
                "source_group"
            ].nunique(),
        ),
        (
            "C452A_all_use_GCT",
            set(
                variant_rows[
                    "coding_codon"
                ]
            ) == {"GCT"},
        ),
        (
            "C452A_all_full_CDS_unambiguous",
            variant_rows[
                "ambiguous_bases_in_full_CDS"
            ].astype(int).eq(0).all(),
        ),
        (
            "C452A_all_CDS_translation_validated",
            variant_rows[
                "CDS_translation_validated"
            ].astype(bool).all(),
        ),
        (
            "C452A_exact_unrooted_split",
            clade["exact_split"],
        ),
        (
            "C452A_clade_SH_aLRT",
            clade["SH_aLRT"],
        ),
        (
            "C452A_clade_UFBoot",
            clade["UFBoot"],
        ),
        (
            "C452A_candidates_with_contig_edge_warning_lt500bp",
            int(
                evidence[
                    "contig_edge_warning_lt500bp"
                ].sum()
            ),
        ),
        (
            "whole_genome_ANI_AF_available",
            genome_ani_available,
        ),
        (
            "phase8b_phase8c_variant_concordance",
            comparison_to_phase8b[
                "phase8b_phase8c_concordant"
            ].all(),
        ),
    ]

    with (
        table_dir
        / "phase8c_C452A_lineage_audit_QA_summary_v01.tsv"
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

    print("\nC452A evidence scorecard:")
    print(
        evidence[
            [
                "evidence_level",
                "haplotype_id",
                "analysis_id",
                "cluster_id",
                "data_source",
                "locus_type",
                "checkm2_quality_tier",
                "minimum_distance_to_contig_edge_bp",
                "contig_edge_warning_lt500bp",
                "coding_codon",
            ]
        ].to_string(index=False)
    )

    print(
        "\n[DONE] Phase 8C C452A lineage audit completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
