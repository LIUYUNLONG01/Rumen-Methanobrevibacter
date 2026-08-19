#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def normalize_partial(value: object) -> str:
    text = str(value).strip()
    if text in {"", "nan", "None"}:
        return ""
    try:
        return f"{int(float(text)):02d}"
    except ValueError:
        return text.zfill(2)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    curated = (
        analysis
        / "06_mcra_phylogeny"
        / "01_curated_inputs"
    )
    root = (
        analysis
        / "06_mcrabg_phylogeny"
        / "01_inputs"
    )
    root.mkdir(parents=True, exist_ok=True)

    loci = pd.read_csv(
        curated / "fusion_aware_mcr_loci_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    members = pd.read_csv(
        curated
        / "fusion_aware_mcr_locus_members_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    fusion_candidates = pd.read_csv(
        curated / "mcrDG_fusion_candidates_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    strict_mcra = pd.read_csv(
        curated / "mcrA_strict_full_length_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    manifest = pd.read_csv(
        analysis
        / "01_manifest"
        / "MCR_input_manifest_snapshot_v10_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    for column in (
        "hmm_coverage",
        "protein_alignment_coverage",
        "protein_length_aa",
        "gene_start",
        "gene_end",
        "selected_score",
        "score_over_threshold",
        "env_from",
        "env_to",
        "ali_from",
        "ali_to",
    ):
        if column in members.columns:
            members[column] = pd.to_numeric(
                members[column],
                errors="coerce",
            )

    members["partial_code_normalized"] = members[
        "partial_code"
    ].map(normalize_partial)

    strict_mcrA_ids = set(strict_mcra["protein_id"])

    candidate_locus_types = {
        "MCRI_LIKE_BDCGA",
        "MCRII_LIKE_BDGA",
        "MCRII_LIKE_BDGA_DG_FUSION",
        "CORE_ABG_OTHER",
    }

    candidate_loci = loci[
        loci["locus_type"].isin(
            candidate_locus_types
        )
    ].copy()

    selected_rows = []
    excluded_rows = []
    required_protein_ids = set()
    fusion_g_coordinates = {}

    passing_raw = pd.read_csv(
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "04_mcr_hits"
        / "passing_mcr_hits_raw_v03.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    for column in (
        "env_from",
        "env_to",
        "ali_from",
        "ali_to",
        "hmm_coverage",
        "protein_alignment_coverage",
    ):
        passing_raw[column] = pd.to_numeric(
            passing_raw[column],
            errors="coerce",
        )

    for protein_id, group in passing_raw[
        passing_raw["gene"] == "mcrG"
    ].groupby("protein_id"):
        best = group.sort_values(
            ["score_over_threshold", "selected_score"],
            ascending=[False, False],
        ).iloc[0]
        fusion_g_coordinates[protein_id] = {
            "env_from": int(best["env_from"]),
            "env_to": int(best["env_to"]),
            "ali_from": int(best["ali_from"]),
            "ali_to": int(best["ali_to"]),
            "hmm_coverage": float(best["hmm_coverage"]),
            "protein_alignment_coverage": float(
                best["protein_alignment_coverage"]
            ),
        }

    for _, locus in candidate_loci.iterrows():
        locus_id = locus["locus_id"]
        group = members[
            members["locus_id"] == locus_id
        ].copy()

        a_rows = group[
            group["protein_call"] == "mcrA"
        ]
        b_rows = group[
            group["protein_call"] == "mcrB"
        ]
        g_rows = group[
            group["protein_call"].isin(
                ["mcrG", "mcrDG_fusion"]
            )
        ]

        reasons = []
        if len(a_rows) != 1:
            reasons.append(
                f"MCRA_COUNT_{len(a_rows)}"
            )
        if len(b_rows) != 1:
            reasons.append(
                f"MCRB_COUNT_{len(b_rows)}"
            )
        if len(g_rows) != 1:
            reasons.append(
                f"MCRG_COUNT_{len(g_rows)}"
            )

        if reasons:
            excluded_rows.append(
                {
                    **locus.to_dict(),
                    "exclusion_reason": ";".join(reasons),
                }
            )
            continue

        a = a_rows.iloc[0]
        b = b_rows.iloc[0]
        g = g_rows.iloc[0]

        if a["protein_id"] not in strict_mcrA_ids:
            reasons.append("MCRA_NOT_STRICT_FULL_LENGTH")

        for label, row in (
            ("MCRB", b),
            ("MCRG", g),
        ):
            if row["partial_code_normalized"] != "00":
                reasons.append(f"{label}_PRODIGAL_PARTIAL")

        if float(b["hmm_coverage"]) < 0.90:
            reasons.append("MCRB_HMM_COVERAGE_LT_0.90")
        if (
            float(b["protein_alignment_coverage"])
            < 0.85
        ):
            reasons.append(
                "MCRB_PROTEIN_COVERAGE_LT_0.85"
            )

        if g["protein_call"] == "mcrG":
            if float(g["hmm_coverage"]) < 0.90:
                reasons.append(
                    "MCRG_HMM_COVERAGE_LT_0.90"
                )
            if (
                float(g["protein_alignment_coverage"])
                < 0.85
            ):
                reasons.append(
                    "MCRG_PROTEIN_COVERAGE_LT_0.85"
                )
        else:
            fusion = fusion_g_coordinates.get(
                g["protein_id"]
            )
            if fusion is None:
                reasons.append(
                    "MCRDG_FUSION_G_DOMAIN_MISSING"
                )
            else:
                if fusion["hmm_coverage"] < 0.90:
                    reasons.append(
                        "FUSION_MCRG_HMM_COVERAGE_LT_0.90"
                    )

        if reasons:
            excluded_rows.append(
                {
                    **locus.to_dict(),
                    "mcrA_protein_id": a["protein_id"],
                    "mcrB_protein_id": b["protein_id"],
                    "mcrG_or_fusion_protein_id": g[
                        "protein_id"
                    ],
                    "exclusion_reason": ";".join(reasons),
                }
            )
            continue

        selected_rows.append(
            {
                **locus.to_dict(),
                "mcrA_protein_id": a["protein_id"],
                "mcrB_protein_id": b["protein_id"],
                "mcrG_protein_id": (
                    g["protein_id"]
                    if g["protein_call"] == "mcrG"
                    else ""
                ),
                "mcrDG_fusion_protein_id": (
                    g["protein_id"]
                    if g["protein_call"]
                    == "mcrDG_fusion"
                    else ""
                ),
                "mcrG_sequence_mode": (
                    "FULL_PROTEIN"
                    if g["protein_call"] == "mcrG"
                    else "FUSION_G_ENV_DOMAIN"
                ),
            }
        )
        required_protein_ids.update(
            [
                a["protein_id"],
                b["protein_id"],
                g["protein_id"],
            ]
        )

    selected = pd.DataFrame(selected_rows)
    excluded = pd.DataFrame(excluded_rows)

    selected.to_csv(
        root / "mcrABG_selected_loci_v01.tsv",
        sep="\t",
        index=False,
    )
    excluded.to_csv(
        root / "mcrABG_excluded_loci_v01.tsv",
        sep="\t",
        index=False,
    )

    combined_faa = (
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "02_combined_proteins"
        / "all_snapshot_v10_unique_proteins.faa"
    )

    sequences = {}
    for record in SeqIO.parse(
        str(combined_faa),
        "fasta",
    ):
        if record.id in required_protein_ids:
            sequences[record.id] = record

    missing = required_protein_ids - set(sequences)
    if missing:
        raise SystemExit(
            f"Missing required proteins: {len(missing)}"
        )

    locus_component_sequences = {}
    for _, row in selected.iterrows():
        locus_id = row["locus_id"]

        a_record = sequences[
            row["mcrA_protein_id"]
        ]
        b_record = sequences[
            row["mcrB_protein_id"]
        ]

        if row["mcrG_sequence_mode"] == "FULL_PROTEIN":
            g_record = sequences[
                row["mcrG_protein_id"]
            ]
            g_sequence = str(g_record.seq)
        else:
            fusion_id = row[
                "mcrDG_fusion_protein_id"
            ]
            fusion_record = sequences[fusion_id]
            coordinates = fusion_g_coordinates[
                fusion_id
            ]
            start = coordinates["env_from"] - 1
            end = coordinates["env_to"]
            g_sequence = str(
                fusion_record.seq[start:end]
            )

        locus_component_sequences[locus_id] = {
            "mcrA": str(a_record.seq),
            "mcrB": str(b_record.seq),
            "mcrG": g_sequence,
        }

    hash_groups: defaultdict[str, list[str]] = defaultdict(list)

    for locus_id, components in locus_component_sequences.items():
        digest = hashlib.sha256(
            (
                components["mcrA"]
                + "|"
                + components["mcrB"]
                + "|"
                + components["mcrG"]
            ).encode()
        ).hexdigest()
        hash_groups[digest].append(locus_id)

    selected_index = selected.set_index("locus_id")
    hap_rows = []
    member_rows = []
    a_records = []
    b_records = []
    g_records = []

    for ordinal, digest in enumerate(
        sorted(hash_groups),
        start=1,
    ):
        hap_id = f"MCRABG_HAP{ordinal:04d}"
        locus_ids = sorted(hash_groups[digest])
        candidate_rows = selected_index.loc[
            locus_ids
        ].reset_index()

        candidate_rows["cultured"] = (
            candidate_rows["analysis_id"].map(
                manifest.set_index("analysis_id")[
                    "source_group"
                ].to_dict()
            )
            == "cultured_isolate_reference"
        )
        representative = (
            candidate_rows.sort_values(
                [
                    "cultured",
                    "analysis_id",
                    "locus_id",
                ],
                ascending=[False, True, True],
            )
            .iloc[0]
        )

        rep_locus = representative["locus_id"]
        components = locus_component_sequences[
            rep_locus
        ]

        a_records.append(
            SeqRecord(
                seq=SeqIO.Seq(components["mcrA"])
                if False
                else sequences[
                    representative[
                        "mcrA_protein_id"
                    ]
                ].seq,
                id=hap_id,
                description=(
                    f"representative_locus={rep_locus} "
                    f"members={len(locus_ids)} "
                    f"locus_type={representative['locus_type']}"
                ),
            )
        )
        b_records.append(
            SeqRecord(
                seq=sequences[
                    representative[
                        "mcrB_protein_id"
                    ]
                ].seq,
                id=hap_id,
                description=(
                    f"representative_locus={rep_locus}"
                ),
            )
        )

        from Bio.Seq import Seq
        g_records.append(
            SeqRecord(
                seq=Seq(components["mcrG"]),
                id=hap_id,
                description=(
                    f"representative_locus={rep_locus} "
                    f"mode={representative['mcrG_sequence_mode']}"
                ),
            )
        )

        locus_type_counts = Counter(
            candidate_rows["locus_type"]
        )

        hap_rows.append(
            {
                "mcrABG_haplotype_id": hap_id,
                "sha256": digest,
                "locus_count": len(locus_ids),
                "genome_count": candidate_rows[
                    "analysis_id"
                ].nunique(),
                "representative_locus_id": rep_locus,
                "representative_analysis_id": (
                    representative["analysis_id"]
                ),
                "representative_locus_type": (
                    representative["locus_type"]
                ),
                "locus_type_counts": "|".join(
                    f"{key}:{value}"
                    for key, value in sorted(
                        locus_type_counts.items()
                    )
                ),
                "mcrA_length_aa": len(
                    components["mcrA"]
                ),
                "mcrB_length_aa": len(
                    components["mcrB"]
                ),
                "mcrG_length_aa": len(
                    components["mcrG"]
                ),
            }
        )

        for locus_id in locus_ids:
            locus_row = selected_index.loc[
                locus_id
            ]
            member_rows.append(
                {
                    "mcrABG_haplotype_id": hap_id,
                    "sha256": digest,
                    **locus_row.to_dict(),
                    "locus_id": locus_id,
                    "is_haplotype_representative": (
                        locus_id == rep_locus
                    ),
                }
            )

    SeqIO.write(
        a_records,
        root / "mcrA_locus_haplotypes_v01.faa",
        "fasta",
    )
    SeqIO.write(
        b_records,
        root / "mcrB_locus_haplotypes_v01.faa",
        "fasta",
    )
    SeqIO.write(
        g_records,
        root / "mcrG_locus_haplotypes_v01.faa",
        "fasta",
    )
    pd.DataFrame(hap_rows).to_csv(
        root / "mcrABG_haplotype_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(member_rows).to_csv(
        root / "mcrABG_haplotype_member_map_v01.tsv",
        sep="\t",
        index=False,
    )

    metrics = [
        ("candidate_loci", len(candidate_loci)),
        ("selected_core_ABG_loci", len(selected)),
        ("excluded_loci", len(excluded)),
        ("exact_McrABG_haplotypes", len(hap_rows)),
        (
            "selected_fusion_loci",
            int(
                (
                    selected["mcrG_sequence_mode"]
                    == "FUSION_G_ENV_DOMAIN"
                ).sum()
            )
            if not selected.empty
            else 0,
        ),
    ]
    pd.DataFrame(
        metrics,
        columns=["metric", "value"],
    ).to_csv(
        root / "mcrABG_input_QA_v01.tsv",
        sep="\t",
        index=False,
    )

    for key, value in metrics:
        print(f"{key}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
