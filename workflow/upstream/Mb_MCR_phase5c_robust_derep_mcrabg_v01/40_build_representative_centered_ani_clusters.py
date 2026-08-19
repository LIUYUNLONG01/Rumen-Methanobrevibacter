#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


def read_skani_matrix(path: Path) -> tuple[list[str], np.ndarray]:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        first = handle.readline().strip()
        expected = int(first)
        names = []
        rows = []

        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split()
            names.append(fields[0])
            rows.append([float(value) for value in fields[1:]])

    matrix = np.asarray(rows, dtype=float)

    if len(names) != expected or matrix.shape != (expected, expected):
        raise ValueError(
            f"Malformed skani matrix {path}: "
            f"expected={expected}, names={len(names)}, shape={matrix.shape}"
        )

    return names, matrix


def normalize_path(value: object) -> str:
    text = str(value).strip()
    if not text:
        return ""
    try:
        return str(Path(text).expanduser().resolve())
    except OSError:
        return str(Path(text).expanduser().absolute())


def map_matrix_names(
    matrix_names: list[str],
    manifest: pd.DataFrame,
    outdir: Path,
) -> list[str]:
    path_map: defaultdict[str, set[str]] = defaultdict(set)
    basename_map: defaultdict[str, set[str]] = defaultdict(set)

    for _, row in manifest.iterrows():
        analysis_id = row["analysis_id"].strip()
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
            path_map[normalize_path(value)].add(analysis_id)
            basename_map[Path(value).name].add(analysis_id)

    mapping_rows = []
    unresolved = []
    mapped_ids = []

    for matrix_name in matrix_names:
        candidates = set()
        method = ""

        for key in (matrix_name, normalize_path(matrix_name)):
            candidates.update(path_map.get(key, set()))

        if len(candidates) == 1:
            method = "PATH"
        elif len(candidates) == 0:
            candidates = basename_map.get(
                Path(matrix_name).name,
                set(),
            )
            if len(candidates) == 1:
                method = "UNIQUE_BASENAME"

        if len(candidates) != 1:
            unresolved.append(
                {
                    "matrix_name": matrix_name,
                    "candidate_analysis_ids": "|".join(
                        sorted(candidates)
                    ),
                }
            )
            continue

        analysis_id = next(iter(candidates))
        mapped_ids.append(analysis_id)
        mapping_rows.append(
            {
                "matrix_name": matrix_name,
                "analysis_id": analysis_id,
                "mapping_method": method,
            }
        )

    pd.DataFrame(mapping_rows).to_csv(
        outdir / "matrix_name_mapping_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(
        unresolved,
        columns=[
            "matrix_name",
            "candidate_analysis_ids",
        ],
    ).to_csv(
        outdir / "unresolved_matrix_names_v01.tsv",
        sep="\t",
        index=False,
    )

    if unresolved:
        raise SystemExit(
            f"{len(unresolved)} matrix rows could not be mapped"
        )
    if len(mapped_ids) != len(matrix_names):
        raise SystemExit("Incomplete matrix-name mapping")
    if len(set(mapped_ids)) != len(mapped_ids):
        duplicated = [
            item
            for item, count in Counter(mapped_ids).items()
            if count > 1
        ]
        raise SystemExit(
            f"Duplicate mapped analysis IDs: {duplicated[:20]}"
        )

    return mapped_ids


def metadata_priority(row: pd.Series) -> tuple:
    status_rank = {
        "FULL_BDCGA": 5,
        "CORE_ABG": 4,
        "MCRA_PRESENT_FRAGMENTED": 3,
        "OTHER_MCR_SUBUNITS_ONLY": 2,
        "NO_MCR_HIT": 1,
    }.get(row.get("mcr_genome_status", ""), 0)

    strict_copies = int(
        float(row.get("strict_mcrA_copies", 0) or 0)
    )
    genome_size = int(
        float(row.get("fasta_size_bytes", 0) or 0)
    )
    analysis_id = row["analysis_id"]

    return (
        1
        if row.get("source_group", "")
        == "cultured_isolate_reference"
        else 0,
        1 if "GCA_" in analysis_id else 0,
        status_rank,
        1 if strict_copies > 0 else 0,
        strict_copies,
        genome_size,
    )


def representative_centered_clusters(
    ids: list[str],
    ani: np.ndarray,
    af: np.ndarray,
    metadata: pd.DataFrame,
    ani_threshold: float,
    af_threshold: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    index = {genome_id: i for i, genome_id in enumerate(ids)}
    metadata_index = metadata.set_index("analysis_id")

    eligible = (
        (ani >= ani_threshold)
        & (af >= af_threshold)
    )
    np.fill_diagonal(eligible, True)

    unassigned = set(ids)
    membership_rows = []
    summary_rows = []
    cluster_number = 0

    while unassigned:
        candidate_rows = []

        for genome_id in unassigned:
            i = index[genome_id]
            neighbors = [
                other
                for other in unassigned
                if eligible[i, index[other]]
            ]
            row = metadata_index.loc[genome_id]
            candidate_rows.append(
                (
                    genome_id,
                    len(neighbors),
                    metadata_priority(row),
                )
            )

        representative, degree, _ = max(
            candidate_rows,
            key=lambda item: (
                item[1],
                item[2],
                item[0],
            ),
        )

        rep_index = index[representative]
        members = sorted(
            genome_id
            for genome_id in unassigned
            if eligible[
                rep_index,
                index[genome_id],
            ]
        )

        cluster_number += 1
        cluster_id = (
            f"STAR_ANI{ani_threshold:g}_AF"
            f"{af_threshold:g}_CL{cluster_number:04d}"
        )

        pair_ani = []
        pair_af = []
        all_pair_passes = 0
        possible_pairs = len(members) * (
            len(members) - 1
        ) // 2

        for left_position in range(len(members)):
            for right_position in range(
                left_position + 1,
                len(members),
            ):
                left = index[members[left_position]]
                right = index[members[right_position]]
                pair_ani.append(float(ani[left, right]))
                pair_af.append(float(af[left, right]))
                if eligible[left, right]:
                    all_pair_passes += 1

        rep_member_ani = [
            float(ani[rep_index, index[member]])
            for member in members
        ]
        rep_member_af = [
            float(af[rep_index, index[member]])
            for member in members
        ]

        summary_rows.append(
            {
                "cluster_id": cluster_id,
                "representative_analysis_id": representative,
                "cluster_size": len(members),
                "representative_neighbor_degree_at_selection": degree,
                "minimum_representative_member_ANI": min(
                    rep_member_ani
                ),
                "minimum_representative_member_AF": min(
                    rep_member_af
                ),
                "possible_all_member_pairs": possible_pairs,
                "all_member_pairs_meeting_threshold": all_pair_passes,
                "all_member_pair_clique": (
                    all_pair_passes == possible_pairs
                ),
                "minimum_all_pair_ANI": (
                    min(pair_ani) if pair_ani else 100.0
                ),
                "minimum_all_pair_AF": (
                    min(pair_af) if pair_af else 100.0
                ),
                "members": "|".join(members),
            }
        )

        for member in members:
            member_index = index[member]
            membership_rows.append(
                {
                    "cluster_id": cluster_id,
                    "analysis_id": member,
                    "representative_analysis_id": representative,
                    "is_representative": (
                        member == representative
                    ),
                    "ANI_to_representative": float(
                        ani[member_index, rep_index]
                    ),
                    "AF_to_representative": float(
                        af[member_index, rep_index]
                    ),
                }
            )
            unassigned.remove(member)

    membership = pd.DataFrame(membership_rows)
    summary = pd.DataFrame(summary_rows)

    if len(membership) != len(ids):
        raise SystemExit("Not all genomes were assigned")

    invalid = membership[
        (
            membership["ANI_to_representative"]
            < ani_threshold
        )
        |
        (
            membership["AF_to_representative"]
            < af_threshold
        )
    ]

    if not invalid.empty:
        raise SystemExit(
            "Representative-centered cluster contains "
            "members below the threshold"
        )

    return membership, summary


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--primary-ani", type=float, default=99.0)
    parser.add_argument("--primary-af", type=float, default=50.0)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    input_dir = (
        analysis
        / "07_ani_dereplication"
        / "00_inputs"
    )
    matrix_dir = (
        analysis
        / "07_ani_dereplication"
        / "01_skani_triangle"
    )
    old_cluster_dir = (
        analysis
        / "07_ani_dereplication"
        / "02_clusters"
    )
    out = (
        analysis
        / "07_ani_dereplication"
        / "04_representative_centered_clusters"
    )
    out.mkdir(parents=True, exist_ok=True)

    matrix_path = (
        matrix_dir
        / "skani_ANI_full_matrix_v01.tsv"
    )
    af_path = Path(str(matrix_path) + ".af")

    matrix_names, ani_raw = read_skani_matrix(
        matrix_path
    )
    af_names, af_raw = read_skani_matrix(
        af_path
    )

    if matrix_names != af_names:
        raise SystemExit("ANI and AF matrix order differs")

    if np.nanmax(af_raw) <= 1.5:
        af_raw = af_raw * 100.0
        af_scale = "fraction_to_percent"
    else:
        af_scale = "already_percent"

    # Enforce conservative bidirectional/symmetric values.
    ani = np.minimum(ani_raw, ani_raw.T)
    af = np.minimum(af_raw, af_raw.T)
    np.fill_diagonal(ani, 100.0)
    np.fill_diagonal(af, 100.0)

    manifest = pd.read_csv(
        input_dir
        / "skani_validated_manifest_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    ids = map_matrix_names(
        matrix_names,
        manifest,
        out,
    )

    if len(ids) != 1119:
        raise SystemExit(
            f"Expected 1119 genomes, observed {len(ids)}"
        )

    status = pd.read_csv(
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "05_operon_summary"
        / "genome_level_mcr_summary_v03.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )[
        [
            "analysis_id",
            "mcr_genome_status",
        ]
    ]
    copies = pd.read_csv(
        analysis
        / "06_mcra_phylogeny"
        / "01_curated_inputs"
        / "mcrA_copy_number_by_genome_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )[
        [
            "analysis_id",
            "all_mcrA_copies",
            "strict_mcrA_copies",
        ]
    ]

    metadata = (
        manifest.drop_duplicates("analysis_id")
        .merge(
            status,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            copies,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
    )
    metadata[
        [
            "all_mcrA_copies",
            "strict_mcrA_copies",
        ]
    ] = metadata[
        [
            "all_mcrA_copies",
            "strict_mcrA_copies",
        ]
    ].fillna("0")

    sensitivity_rows = []
    primary_membership = None
    primary_summary = None

    for ani_threshold, af_threshold in (
        (99.0, 30.0),
        (99.0, 50.0),
        (99.0, 70.0),
        (95.0, 50.0),
    ):
        membership, summary = (
            representative_centered_clusters(
                ids=ids,
                ani=ani,
                af=af,
                metadata=metadata,
                ani_threshold=ani_threshold,
                af_threshold=af_threshold,
            )
        )

        label = (
            f"ANI{ani_threshold:g}_AF"
            f"{af_threshold:g}"
        )
        membership.to_csv(
            out
            / f"star_{label}_members_v01.tsv",
            sep="\t",
            index=False,
        )
        summary.to_csv(
            out
            / f"star_{label}_summary_v01.tsv",
            sep="\t",
            index=False,
        )

        sensitivity_rows.append(
            {
                "ANI_threshold": ani_threshold,
                "AF_threshold": af_threshold,
                "star_cluster_count": len(summary),
                "singleton_clusters": int(
                    (summary["cluster_size"] == 1).sum()
                ),
                "multi_genome_clusters": int(
                    (summary["cluster_size"] > 1).sum()
                ),
                "largest_cluster_size": int(
                    summary["cluster_size"].max()
                ),
                "non_clique_clusters": int(
                    (~summary["all_member_pair_clique"]).sum()
                ),
                "minimum_representative_member_ANI": float(
                    summary[
                        "minimum_representative_member_ANI"
                    ].min()
                ),
                "minimum_representative_member_AF": float(
                    summary[
                        "minimum_representative_member_AF"
                    ].min()
                ),
            }
        )

        if (
            ani_threshold == args.primary_ani
            and af_threshold == args.primary_af
        ):
            primary_membership = membership
            primary_summary = summary

    if primary_membership is None:
        raise SystemExit("Primary threshold was not run")

    primary_membership = primary_membership.merge(
        metadata,
        on="analysis_id",
        how="left",
        validate="one_to_one",
    )
    primary_membership.to_csv(
        out
        / "star_ANI99_AF50_members_with_metadata_v01.tsv",
        sep="\t",
        index=False,
    )

    representatives = primary_membership[
        primary_membership["is_representative"]
    ].copy()
    representatives.to_csv(
        out
        / "star_ANI99_AF50_provisional_representatives_v01.tsv",
        sep="\t",
        index=False,
    )

    # Compare against the earlier single-linkage output.
    old_path = (
        old_cluster_dir
        / "ani99_af50_cluster_members_v02.tsv"
    )
    comparison_rows = []

    if old_path.exists():
        old = pd.read_csv(
            old_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )[
            [
                "analysis_id",
                "ani99_af50_cluster",
            ]
        ]
        merged = old.merge(
            primary_membership[
                [
                    "analysis_id",
                    "cluster_id",
                ]
            ],
            on="analysis_id",
            how="inner",
            validate="one_to_one",
        )

        for old_cluster, group in merged.groupby(
            "ani99_af50_cluster"
        ):
            star_count = group["cluster_id"].nunique()
            comparison_rows.append(
                {
                    "old_single_linkage_cluster": old_cluster,
                    "old_cluster_size": len(group),
                    "representative_centered_clusters": star_count,
                    "was_split_by_representative_centered_method": (
                        star_count > 1
                    ),
                }
            )

        pd.DataFrame(comparison_rows).to_csv(
            out
            / "single_linkage_vs_star_cluster_comparison_v01.tsv",
            sep="\t",
            index=False,
        )

    haplotypes = pd.read_csv(
        analysis
        / "07_ani_dereplication"
        / "02_clusters"
        / "mcrA_haplotypes_by_ani99_cluster_v02.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    haplotypes.drop(
        columns=[
            column
            for column in (
                "ani99_af50_cluster",
                "is_provisional_cluster_representative",
            )
            if column in haplotypes.columns
        ]
    ).merge(
        primary_membership[
            [
                "analysis_id",
                "cluster_id",
                "representative_analysis_id",
                "is_representative",
            ]
        ],
        on="analysis_id",
        how="left",
        validate="many_to_one",
    ).to_csv(
        out
        / "mcrA_haplotypes_by_star_ANI99_AF50_v01.tsv",
        sep="\t",
        index=False,
    )

    sensitivity = pd.DataFrame(
        sensitivity_rows
    )
    sensitivity.to_csv(
        out
        / "star_cluster_threshold_sensitivity_v01.tsv",
        sep="\t",
        index=False,
    )

    old_cluster_count = None
    old_nonclique = None
    old_largest = None
    old_summary_path = (
        old_cluster_dir
        / "ani99_af50_cluster_summary_v02.tsv"
    )
    if old_summary_path.exists():
        old_summary = pd.read_csv(
            old_summary_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        old_cluster_count = len(old_summary)
        old_nonclique = int(
            sum(
                value.lower() != "true"
                for value in old_summary[
                    "is_complete_linkage_clique"
                ]
            )
        )
        old_largest = int(
            pd.to_numeric(
                old_summary["cluster_size"]
            ).max()
        )

    metrics = [
        ("genomes", len(ids)),
        ("AF_scale", af_scale),
        (
            "old_single_linkage_cluster_count",
            old_cluster_count,
        ),
        (
            "old_single_linkage_nonclique_clusters",
            old_nonclique,
        ),
        (
            "old_single_linkage_largest_cluster",
            old_largest,
        ),
        (
            "star_ANI99_AF50_cluster_count",
            len(primary_summary),
        ),
        (
            "star_ANI99_AF50_singletons",
            int(
                (
                    primary_summary["cluster_size"]
                    == 1
                ).sum()
            ),
        ),
        (
            "star_ANI99_AF50_largest_cluster",
            int(
                primary_summary["cluster_size"].max()
            ),
        ),
        (
            "star_ANI99_AF50_nonclique_clusters",
            int(
                (
                    ~primary_summary[
                        "all_member_pair_clique"
                    ]
                ).sum()
            ),
        ),
        (
            "minimum_rep_member_ANI",
            float(
                primary_summary[
                    "minimum_representative_member_ANI"
                ].min()
            ),
        ),
        (
            "minimum_rep_member_AF",
            float(
                primary_summary[
                    "minimum_representative_member_AF"
                ].min()
            ),
        ),
        (
            "old_clusters_split_by_star_method",
            int(
                sum(
                    row[
                        "was_split_by_representative_centered_method"
                    ]
                    for row in comparison_rows
                )
            )
            if comparison_rows
            else None,
        ),
    ]

    with (
        out / "representative_centered_ANI_QA_v01.tsv"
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
        writer.writerows(metrics)

    for key, value in metrics:
        print(f"{key}: {value}")

    print("\nSensitivity:")
    print(sensitivity.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
