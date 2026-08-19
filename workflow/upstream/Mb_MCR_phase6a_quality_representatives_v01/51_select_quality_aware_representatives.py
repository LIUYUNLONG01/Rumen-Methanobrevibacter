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
        expected = int(handle.readline().strip())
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
            f"Malformed matrix: {path}; "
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
            path_map[normalize_path(value)].add(analysis_id)
            basename_map[Path(value).name].add(analysis_id)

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
            candidates = basename_map.get(
                Path(matrix_name).name,
                set(),
            )

        if len(candidates) != 1:
            raise SystemExit(
                f"Could not uniquely map matrix name: "
                f"{matrix_name}; candidates={sorted(candidates)}"
            )

        mapped.append(next(iter(candidates)))

    if len(set(mapped)) != len(mapped):
        raise SystemExit(
            "Multiple matrix rows mapped to the same analysis_id"
        )

    return mapped


def quality_rank(row: pd.Series) -> tuple:
    tier_rank = {
        "HQ_ANALYSIS_90_5": 3,
        "MQ_ANALYSIS_70_10": 2,
        "BELOW_MQ": 1,
    }.get(row["checkm2_quality_tier"], 0)

    mcr_rank = {
        "FULL_BDCGA": 5,
        "CORE_ABG": 4,
        "MCRA_PRESENT_FRAGMENTED": 3,
        "OTHER_MCR_SUBUNITS_ONLY": 2,
        "NO_MCR_HIT": 1,
    }.get(row.get("mcr_genome_status", ""), 0)

    analysis_id = row["analysis_id"]

    return (
        tier_rank,
        float(row["checkm2_quality_score"]),
        float(row["checkm2_completeness"]),
        -float(row["checkm2_contamination"]),
        1
        if row.get("source_group", "")
        == "cultured_isolate_reference"
        else 0,
        1 if "GCA_" in analysis_id else 0,
        mcr_rank,
        int(bool(row.get("has_strict_McrABG_locus", False))),
        int(bool(row.get("has_strict_mcrA", False))),
        int(float(row["assembly_N50_bp"])),
        -int(float(row["assembly_contigs"])),
        int(float(row["assembly_total_bp"])),
        analysis_id,
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--ani-threshold", type=float, default=99.0)
    parser.add_argument("--af-threshold", type=float, default=50.0)
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    quality_master_path = (
        analysis
        / "08_quality_taxonomy"
        / "02_quality_master"
        / "genome_quality_MCR_master_v01.tsv"
    )
    cluster_members_path = (
        analysis
        / "07_ani_dereplication"
        / "04_representative_centered_clusters"
        / "star_ANI99_AF50_members_with_metadata_v02.tsv"
    )
    matrix_path = (
        analysis
        / "07_ani_dereplication"
        / "01_skani_triangle"
        / "skani_ANI_full_matrix_v01.tsv"
    )
    af_path = Path(str(matrix_path) + ".af")
    manifest_path = (
        analysis
        / "07_ani_dereplication"
        / "00_inputs"
        / "skani_validated_manifest_v01.tsv"
    )

    out = (
        analysis
        / "08_quality_taxonomy"
        / "03_final_representatives"
    )
    link_dir = (
        out / "ANI99_AF50_quality_aware_genomes"
    )
    out.mkdir(parents=True, exist_ok=True)
    link_dir.mkdir(parents=True, exist_ok=True)

    quality = pd.read_csv(
        quality_master_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    clusters = pd.read_csv(
        cluster_members_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    manifest = pd.read_csv(
        manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    bool_columns = (
        "has_strict_McrABG_locus",
        "has_strict_mcrA",
    )

    for column in bool_columns:
        quality[column] = quality[column].map(
            lambda value: str(value).lower()
            in {"true", "1", "yes"}
        )

    ani_names, ani_raw = read_skani_matrix(
        matrix_path
    )
    af_names, af_raw = read_skani_matrix(
        af_path
    )

    if ani_names != af_names:
        raise SystemExit(
            "ANI and AF matrices use different orders"
        )

    if np.nanmax(af_raw) <= 1.5:
        af_raw = af_raw * 100.0

    ani = np.minimum(ani_raw, ani_raw.T)
    af = np.minimum(af_raw, af_raw.T)
    np.fill_diagonal(ani, 100.0)
    np.fill_diagonal(af, 100.0)

    matrix_ids = map_matrix_names(
        ani_names,
        manifest,
    )
    matrix_index = {
        analysis_id: position
        for position, analysis_id in enumerate(
            matrix_ids
        )
    }

    quality_index = quality.set_index(
        "analysis_id",
        drop=False,
    )

    representative_rows = []
    member_rows = []
    cluster_qa_rows = []

    for cluster_id, group in clusters.groupby(
        "cluster_id",
        sort=True,
    ):
        members = sorted(
            group["analysis_id"].tolist()
        )

        valid_centers = []

        for candidate in members:
            candidate_index = matrix_index[
                candidate
            ]

            candidate_is_valid = all(
                ani[
                    candidate_index,
                    matrix_index[member],
                ]
                >= args.ani_threshold
                and af[
                    candidate_index,
                    matrix_index[member],
                ]
                >= args.af_threshold
                for member in members
            )

            if candidate_is_valid:
                valid_centers.append(candidate)

        if not valid_centers:
            raise SystemExit(
                f"No valid center for cluster {cluster_id}"
            )

        ranked_candidates = sorted(
            (
                quality_index.loc[
                    candidate
                ]
                for candidate in valid_centers
            ),
            key=quality_rank,
            reverse=True,
        )

        representative = ranked_candidates[0]
        representative_id = representative[
            "analysis_id"
        ]
        representative_index = matrix_index[
            representative_id
        ]

        final_rep_differs = (
            representative_id
            != group[
                "representative_analysis_id"
            ].iloc[0]
        )

        rep_ani_values = []
        rep_af_values = []

        for member in members:
            member_index = matrix_index[member]
            ani_to_rep = float(
                ani[
                    member_index,
                    representative_index,
                ]
            )
            af_to_rep = float(
                af[
                    member_index,
                    representative_index,
                ]
            )
            rep_ani_values.append(ani_to_rep)
            rep_af_values.append(af_to_rep)

            member_rows.append(
                {
                    "cluster_id": cluster_id,
                    "analysis_id": member,
                    "final_representative_analysis_id": (
                        representative_id
                    ),
                    "is_final_representative": (
                        member == representative_id
                    ),
                    "ANI_to_final_representative": (
                        ani_to_rep
                    ),
                    "AF_to_final_representative": (
                        af_to_rep
                    ),
                    "valid_center_count_in_cluster": (
                        len(valid_centers)
                    ),
                    "final_rep_differs_from_provisional": (
                        final_rep_differs
                    ),
                }
            )

        representative_rows.append(
            {
                "cluster_id": cluster_id,
                "cluster_size": len(members),
                "final_representative_analysis_id": (
                    representative_id
                ),
                "provisional_representative_analysis_id": (
                    group[
                        "representative_analysis_id"
                    ].iloc[0]
                ),
                "final_rep_differs_from_provisional": (
                    final_rep_differs
                ),
                "valid_center_count": len(
                    valid_centers
                ),
                "minimum_member_ANI_to_final_rep": min(
                    rep_ani_values
                ),
                "minimum_member_AF_to_final_rep": min(
                    rep_af_values
                ),
                "checkm2_quality_tier": representative[
                    "checkm2_quality_tier"
                ],
                "checkm2_completeness": representative[
                    "checkm2_completeness"
                ],
                "checkm2_contamination": representative[
                    "checkm2_contamination"
                ],
                "checkm2_quality_score": representative[
                    "checkm2_quality_score"
                ],
                "assembly_N50_bp": representative[
                    "assembly_N50_bp"
                ],
                "assembly_contigs": representative[
                    "assembly_contigs"
                ],
                "assembly_total_bp": representative[
                    "assembly_total_bp"
                ],
                "data_source": representative[
                    "data_source"
                ],
                "source_group": representative[
                    "source_group"
                ],
                "mcr_genome_status": representative[
                    "mcr_genome_status"
                ],
                "strict_mcrA_copies": representative[
                    "strict_mcrA_copies"
                ],
                "strict_McrABG_loci": representative[
                    "strict_McrABG_loci"
                ],
                "source_snapshot_fasta": representative[
                    "source_snapshot_fasta"
                ],
            }
        )

        cluster_qa_rows.append(
            {
                "cluster_id": cluster_id,
                "cluster_size": len(members),
                "valid_center_count": len(
                    valid_centers
                ),
                "HQ_valid_centers": sum(
                    quality_index.loc[
                        candidate,
                        "checkm2_quality_tier",
                    ]
                    == "HQ_ANALYSIS_90_5"
                    for candidate in valid_centers
                ),
                "MQ_valid_centers": sum(
                    quality_index.loc[
                        candidate,
                        "checkm2_quality_tier",
                    ]
                    == "MQ_ANALYSIS_70_10"
                    for candidate in valid_centers
                ),
                "BELOW_MQ_valid_centers": sum(
                    quality_index.loc[
                        candidate,
                        "checkm2_quality_tier",
                    ]
                    == "BELOW_MQ"
                    for candidate in valid_centers
                ),
                "selected_quality_tier": representative[
                    "checkm2_quality_tier"
                ],
                "selected_representative": (
                    representative_id
                ),
            }
        )

    representatives = pd.DataFrame(
        representative_rows
    )
    final_members = pd.DataFrame(
        member_rows
    )
    cluster_qa = pd.DataFrame(
        cluster_qa_rows
    )

    representatives.to_csv(
        out / "ANI99_AF50_final_representatives_v01.tsv",
        sep="\t",
        index=False,
    )
    final_members.to_csv(
        out / "ANI99_AF50_final_cluster_members_v01.tsv",
        sep="\t",
        index=False,
    )
    cluster_qa.to_csv(
        out / "ANI99_AF50_final_representative_QA_v01.tsv",
        sep="\t",
        index=False,
    )

    for _, row in representatives.iterrows():
        source = Path(
            row["source_snapshot_fasta"]
        )
        destination = (
            link_dir
            / f"{row['final_representative_analysis_id']}.fna"
        )

        if destination.is_symlink():
            if destination.resolve() != source.resolve():
                raise SystemExit(
                    f"Conflicting symlink: {destination}"
                )
        elif destination.exists():
            raise SystemExit(
                f"Non-symlink destination exists: {destination}"
            )
        else:
            destination.symlink_to(
                source.resolve()
            )

    representative_paths = (
        representatives[
            [
                "final_representative_analysis_id",
                "source_snapshot_fasta",
            ]
        ]
        .copy()
    )
    representative_paths[
        "GTDB_input_symlink"
    ] = representative_paths[
        "final_representative_analysis_id"
    ].map(
        lambda analysis_id: str(
            link_dir / f"{analysis_id}.fna"
        )
    )
    representative_paths.to_csv(
        out / "GTDB_input_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    changed = int(
        representatives[
            "final_rep_differs_from_provisional"
        ].sum()
    )
    low_quality_clusters = int(
        (
            cluster_qa[
                "selected_quality_tier"
            ]
            == "BELOW_MQ"
        ).sum()
    )
    no_hqmq_center = int(
        (
            cluster_qa[
                [
                    "HQ_valid_centers",
                    "MQ_valid_centers",
                ]
            ].sum(axis=1)
            == 0
        ).sum()
    )

    metrics = [
        ("clusters", len(representatives)),
        (
            "final_representatives",
            len(representatives),
        ),
        (
            "representatives_changed_from_provisional",
            changed,
        ),
        (
            "HQ_final_representatives",
            int(
                (
                    representatives[
                        "checkm2_quality_tier"
                    ]
                    == "HQ_ANALYSIS_90_5"
                ).sum()
            ),
        ),
        (
            "MQ_final_representatives",
            int(
                (
                    representatives[
                        "checkm2_quality_tier"
                    ]
                    == "MQ_ANALYSIS_70_10"
                ).sum()
            ),
        ),
        (
            "BELOW_MQ_final_representatives",
            low_quality_clusters,
        ),
        (
            "clusters_without_HQ_or_MQ_valid_center",
            no_hqmq_center,
        ),
        (
            "minimum_final_rep_member_ANI",
            representatives[
                "minimum_member_ANI_to_final_rep"
            ].min(),
        ),
        (
            "minimum_final_rep_member_AF",
            representatives[
                "minimum_member_AF_to_final_rep"
            ].min(),
        ),
        (
            "clusters_with_multiple_valid_centers",
            int(
                (
                    representatives[
                        "valid_center_count"
                    ]
                    > 1
                ).sum()
            ),
        ),
    ]

    with (
        out
        / "final_representative_selection_summary_v01.tsv"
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

    print(
        f"\nGTDB-Tk input directory: {link_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
