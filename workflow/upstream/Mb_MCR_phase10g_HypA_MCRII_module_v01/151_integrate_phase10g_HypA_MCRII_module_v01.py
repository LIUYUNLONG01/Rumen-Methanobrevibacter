#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, spearmanr, wilcoxon


def read_tsv(path: Path, dtype: object | None = None) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(f"Required input missing: {path}")
    return pd.read_csv(path, sep="\t", dtype=dtype, keep_default_na=False)


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def write_metrics(path: Path, rows: list[tuple[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(rows)


def bh_adjust(values: pd.Series) -> np.ndarray:
    numeric = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    output = np.full(len(numeric), np.nan, dtype=float)
    valid_indices = np.flatnonzero(np.isfinite(numeric))
    if not len(valid_indices):
        return output
    pvalues = numeric[valid_indices]
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    m = len(ranked)
    adjusted_ranked = ranked * m / np.arange(1, m + 1, dtype=float)
    adjusted_ranked = np.minimum.accumulate(adjusted_ranked[::-1])[::-1]
    adjusted_ranked = np.clip(adjusted_ranked, 0.0, 1.0)
    restored = np.empty(m, dtype=float)
    restored[order] = adjusted_ranked
    output[valid_indices] = restored
    return output


def parse_hmmscan_tblout(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(maxsplit=18)
            if len(fields) < 18:
                continue
            rows.append(
                {
                    "KO": fields[0],
                    "protein_id": fields[2],
                    "full_evalue": float(fields[4]),
                    "full_score": float(fields[5]),
                    "best_domain_evalue": float(fields[7]),
                    "best_domain_score": float(fields[8]),
                    "target_description": fields[18] if len(fields) > 18 else "",
                }
            )
    return pd.DataFrame(rows)


def parse_hmmscan_domtblout(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(maxsplit=22)
            if len(fields) < 22:
                continue
            rows.append(
                {
                    "KO": fields[0],
                    "protein_id": fields[3],
                    "domain_i_evalue": float(fields[12]),
                    "domain_score": float(fields[13]),
                    "domain_alignment_from": int(fields[17]),
                    "domain_alignment_to": int(fields[18]),
                }
            )
    return pd.DataFrame(rows)


def parse_kofam_detail(path: Path) -> pd.DataFrame:
    rows = []
    ko_pattern = re.compile(r"^K\d{5}$")
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            ko_index = next(
                (
                    index
                    for index, value in enumerate(fields)
                    if ko_pattern.match(value.strip())
                ),
                None,
            )
            if ko_index is None:
                continue
            marker = fields[0].strip()
            query_id = fields[ko_index - 1].strip() if marker == "*" else fields[0].strip()
            threshold = pd.to_numeric(
                fields[ko_index + 1] if len(fields) > ko_index + 1 else "",
                errors="coerce",
            )
            score = pd.to_numeric(
                fields[ko_index + 2] if len(fields) > ko_index + 2 else "",
                errors="coerce",
            )
            evalue = pd.to_numeric(
                fields[ko_index + 3] if len(fields) > ko_index + 3 else "",
                errors="coerce",
            )
            definition = "\t".join(fields[ko_index + 4 :]).strip()
            passed = marker == "*" or (
                np.isfinite(threshold) and np.isfinite(score) and score >= threshold
            )
            rows.append(
                {
                    "protein_id": query_id,
                    "KO": fields[ko_index].strip(),
                    "KO_threshold": threshold,
                    "KO_score": score,
                    "KO_evalue": evalue,
                    "KO_definition": definition,
                    "KO_threshold_pass": passed,
                }
            )
    return pd.DataFrame(rows)


def parse_pfam(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(maxsplit=22)
            if len(fields) < 22:
                continue
            rows.append(
                {
                    "protein_id": fields[3],
                    "Pfam_name": fields[0],
                    "Pfam_accession": fields[1],
                    "Pfam_i_evalue": float(fields[12]),
                    "Pfam_score": float(fields[13]),
                    "Pfam_description": fields[22] if len(fields) > 22 else "",
                }
            )
    return pd.DataFrame(rows)


def parse_swissprot(path: Path) -> pd.DataFrame:
    columns = [
        "protein_id",
        "subject_id",
        "percent_identity",
        "alignment_length",
        "query_length",
        "subject_length",
        "evalue",
        "bitscore",
        "query_coverage",
        "title",
    ]
    table = pd.read_csv(path, sep="\t", names=columns, header=None, keep_default_na=False)
    for column in (
        "percent_identity",
        "alignment_length",
        "query_length",
        "subject_length",
        "evalue",
        "bitscore",
        "query_coverage",
    ):
        table[column] = pd.to_numeric(table[column], errors="coerce")
    return table


def best_hit(
    table: pd.DataFrame,
    query_column: str,
    sort_columns: list[str],
    ascending: list[bool],
) -> pd.DataFrame:
    if table.empty:
        return pd.DataFrame(columns=[query_column])
    return (
        table.sort_values(sort_columns, ascending=ascending, na_position="last")
        .groupby(query_column, as_index=False, sort=False)
        .head(1)
        .reset_index(drop=True)
    )


def alignment_p_distance(path: Path) -> pd.DataFrame:
    records = list(SeqIO.parse(path, "fasta"))
    identifiers = [record.id for record in records]
    sequences = [str(record.seq).upper() for record in records]
    matrix = np.zeros((len(records), len(records)), dtype=float)
    for first in range(len(records)):
        for second in range(first + 1, len(records)):
            valid = [
                (a, b)
                for a, b in zip(sequences[first], sequences[second])
                if a not in {"-", "X", "?"} and b not in {"-", "X", "?"}
            ]
            distance = np.nan if not valid else sum(a != b for a, b in valid) / len(valid)
            matrix[first, second] = distance
            matrix[second, first] = distance
    return pd.DataFrame(matrix, index=identifiers, columns=identifiers)


def upper_triangle(matrix: pd.DataFrame, order: list[str]) -> np.ndarray:
    array = matrix.loc[order, order].to_numpy(dtype=float)
    indices = np.triu_indices(len(order), k=1)
    return array[indices]


def permutation_correlation(
    first: pd.DataFrame,
    second: pd.DataFrame,
    order: list[str],
    permutations: int,
    seed: int,
) -> dict[str, float]:
    first_vector = upper_triangle(first, order)
    second_vector = upper_triangle(second, order)
    valid = np.isfinite(first_vector) & np.isfinite(second_vector)
    observed = spearmanr(first_vector[valid], second_vector[valid]).statistic
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(permutations):
        permuted_order = list(rng.permutation(order))
        permuted_vector = upper_triangle(second, permuted_order)
        current_valid = np.isfinite(first_vector) & np.isfinite(permuted_vector)
        statistic = spearmanr(
            first_vector[current_valid], permuted_vector[current_valid]
        ).statistic
        if np.isfinite(statistic) and abs(statistic) >= abs(observed):
            exceed += 1
    return {
        "Spearman_rho": float(observed),
        "permutation_p_two_sided": (exceed + 1) / (permutations + 1),
        "pairwise_distances": int(valid.sum()),
    }


def partial_permutation_correlation(
    hypa: pd.DataFrame,
    mcra: pd.DataFrame,
    species: pd.DataFrame,
    order: list[str],
    permutations: int,
    seed: int,
) -> dict[str, float]:
    hypa_vector = upper_triangle(hypa, order)
    mcra_vector = upper_triangle(mcra, order)
    species_vector = upper_triangle(species, order)
    valid = (
        np.isfinite(hypa_vector)
        & np.isfinite(mcra_vector)
        & np.isfinite(species_vector)
    )
    design = np.column_stack([np.ones(valid.sum()), species_vector[valid]])
    hypa_residual = hypa_vector[valid] - design @ np.linalg.lstsq(
        design, hypa_vector[valid], rcond=None
    )[0]
    mcra_residual = mcra_vector[valid] - design @ np.linalg.lstsq(
        design, mcra_vector[valid], rcond=None
    )[0]
    observed = spearmanr(hypa_residual, mcra_residual).statistic
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(permutations):
        permuted_order = list(rng.permutation(order))
        permuted_mcra = upper_triangle(mcra, permuted_order)[valid]
        permuted_residual = permuted_mcra - design @ np.linalg.lstsq(
            design, permuted_mcra, rcond=None
        )[0]
        statistic = spearmanr(hypa_residual, permuted_residual).statistic
        if np.isfinite(statistic) and abs(statistic) >= abs(observed):
            exceed += 1
    return {
        "partial_Spearman_rho_controlling_species_distance": float(observed),
        "permutation_p_two_sided": (exceed + 1) / (permutations + 1),
        "pairwise_distances": int(valid.sum()),
    }


def long_distance_table(
    matrices: dict[str, pd.DataFrame], order: list[str]
) -> pd.DataFrame:
    rows = []
    for first_index in range(len(order)):
        for second_index in range(first_index + 1, len(order)):
            row = {
                "cluster_1": order[first_index],
                "cluster_2": order[second_index],
            }
            for name, matrix in matrices.items():
                row[name] = matrix.loc[order[first_index], order[second_index]]
            rows.append(row)
    return pd.DataFrame(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--permutations", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20260729)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    base = analysis / "20_rumen_pangenome" / "09_HypA_MCRII_module"
    input_dir = base / "01_inputs"
    targeted_raw = base / "02_targeted_hydrogenase_scan" / "00_raw"
    targeted_parsed = base / "02_targeted_hydrogenase_scan" / "01_parsed"
    neighbor_raw = base / "03_neighborhood_annotation" / "00_raw"
    neighbor_parsed = base / "03_neighborhood_annotation" / "01_parsed"
    phylo_dir = base / "04_phylogeny"
    summary_dir = base / "05_summary"
    qa_dir = base / "00_QA"
    for directory in (targeted_parsed, neighbor_parsed, summary_dir):
        directory.mkdir(parents=True, exist_ok=True)

    profile_registry_path = input_dir / "selected_hydrogenase_methanogenesis_KOfam_profiles_v01.tsv"
    auxiliary_path = input_dir / "phase10g_auxiliary_resource_paths_v01.tsv"
    cluster_pairs_path = input_dir / "HypA_McrA_cluster_pair_registry_v01.tsv"
    selected_neighborhoods_path = input_dir / "MCRII_HypA_8_selected_neighborhood_genes_v01.tsv"
    tblout_path = targeted_raw / "targeted_KOfam_tblout_v01.tsv"
    domtblout_path = targeted_raw / "targeted_KOfam_domtblout_v01.tsv"
    neighbor_kofam_path = neighbor_raw / "neighborhood_kofam_detail_v01.tsv"
    neighbor_pfam_path = neighbor_raw / "neighborhood_pfam_domtblout_v01.tsv"
    neighbor_swiss_path = neighbor_raw / "neighborhood_swissprot_hits_v01.tsv"
    hypa_alignment_path = phylo_dir / "OG0002535_cluster_alignment_v01.faa"
    mcra_alignment_path = phylo_dir / "MCRII_McrA_cluster_alignment_v01.faa"

    required = [
        profile_registry_path,
        auxiliary_path,
        cluster_pairs_path,
        selected_neighborhoods_path,
        tblout_path,
        domtblout_path,
        neighbor_kofam_path,
        neighbor_pfam_path,
        neighbor_swiss_path,
        hypa_alignment_path,
        mcra_alignment_path,
    ]
    for path in required:
        if not path.is_file():
            raise SystemExit(f"Required Phase 10G input missing: {path}")

    profiles = read_tsv(profile_registry_path)
    auxiliary = read_tsv(auxiliary_path, dtype=str)
    cluster_pairs = read_tsv(cluster_pairs_path, dtype=str)
    selected_neighborhoods = read_tsv(selected_neighborhoods_path)
    resource = dict(zip(auxiliary["resource"], auxiliary["path"]))
    protein_map = read_tsv(Path(resource["protein_to_family_map"]), dtype=str)
    manifest = read_tsv(Path(resource["master_manifest"]), dtype=str)
    cluster_covariates = read_tsv(Path(resource["cluster_covariates"]), dtype=str)
    matched_pairs = read_tsv(Path(resource["matched_pairs"]), dtype=str)

    tblout = parse_hmmscan_tblout(tblout_path)
    domtblout = parse_hmmscan_domtblout(domtblout_path)
    best_domain = (
        domtblout.sort_values(
            ["domain_score", "domain_i_evalue"], ascending=[False, True]
        )
        .groupby(["protein_id", "KO"], as_index=False)
        .head(1)[
            [
                "protein_id",
                "KO",
                "domain_i_evalue",
                "domain_score",
                "domain_alignment_from",
                "domain_alignment_to",
            ]
        ]
    )
    targeted_hits = (
        tblout.merge(
            best_domain,
            on=["protein_id", "KO"],
            how="left",
            validate="one_to_one",
        )
        .merge(
            profiles[["KO", "categories", "threshold", "score_type", "definition"]],
            on="KO",
            how="left",
            validate="many_to_one",
        )
    )
    targeted_hits["threshold"] = pd.to_numeric(
        targeted_hits["threshold"], errors="coerce"
    )
    targeted_hits["threshold_score"] = np.where(
        targeted_hits["score_type"].eq("domain"),
        targeted_hits["domain_score"],
        targeted_hits["full_score"],
    )
    targeted_hits["KO_threshold_pass"] = targeted_hits["threshold"].notna() & targeted_hits[
        "threshold_score"
    ].ge(targeted_hits["threshold"])
    threshold_hits = targeted_hits[targeted_hits["KO_threshold_pass"]].copy()
    threshold_hits = threshold_hits.merge(
        protein_map[["protein_id", "analysis_id", "family_id", "family_source"]],
        on="protein_id",
        how="left",
        validate="many_to_one",
    )
    if threshold_hits["family_id"].eq("").any():
        raise SystemExit("Some targeted KOfam hits lack family mapping")
    threshold_hits = threshold_hits.merge(
        manifest[
            [
                "analysis_id",
                "cluster_id",
                "assigned_species",
                "MCR_state_v01",
                "checkm2_quality_tier",
                "checkm2_completeness",
            ]
        ],
        on="analysis_id",
        how="left",
        validate="many_to_one",
    )
    threshold_hits.to_csv(
        targeted_parsed / "targeted_KOfam_threshold_protein_hits_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    family_ko = (
        threshold_hits.groupby(
            ["KO", "definition", "categories", "family_id", "family_source"],
            as_index=False,
        )
        .agg(
            protein_hits=("protein_id", "nunique"),
            genomes=("analysis_id", "nunique"),
            ANI_clusters=("cluster_id", "nunique"),
            species=(
                "assigned_species",
                lambda values: len({value for value in values if value}),
            ),
            maximum_score=("threshold_score", "max"),
        )
    )
    family_ko.to_csv(
        targeted_parsed / "targeted_KOfam_family_assignments_v01.tsv",
        sep="\t",
        index=False,
    )

    cluster_ko_presence = (
        threshold_hits.assign(present=1)
        .pivot_table(
            index="cluster_id",
            columns="KO",
            values="present",
            aggfunc="max",
            fill_value=0,
        )
        .astype(np.uint8)
    )
    all_clusters = sorted(cluster_covariates["cluster_id"].unique())
    cluster_ko_presence = cluster_ko_presence.reindex(index=all_clusters, fill_value=0)
    cluster_ko_presence.to_csv(
        targeted_parsed / "targeted_KOfam_cluster_presence_matrix_v01.tsv",
        sep="\t",
    )

    states = cluster_covariates.set_index("cluster_id")["MCR_state_v01"].to_dict()
    primary_clusters = [
        cluster
        for cluster in all_clusters
        if states.get(cluster, "")
        in {"MCRI_AND_MCRII_DUAL", "MCRII_ONLY", "MCRI_ONLY"}
    ]
    case_clusters = [
        cluster
        for cluster in primary_clusters
        if states[cluster] in {"MCRI_AND_MCRII_DUAL", "MCRII_ONLY"}
    ]
    control_clusters = [
        cluster for cluster in primary_clusters if states[cluster] == "MCRI_ONLY"
    ]
    pair_table = matched_pairs[
        matched_pairs["contrast_id"].eq("MCRII_PRESENT_vs_MCRI_ONLY")
    ].copy()

    module_rows = []
    for _, profile in profiles[profiles["profile_available"].map(bool_value)].iterrows():
        ko = profile["KO"]
        presence = (
            cluster_ko_presence[ko]
            if ko in cluster_ko_presence.columns
            else pd.Series(0, index=cluster_ko_presence.index)
        )
        case_present = int(presence.loc[case_clusters].sum())
        control_present = int(presence.loc[control_clusters].sum())
        fisher = fisher_exact(
            [
                [case_present, len(case_clusters) - case_present],
                [control_present, len(control_clusters) - control_present],
            ],
            alternative="two-sided",
        )
        case_only = 0
        control_only = 0
        for _, pair in pair_table.iterrows():
            case_value = int(presence.get(pair["case_cluster_id"], 0))
            control_value = int(presence.get(pair["control_cluster_id"], 0))
            if case_value == 1 and control_value == 0:
                case_only += 1
            elif case_value == 0 and control_value == 1:
                control_only += 1
        discordant = case_only + control_only
        mcnemar_p = (
            binomtest(case_only, discordant, p=0.5, alternative="two-sided").pvalue
            if discordant
            else 1.0
        )
        odds_ratio = ((case_present + 0.5) * (len(control_clusters) - control_present + 0.5)) / (
            (len(case_clusters) - case_present + 0.5) * (control_present + 0.5)
        )
        module_rows.append(
            {
                "KO": ko,
                "categories": profile["categories"],
                "definition": profile["definition"],
                "case_clusters": len(case_clusters),
                "control_clusters": len(control_clusters),
                "case_present": case_present,
                "control_present": control_present,
                "case_prevalence": case_present / len(case_clusters),
                "control_prevalence": control_present / len(control_clusters),
                "prevalence_difference": case_present / len(case_clusters)
                - control_present / len(control_clusters),
                "haldane_odds_ratio": odds_ratio,
                "fisher_p": fisher.pvalue,
                "matched_case_only_pairs": case_only,
                "matched_control_only_pairs": control_only,
                "matched_McNemar_p": mcnemar_p,
            }
        )
    ko_association = pd.DataFrame(module_rows)
    ko_association["fisher_q_BH"] = bh_adjust(ko_association["fisher_p"])
    ko_association["matched_McNemar_q_BH"] = bh_adjust(
        ko_association["matched_McNemar_p"]
    )
    ko_association.to_csv(
        targeted_parsed / "targeted_KO_MCRII_vs_MCRI_associations_v01.tsv",
        sep="\t",
        index=False,
    )

    category_map: dict[str, list[str]] = defaultdict(list)
    for _, profile in profiles.iterrows():
        for category in str(profile["categories"]).split(";"):
            if category:
                category_map[category].append(profile["KO"])
    cluster_burden = pd.DataFrame(
        {
            "cluster_id": all_clusters,
            "MCR_state_v01": [states.get(cluster, "") for cluster in all_clusters],
        }
    ).set_index("cluster_id")
    for category, kos in category_map.items():
        available = [ko for ko in kos if ko in cluster_ko_presence.columns]
        cluster_burden[category] = (
            cluster_ko_presence[available].sum(axis=1) if available else 0
        )
    cluster_burden.reset_index().to_csv(
        targeted_parsed / "targeted_module_burden_by_cluster_v01.tsv",
        sep="\t",
        index=False,
    )

    burden_rows = []
    for category in sorted(category_map):
        case_values = cluster_burden.loc[case_clusters, category].to_numpy(dtype=float)
        control_values = cluster_burden.loc[control_clusters, category].to_numpy(dtype=float)
        mann = mannwhitneyu(case_values, control_values, alternative="two-sided")
        paired_case = []
        paired_control = []
        for _, pair in pair_table.iterrows():
            paired_case.append(cluster_burden.loc[pair["case_cluster_id"], category])
            paired_control.append(cluster_burden.loc[pair["control_cluster_id"], category])
        difference = np.asarray(paired_case, dtype=float) - np.asarray(
            paired_control, dtype=float
        )
        paired_p = (
            1.0
            if np.allclose(difference, 0)
            else wilcoxon(
                paired_case,
                paired_control,
                alternative="two-sided",
                zero_method="pratt",
            ).pvalue
        )
        burden_rows.append(
            {
                "module_category": category,
                "KO_profiles": len(set(category_map[category])),
                "case_clusters": len(case_values),
                "control_clusters": len(control_values),
                "case_median_KO_count": float(np.median(case_values)),
                "control_median_KO_count": float(np.median(control_values)),
                "Mann_Whitney_p": mann.pvalue,
                "matched_pairs": len(paired_case),
                "matched_median_difference": float(np.median(difference)),
                "matched_Wilcoxon_p": paired_p,
            }
        )
    burden = pd.DataFrame(burden_rows)
    burden["Mann_Whitney_q_BH"] = bh_adjust(burden["Mann_Whitney_p"])
    burden["matched_Wilcoxon_q_BH"] = bh_adjust(burden["matched_Wilcoxon_p"])
    burden.to_csv(
        targeted_parsed / "targeted_module_burden_associations_v01.tsv",
        sep="\t",
        index=False,
    )

    hypa_hits = threshold_hits[threshold_hits["KO"].eq("K04651")].copy()
    hypa_family = (
        hypa_hits.groupby("family_id", as_index=False)
        .agg(
            protein_hits=("protein_id", "nunique"),
            genomes=("analysis_id", "nunique"),
            ANI_clusters=("cluster_id", "nunique"),
            MCRII_positive_clusters=(
                "cluster_id",
                lambda values: len(
                    {
                        value
                        for value in values
                        if states.get(value, "")
                        in {"MCRI_AND_MCRII_DUAL", "MCRII_ONLY"}
                    }
                ),
            ),
            MCRI_only_clusters=(
                "cluster_id",
                lambda values: len(
                    {
                        value
                        for value in values
                        if states.get(value, "") == "MCRI_ONLY"
                    }
                ),
            ),
            maximum_score=("threshold_score", "max"),
        )
    )
    hypa_family["is_OG0002535"] = hypa_family["family_id"].eq("OG0002535")
    hypa_family.to_csv(
        targeted_parsed / "K04651_HypA_family_diversity_v01.tsv",
        sep="\t",
        index=False,
    )
    if not hypa_family["is_OG0002535"].any():
        raise SystemExit("Targeted KOfam scan did not recover OG0002535 as K04651")

    neighborhood_kofam = parse_kofam_detail(neighbor_kofam_path)
    neighborhood_kofam_best = best_hit(
        neighborhood_kofam,
        "protein_id",
        ["KO_threshold_pass", "KO_score", "KO_evalue"],
        [False, False, True],
    )
    neighborhood_pfam = parse_pfam(neighbor_pfam_path)
    neighborhood_pfam_best = best_hit(
        neighborhood_pfam,
        "protein_id",
        ["Pfam_i_evalue", "Pfam_score"],
        [True, False],
    )
    neighborhood_swiss = parse_swissprot(neighbor_swiss_path)
    neighborhood_swiss_best = best_hit(
        neighborhood_swiss,
        "protein_id",
        ["bitscore", "evalue"],
        [False, True],
    )
    annotated_neighborhood = (
        selected_neighborhoods.merge(
            neighborhood_kofam_best,
            on="protein_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            neighborhood_pfam_best,
            on="protein_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            neighborhood_swiss_best,
            on="protein_id",
            how="left",
            validate="one_to_one",
        )
    )
    annotated_neighborhood["KO_threshold_pass"] = annotated_neighborhood[
        "KO_threshold_pass"
    ].map(bool_value)
    annotated_neighborhood["functional_label_v01"] = np.where(
        annotated_neighborhood["is_MCR_gene"].map(bool_value),
        annotated_neighborhood["MCR_gene_name"],
        np.where(
            annotated_neighborhood["family_id"].eq("OG0002535"),
            "HypA-linked OG0002535",
            np.where(
                annotated_neighborhood["KO_threshold_pass"],
                annotated_neighborhood["KO_definition"],
                np.where(
                    annotated_neighborhood["Pfam_name"].fillna("").ne(""),
                    annotated_neighborhood["Pfam_name"],
                    np.where(
                        annotated_neighborhood["title"].fillna("").ne(""),
                        annotated_neighborhood["title"],
                        annotated_neighborhood["family_id"].replace(
                            "", "hypothetical protein"
                        ),
                    ),
                ),
            ),
        ),
    )

    synteny_rows = []
    for locus_id, group in annotated_neighborhood.groupby("MCR_locus_id", sort=True):
        mcrb = group[group["MCR_gene_name"].eq("mcrB")]
        if len(mcrb) != 1:
            raise SystemExit(
                f"Expected one mcrB in selected locus {locus_id}; observed={len(mcrb)}"
            )
        anchor = mcrb.iloc[0]
        orientation = 1 if anchor["gene_strand"] == "+" else -1
        anchor_mid = (float(anchor["gene_start"]) + float(anchor["gene_end"])) / 2.0
        for _, row in group.iterrows():
            midpoint = (float(row["gene_start"]) + float(row["gene_end"])) / 2.0
            raw_start = (float(row["gene_start"]) - anchor_mid) * orientation
            raw_end = (float(row["gene_end"]) - anchor_mid) * orientation
            synteny_rows.append(
                {
                    **row.to_dict(),
                    "mcrB_anchor_strand": anchor["gene_strand"],
                    "normalized_midpoint_from_mcrB_bp": (midpoint - anchor_mid)
                    * orientation,
                    "normalized_gene_start_bp": min(raw_start, raw_end),
                    "normalized_gene_end_bp": max(raw_start, raw_end),
                    "normalized_gene_strand": (
                        row["gene_strand"]
                        if orientation == 1
                        else ("+" if row["gene_strand"] == "-" else "-")
                    ),
                }
            )
    synteny = pd.DataFrame(synteny_rows).sort_values(
        ["ANI_cluster_id", "normalized_gene_start_bp"]
    )
    synteny.to_csv(
        neighbor_parsed / "MCRII_HypA_8_normalized_synteny_annotation_v01.tsv",
        sep="\t",
        index=False,
    )
    annotated_neighborhood.to_csv(
        neighbor_parsed / "MCRII_HypA_8_neighborhood_integrated_annotations_v01.tsv",
        sep="\t",
        index=False,
    )

    locus_summary_rows = []
    for locus_id, group in synteny.groupby("MCR_locus_id", sort=True):
        hypa = group[group["family_id"].eq("OG0002535")]
        mcrb = group[group["MCR_gene_name"].eq("mcrB")]
        first = group.iloc[0]
        locus_summary_rows.append(
            {
                "MCR_locus_id": locus_id,
                "analysis_id": first["analysis_id"],
                "ANI_cluster_id": first["ANI_cluster_id"],
                "assigned_species": first["assigned_species"],
                "MCR_locus_type": first["MCR_locus_type"],
                "neighborhood_gene_count": len(group),
                "HypA_gene_count": len(hypa),
                "HypA_normalized_midpoint_bp": (
                    float(hypa["normalized_midpoint_from_mcrB_bp"].iloc[0])
                    if len(hypa)
                    else np.nan
                ),
                "HypA_and_mcrB_same_strand": (
                    bool(hypa["gene_strand"].iloc[0] == mcrb["gene_strand"].iloc[0])
                    if len(hypa) and len(mcrb)
                    else False
                ),
                "HypA_is_transcriptional_upstream_of_mcrB": (
                    bool(hypa["normalized_midpoint_from_mcrB_bp"].iloc[0] < 0)
                    if len(hypa)
                    else False
                ),
                "ordered_core_signature": "|".join(
                    group.loc[
                        group["is_MCR_gene"].map(bool_value)
                        | group["family_id"].eq("OG0002535"),
                        "functional_label_v01",
                    ]
                ),
            }
        )
    locus_summary = pd.DataFrame(locus_summary_rows)
    locus_summary.to_csv(
        neighbor_parsed / "MCRII_HypA_8_locus_synteny_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    hypa_distance = alignment_p_distance(hypa_alignment_path)
    mcra_distance = alignment_p_distance(mcra_alignment_path)
    order = sorted(cluster_pairs["cluster_id"])
    if set(order) != set(hypa_distance.index) or set(order) != set(mcra_distance.index):
        raise SystemExit("Cluster alignments do not contain the same eight cluster IDs")
    tree = Phylo.read(resource["species_tree"], "newick")
    cluster_tip = cluster_covariates.set_index("cluster_id")["species_tree_tip"].to_dict()
    species_array = np.zeros((len(order), len(order)), dtype=float)
    for first in range(len(order)):
        for second in range(first + 1, len(order)):
            distance = tree.distance(cluster_tip[order[first]], cluster_tip[order[second]])
            species_array[first, second] = distance
            species_array[second, first] = distance
    species_distance = pd.DataFrame(species_array, index=order, columns=order)
    distance_long = long_distance_table(
        {
            "HypA_p_distance": hypa_distance,
            "McrA_p_distance": mcra_distance,
            "species_tree_patristic_distance": species_distance,
        },
        order,
    )
    distance_long.to_csv(
        phylo_dir / "HypA_McrA_species_pairwise_distances_v01.tsv",
        sep="\t",
        index=False,
    )
    hypa_distance.to_csv(
        phylo_dir / "OG0002535_cluster_p_distance_matrix_v01.tsv", sep="\t"
    )
    mcra_distance.to_csv(
        phylo_dir / "MCRII_McrA_cluster_p_distance_matrix_v01.tsv", sep="\t"
    )
    species_distance.to_csv(
        phylo_dir / "species_tree_8cluster_patristic_distance_matrix_v01.tsv",
        sep="\t",
    )

    comparison_rows = []
    for name, first, second, seed_offset in (
        ("HypA_vs_McrA", hypa_distance, mcra_distance, 1),
        ("HypA_vs_species_tree", hypa_distance, species_distance, 2),
        ("McrA_vs_species_tree", mcra_distance, species_distance, 3),
    ):
        result = permutation_correlation(
            first, second, order, args.permutations, args.seed + seed_offset
        )
        comparison_rows.append({"comparison": name, **result})
    partial = partial_permutation_correlation(
        hypa_distance,
        mcra_distance,
        species_distance,
        order,
        args.permutations,
        args.seed + 4,
    )
    comparison_rows.append(
        {
            "comparison": "HypA_vs_McrA_controlling_species_distance",
            "Spearman_rho": partial[
                "partial_Spearman_rho_controlling_species_distance"
            ],
            "permutation_p_two_sided": partial["permutation_p_two_sided"],
            "pairwise_distances": partial["pairwise_distances"],
        }
    )
    distance_correlations = pd.DataFrame(comparison_rows)
    distance_correlations.to_csv(
        phylo_dir / "HypA_McrA_species_distance_correlations_v01.tsv",
        sep="\t",
        index=False,
    )

    hypa_og = hypa_family[hypa_family["family_id"].eq("OG0002535")].iloc[0]
    k04651_assoc = ko_association[ko_association["KO"].eq("K04651")].iloc[0]
    key_rows = [
        ("K04651_HypA_families_detected", len(hypa_family)),
        ("K04651_HypA_total_ANI_clusters", hypa_hits["cluster_id"].nunique()),
        ("OG0002535_K04651_protein_hits", int(hypa_og["protein_hits"])),
        ("OG0002535_K04651_ANI_clusters", int(hypa_og["ANI_clusters"])),
        ("OG0002535_MCRII_positive_clusters", int(hypa_og["MCRII_positive_clusters"])),
        ("OG0002535_MCRI_only_clusters", int(hypa_og["MCRI_only_clusters"])),
        ("K04651_total_MCRII_prevalence", float(k04651_assoc["case_prevalence"])),
        ("K04651_total_MCRI_only_prevalence", float(k04651_assoc["control_prevalence"])),
        ("K04651_total_Fisher_q", float(k04651_assoc["fisher_q_BH"])),
        ("K04651_total_matched_McNemar_p", float(k04651_assoc["matched_McNemar_p"])),
        (
            "HypA_exact_haplotypes",
            read_tsv(input_dir / "OG0002535_haplotype_registry_v01.tsv").shape[0],
        ),
        (
            "MCRII_McrA_exact_haplotypes_in_8_clusters",
            read_tsv(input_dir / "MCRII_McrA_exact_haplotype_registry_v01.tsv").shape[0],
        ),
        (
            "eight_loci_HypA_same_strand_with_mcrB",
            int(locus_summary["HypA_and_mcrB_same_strand"].map(bool_value).sum()),
        ),
        (
            "eight_loci_HypA_upstream_of_mcrB",
            int(
                locus_summary["HypA_is_transcriptional_upstream_of_mcrB"]
                .map(bool_value)
                .sum()
            ),
        ),
        (
            "HypA_McrA_distance_Spearman_rho",
            float(
                distance_correlations.loc[
                    distance_correlations["comparison"].eq("HypA_vs_McrA"),
                    "Spearman_rho",
                ].iloc[0]
            ),
        ),
        (
            "HypA_McrA_distance_permutation_p",
            float(
                distance_correlations.loc[
                    distance_correlations["comparison"].eq("HypA_vs_McrA"),
                    "permutation_p_two_sided",
                ].iloc[0]
            ),
        ),
        (
            "HypA_McrA_partial_rho_controlling_species",
            float(
                distance_correlations.loc[
                    distance_correlations["comparison"].eq(
                        "HypA_vs_McrA_controlling_species_distance"
                    ),
                    "Spearman_rho",
                ].iloc[0]
            ),
        ),
        (
            "HypA_McrA_partial_permutation_p",
            float(
                distance_correlations.loc[
                    distance_correlations["comparison"].eq(
                        "HypA_vs_McrA_controlling_species_distance"
                    ),
                    "permutation_p_two_sided",
                ].iloc[0]
            ),
        ),
    ]
    write_metrics(summary_dir / "phase10g_key_findings_v01.tsv", key_rows)

    interpretation = """# Phase 10G interpretation framework v01

## Full K04651 interpretation

The targeted scan separates the specific OG0002535 family from all other
K04651/HypA-like families. `OG0002535 absent from MCRI-only clusters` must
not be rewritten as `HypA absent from MCRI-only genomes` unless the complete
K04651 scan supports that stronger statement.

## Physical linkage

Repeated placement immediately upstream of mcrB, on the same transcriptional
strand and across eight ANI clusters supports conserved genomic linkage. It
does not prove direct transcriptional coregulation, HypA-MCR interaction,
nickel delivery to MCR, or a causal effect on methane production.

## Evolutionary concordance

HypA-McrA distance concordance may reflect shared vertical inheritance,
cotransfer of the whole MCRII locus, or functional coadaptation. The
species-distance-controlled result is the relevant sensitivity analysis, but
only eight ANI clusters are available. Use `evolutionary concordance`, not
proof of coevolution or horizontal transfer.

## Recommended next phase

Proceed to structural prediction and promoter/operon analysis only for the
seven HypA haplotypes and evidence-supported neighboring genes. Experimental
priorities should compare HypA-linked and HypA-unlinked MCRII backgrounds.
"""
    (summary_dir / "phase10g_interpretation_framework_v01.md").write_text(
        interpretation, encoding="utf-8"
    )

    qa_rows = [
        ("targeted_profiles", len(profiles)),
        ("targeted_profiles_with_threshold_hits", threshold_hits["KO"].nunique()),
        ("targeted_threshold_protein_hits", len(threshold_hits)),
        ("targeted_K04651_protein_hits", len(hypa_hits)),
        ("targeted_K04651_families", len(hypa_family)),
        ("OG0002535_recovered_as_K04651", True),
        ("selected_neighborhood_loci", selected_neighborhoods["MCR_locus_id"].nunique()),
        ("selected_neighborhood_proteins", selected_neighborhoods["protein_id"].nunique()),
        ("normalized_synteny_loci", synteny["MCR_locus_id"].nunique()),
        ("distance_matrix_clusters", len(order)),
        ("distance_permutations", args.permutations),
    ]
    write_metrics(qa_dir / "phase10g_HypA_MCRII_module_QA_v01.tsv", qa_rows)
    checks = {
        "OG0002535_is_K04651": hypa_family["family_id"].eq("OG0002535").any(),
        "all_eight_loci_annotated": synteny["MCR_locus_id"].nunique() == 8,
        "all_eight_loci_contain_HypA": locus_summary["HypA_gene_count"].eq(1).all(),
        "all_eight_loci_contain_mcrB_anchor": len(locus_summary) == 8,
        "matched_cluster_distance_matrices_complete": len(order) == 8
        and len(distance_long) == 28,
        "targeted_module_associations_nonempty": not ko_association.empty
        and not burden.empty,
    }
    check_table = pd.DataFrame(
        [{"check": key, "passed": bool(value)} for key, value in checks.items()]
    )
    check_table.to_csv(
        qa_dir / "phase10g_expected_checks_v01.tsv", sep="\t", index=False
    )
    if not check_table["passed"].all():
        failed = check_table.loc[~check_table["passed"], "check"].tolist()
        raise SystemExit("Phase 10G checks failed: " + ", ".join(failed))

    print("Phase 10G key findings:")
    for metric, value in key_rows:
        print(f"{metric}: {value}")
    print(
        "\n[DONE] HypA-MCRII module enrichment, synteny and evolutionary-concordance analysis completed."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
