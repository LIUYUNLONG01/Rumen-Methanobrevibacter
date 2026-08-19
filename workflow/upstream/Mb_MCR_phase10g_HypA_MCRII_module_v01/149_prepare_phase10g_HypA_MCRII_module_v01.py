#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

EXPECTED = {
    "OG0002535_proteins": 16,
    "OG0002535_clusters": 8,
    "OG0002535_MCRII_within5kb": 16,
    "R447_proteomes": 447,
    "R447_proteins": 701799,
}

QUALITY_SCORE = {
    "HQ_ANALYSIS_90_5": 3,
    "MQ_ANALYSIS_70_10": 2,
    "BELOW_MQ": 1,
}

MCR_CONTROL_KOS = {
    "K00399": "MCR_CONTROL",
    "K00401": "MCR_CONTROL",
    "K00402": "MCR_CONTROL",
    "K03421": "MCR_CONTROL",
    "K03422": "MCR_CONTROL",
}

EXPLICIT_MODULE_KOS = {
    "K04651": "HYDROGENASE_MATURATION",
    "K13942": "FEGP_HMD",
    "K00578": "METHANOGENESIS_MTR",
    "K00579": "METHANOGENESIS_MTR",
    "K00580": "METHANOGENESIS_MTR",
    "K00581": "METHANOGENESIS_MTR",
    "K28006": "FEGP_HMD",
    "K28008": "FEGP_HMD",
    "K28010": "FEGP_HMD",
    "K28012": "FEGP_HMD",
}


def read_tsv(path: Path, dtype: object | None = None) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(f"Required input missing: {path}")
    return pd.read_csv(path, sep="\t", dtype=dtype, keep_default_na=False)


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_metrics(path: Path, rows: list[tuple[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(rows)


def extract_sequences(fasta: Path, wanted: set[str]) -> dict[str, str]:
    output: dict[str, str] = {}
    opener = gzip.open if fasta.suffix == ".gz" else open
    with opener(fasta, "rt", encoding="utf-8", errors="replace") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in wanted:
                output[record.id] = str(record.seq).upper().rstrip("*")
    return output


def assign_haplotypes(
    sequence_table: pd.DataFrame,
    sequence_column: str,
    prefix: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    unique_sequences = sorted(set(sequence_table[sequence_column]))
    sequence_to_hap = {
        sequence: f"{prefix}_HAP{index:04d}"
        for index, sequence in enumerate(unique_sequences, start=1)
    }
    sequence_table = sequence_table.copy()
    sequence_table["haplotype_id"] = sequence_table[sequence_column].map(sequence_to_hap)
    rows = []
    for haplotype_id, group in sequence_table.groupby("haplotype_id", sort=True):
        sequence = group[sequence_column].iloc[0]
        rows.append(
            {
                "haplotype_id": haplotype_id,
                "sequence_sha256": sha256_text(sequence),
                "sequence_length_aa": len(sequence),
                "protein_instances": len(group),
                "ANI_clusters": group["cluster_id"].nunique(),
                "species": group["assigned_species"].replace("", "Unclassified").nunique(),
                "cluster_ids": ";".join(sorted(set(group["cluster_id"]))),
                "protein_ids": ";".join(sorted(set(group["protein_id"]))),
                "sequence": sequence,
            }
        )
    return sequence_table, pd.DataFrame(rows)


def parse_kofam_ko_list(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if table.empty:
        raise RuntimeError(f"Empty KOfam ko_list: {path}")
    columns = list(table.columns)
    first = columns[0]
    second = columns[1]
    third = columns[2]
    definition_column = "definition" if "definition" in columns else columns[-1]
    output = pd.DataFrame(
        {
            "KO": table[first].str.strip(),
            "threshold": pd.to_numeric(table[second], errors="coerce"),
            "score_type": table[third].str.strip().str.lower(),
            "definition": table[definition_column].astype(str).str.strip(),
        }
    )
    return output[output["KO"].str.match(r"^K\d{5}$")].copy()


def module_categories(ko: str, definition: str) -> list[str]:
    categories: list[str] = []
    lower = definition.lower()
    if ko in MCR_CONTROL_KOS:
        categories.append(MCR_CONTROL_KOS[ko])
    if ko in EXPLICIT_MODULE_KOS:
        categories.append(EXPLICIT_MODULE_KOS[ko])
    if "hydrogenase" in lower and any(
        term in lower
        for term in (
            "maturation",
            "nickel incorporation",
            "nickel-incorporation",
            "formation protein",
            "expression protein",
            "assembly protein",
            "hypa",
            "hypb",
            "hypc",
            "hypd",
            "hype",
            "hypf",
            "hybf",
        )
    ):
        categories.append("HYDROGENASE_MATURATION")
    if "hydrogenase" in lower and any(
        term in lower
        for term in (
            "large subunit",
            "small subunit",
            "subunit alpha",
            "subunit beta",
            "subunit gamma",
            "subunit delta",
            "energy-converting",
            "f420-reducing",
            "methyl-viologen-reducing",
            "coenzyme f420",
        )
    ):
        categories.append("HYDROGENASE_CATALYTIC")
    if any(
        term in lower
        for term in (
            "5,10-methenyltetrahydromethanopterin hydrogenase",
            "fegp",
            "iron-guanylylpyridinol",
            "guanylylpyridinol",
            "hydroxypyridin",
            "hcg",
        )
    ):
        categories.append("FEGP_HMD")
    if any(
        term in lower
        for term in (
            "heterodisulfide reductase",
            "methyl-viologen-reducing hydrogenase",
        )
    ):
        categories.append("HDR_MVH_ELECTRON_TRANSFER")
    return sorted(set(categories))


def locate_profile(profiles_root: Path, ko: str) -> Path | None:
    candidates = sorted(profiles_root.rglob(f"{ko}.hmm"))
    if not candidates:
        return None
    candidates.sort(key=lambda path: (len(path.parts), str(path)))
    return candidates[0]


def concatenate_fastas(paths: list[Path], output: Path) -> tuple[int, int]:
    file_count = 0
    protein_count = 0
    with output.open("wb") as destination:
        for path in paths:
            if not path.is_file():
                raise RuntimeError(f"Proteome missing: {path}")
            file_count += 1
            first_record = True
            with path.open("rb") as source:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    protein_count += block.count(b"\n>")
                    if first_record and block.startswith(b">"):
                        protein_count += 1
                        first_record = False
                    destination.write(block)
    return file_count, protein_count


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--db-root", required=True)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    db_root = Path(args.db_root).expanduser().resolve()
    base = analysis / "20_rumen_pangenome"
    phase10e = base / "07_MCR_candidate_neighborhoods"
    phase10f = base / "08_candidate_functional_annotation"
    output_root = base / "09_HypA_MCRII_module"
    qa_dir = output_root / "00_QA"
    input_dir = output_root / "01_inputs"
    tmp_dir = output_root / "00_tmp"
    for directory in (qa_dir, input_dir, tmp_dir):
        directory.mkdir(parents=True, exist_ok=True)

    instances_path = phase10e / "01_family_instances" / "candidate_protein_MCR_linkage_instances_v01.tsv.gz"
    neighborhoods_path = phase10e / "02_MCR_neighborhoods" / "MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz"
    loci_path = phase10e / "02_MCR_neighborhoods" / "target_MCR_locus_registry_v01.tsv"
    all_candidate_faa = phase10e / "04_sequences" / "candidate_family_all_proteins_v01.faa.gz"
    og_annotation_path = phase10f / "02_parsed" / "OG0002535_integrated_annotation_v01.tsv"
    manifest_path = base / "00_manifest" / "rumen447_master_manifest_v01.tsv"
    protein_map_path = base / "04_orthogroups" / "02_family_matrices" / "protein_to_family_map_v01.tsv.gz"
    cluster_covariates_path = base / "06_MCR_state_family_association" / "01_design" / "cluster_trait_phylogenetic_covariates_v01.tsv"
    matched_pairs_path = base / "06_MCR_state_family_association" / "01_design" / "phylogenetic_matched_pairs_all_contrasts_v01.tsv"
    tree_path = analysis / "10_target_mcr_evolution" / "01_inputs" / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    r447_proteome_dir = base / "04_orthogroups" / "00_inputs" / "R447_ALL_TARGET_proteomes_v01"
    kofam_root = db_root / "01_kofam_2026-05-01"
    ko_list_path = kofam_root / "ko_list"
    profiles_root = kofam_root / "profiles"

    required = [
        instances_path,
        neighborhoods_path,
        loci_path,
        all_candidate_faa,
        og_annotation_path,
        manifest_path,
        protein_map_path,
        cluster_covariates_path,
        matched_pairs_path,
        tree_path,
        ko_list_path,
    ]
    for path in required:
        if not path.is_file():
            raise SystemExit(f"Required Phase 10E/10F input missing: {path}")
    if not profiles_root.is_dir():
        raise SystemExit(f"KOfam profiles directory missing: {profiles_root}")

    instances = read_tsv(instances_path)
    neighborhoods = read_tsv(neighborhoods_path)
    loci = read_tsv(loci_path, dtype=str)
    _ = read_tsv(og_annotation_path)
    manifest = read_tsv(manifest_path, dtype=str)
    _ = read_tsv(protein_map_path, dtype=str)
    _ = read_tsv(cluster_covariates_path, dtype=str)
    _ = read_tsv(matched_pairs_path, dtype=str)

    og = instances[instances["family_id"].eq("OG0002535")].copy()
    frozen = {
        "OG0002535_proteins": len(og),
        "OG0002535_clusters": og["cluster_id"].nunique(),
        "OG0002535_MCRII_within5kb": int(
            (
                og["MCR_lineage"].eq("MCRII")
                & og["within_5kb_MCR_locus"].map(bool_value)
            ).sum()
        ),
    }
    for metric, expected in EXPECTED.items():
        if metric in frozen and frozen[metric] != expected:
            raise SystemExit(
                f"Frozen OG0002535 count changed for {metric}: "
                f"expected={expected}; observed={frozen[metric]}"
            )
    if og["MCR_lineage"].ne("MCRII").any():
        raise SystemExit("OG0002535 has a non-MCRII locus instance")

    neighborhood_counts = neighborhoods.groupby("MCR_locus_id").size().to_dict()
    og["quality_score"] = og["checkm2_quality_tier"].map(QUALITY_SCORE).fillna(0)
    og["context_rep_score"] = og["is_MCR_context_representative"].map(bool_value).astype(int)
    og["genome_rep_score"] = og["is_genome_representative"].map(bool_value).astype(int)
    og["strict_locus_score"] = og["strict_McrABG_locus"].map(bool_value).astype(int)
    og["completeness_numeric"] = pd.to_numeric(og["checkm2_completeness"], errors="coerce")
    og["neighborhood_gene_count"] = og["MCR_locus_id"].map(neighborhood_counts).fillna(0)

    representatives = (
        og.sort_values(
            [
                "cluster_id",
                "context_rep_score",
                "quality_score",
                "strict_locus_score",
                "genome_rep_score",
                "completeness_numeric",
                "neighborhood_gene_count",
                "analysis_id",
            ],
            ascending=[True, False, False, False, False, False, False, True],
        )
        .groupby("cluster_id", as_index=False, sort=True)
        .head(1)
        .sort_values("cluster_id")
        .reset_index(drop=True)
    )
    if len(representatives) != EXPECTED["OG0002535_clusters"]:
        raise SystemExit("Failed to choose one OG0002535 locus per ANI cluster")

    representatives = representatives.merge(
        loci[["MCR_locus_id", "mcrA_protein_id", "mcrA_start", "mcrA_end"]],
        on="MCR_locus_id",
        how="left",
        validate="one_to_one",
    )
    if representatives["mcrA_protein_id"].eq("").any():
        raise SystemExit("A selected MCRII-HypA locus lacks mcrA")

    og_sequences = extract_sequences(all_candidate_faa, set(og["protein_id"]))
    if len(og_sequences) != EXPECTED["OG0002535_proteins"]:
        raise SystemExit("Not all OG0002535 protein sequences were recovered")

    og_sequence_table = pd.DataFrame(
        [
            {
                "protein_id": row["protein_id"],
                "analysis_id": row["analysis_id"],
                "cluster_id": row["cluster_id"],
                "assigned_species": row["assigned_species"],
                "MCR_state_v01": row["MCR_state_v01"],
                "MCR_locus_id": row["MCR_locus_id"],
                "has_mcrDG_fusion": row["has_mcrDG_fusion"],
                "primary_MCRII_McrA_haplotype": row["primary_MCRII_McrA_haplotype"],
                "sequence": og_sequences[row["protein_id"]],
            }
            for _, row in og.iterrows()
        ]
    )
    og_sequence_table, og_haplotypes = assign_haplotypes(
        og_sequence_table, "sequence", "HYPA"
    )

    manifest_index = manifest.set_index("analysis_id")
    mcra_sequences: dict[str, str] = {}
    for analysis_id, group in representatives.groupby("analysis_id"):
        faa = Path(manifest_index.loc[analysis_id, "prodigal_faa"])
        mcra_sequences.update(extract_sequences(faa, set(group["mcrA_protein_id"])))
    if len(mcra_sequences) != len(representatives):
        missing = sorted(set(representatives["mcrA_protein_id"]) - set(mcra_sequences))
        raise SystemExit("Selected MCRII McrA sequences missing: " + ", ".join(missing))

    representative_hypa_map = og_sequence_table.set_index("protein_id")[["haplotype_id", "sequence"]].to_dict(orient="index")
    cluster_pair_rows = []
    for _, row in representatives.iterrows():
        hypa = representative_hypa_map[row["protein_id"]]
        cluster_pair_rows.append(
            {
                "cluster_id": row["cluster_id"],
                "assigned_species": row["assigned_species"],
                "analysis_id": row["analysis_id"],
                "MCR_state_v01": row["MCR_state_v01"],
                "MCR_locus_id": row["MCR_locus_id"],
                "MCR_locus_type": row["MCR_locus_type"],
                "HypA_protein_id": row["protein_id"],
                "HypA_haplotype_id": hypa["haplotype_id"],
                "HypA_sequence": hypa["sequence"],
                "McrA_protein_id": row["mcrA_protein_id"],
                "McrA_sequence": mcra_sequences[row["mcrA_protein_id"]],
                "primary_MCRII_McrA_haplotype": row["primary_MCRII_McrA_haplotype"],
                "has_mcrDG_fusion": row["has_mcrDG_fusion"],
                "checkm2_quality_tier": row["checkm2_quality_tier"],
                "checkm2_completeness": row["checkm2_completeness"],
                "distance_to_MCR_locus_bp": row["distance_to_MCR_locus_bp"],
            }
        )
    cluster_pairs = pd.DataFrame(cluster_pair_rows)

    mcra_input = cluster_pairs.rename(
        columns={"McrA_protein_id": "protein_id", "McrA_sequence": "sequence"}
    )[
        [
            "protein_id",
            "analysis_id",
            "cluster_id",
            "assigned_species",
            "MCR_state_v01",
            "MCR_locus_id",
            "sequence",
        ]
    ]
    mcra_sequence_table, mcra_haplotypes = assign_haplotypes(
        mcra_input, "sequence", "MCRAII"
    )
    cluster_pairs = cluster_pairs.merge(
        mcra_sequence_table[["cluster_id", "haplotype_id"]].rename(
            columns={"haplotype_id": "McrA_exact_haplotype_id"}
        ),
        on="cluster_id",
        how="left",
        validate="one_to_one",
    )

    representatives.to_csv(
        input_dir / "MCRII_HypA_8_locus_representatives_v01.tsv",
        sep="\t",
        index=False,
    )
    cluster_pairs.drop(columns=["HypA_sequence", "McrA_sequence"]).to_csv(
        input_dir / "HypA_McrA_cluster_pair_registry_v01.tsv",
        sep="\t",
        index=False,
    )
    og_sequence_table.drop(columns=["sequence"]).to_csv(
        input_dir / "OG0002535_16_protein_haplotype_assignments_v01.tsv",
        sep="\t",
        index=False,
    )
    og_haplotypes.drop(columns=["sequence"]).to_csv(
        input_dir / "OG0002535_haplotype_registry_v01.tsv",
        sep="\t",
        index=False,
    )
    mcra_haplotypes.drop(columns=["sequence"]).to_csv(
        input_dir / "MCRII_McrA_exact_haplotype_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    with (input_dir / "OG0002535_16_all_sequences_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(row["sequence"]),
                    id=row["protein_id"],
                    description=(
                        f"cluster={row['cluster_id']} hap={row['haplotype_id']} "
                        f"species={row['assigned_species'] or 'Unclassified'}"
                    ),
                )
                for _, row in og_sequence_table.iterrows()
            ],
            handle,
            "fasta",
        )
    with (input_dir / "OG0002535_haplotype_sequences_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(row["sequence"]),
                    id=row["haplotype_id"],
                    description=(
                        f"instances={row['protein_instances']} clusters={row['ANI_clusters']} "
                        f"species={row['species']}"
                    ),
                )
                for _, row in og_haplotypes.iterrows()
            ],
            handle,
            "fasta",
        )
    with (input_dir / "OG0002535_cluster_representatives_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(row["HypA_sequence"]),
                    id=row["cluster_id"],
                    description=(
                        f"protein={row['HypA_protein_id']} "
                        f"species={row['assigned_species'] or 'Unclassified'}"
                    ),
                )
                for _, row in cluster_pairs.iterrows()
            ],
            handle,
            "fasta",
        )
    with (input_dir / "MCRII_McrA_cluster_representatives_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(row["McrA_sequence"]),
                    id=row["cluster_id"],
                    description=(
                        f"protein={row['McrA_protein_id']} "
                        f"species={row['assigned_species'] or 'Unclassified'}"
                    ),
                )
                for _, row in cluster_pairs.iterrows()
            ],
            handle,
            "fasta",
        )
    with (input_dir / "MCRII_McrA_exact_haplotype_sequences_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(row["sequence"]),
                    id=row["haplotype_id"],
                    description=(
                        f"instances={row['protein_instances']} clusters={row['ANI_clusters']} "
                        f"species={row['species']}"
                    ),
                )
                for _, row in mcra_haplotypes.iterrows()
            ],
            handle,
            "fasta",
        )

    selected_loci = set(representatives["MCR_locus_id"])
    selected_neighborhoods = neighborhoods[
        neighborhoods["MCR_locus_id"].isin(selected_loci)
    ].copy()
    if selected_neighborhoods["MCR_locus_id"].nunique() != 8:
        raise SystemExit("Selected neighborhood table does not contain eight loci")
    selected_neighborhoods.to_csv(
        input_dir / "MCRII_HypA_8_selected_neighborhood_genes_v01.tsv",
        sep="\t",
        index=False,
    )

    neighborhood_by_genome = (
        selected_neighborhoods.groupby("analysis_id")["protein_id"]
        .apply(lambda values: sorted(set(value for value in values if str(value).strip())))
        .to_dict()
    )
    neighborhood_sequences: dict[str, str] = {}
    for analysis_id, wanted_ids in neighborhood_by_genome.items():
        faa = Path(manifest_index.loc[analysis_id, "prodigal_faa"])
        neighborhood_sequences.update(extract_sequences(faa, set(wanted_ids)))
    expected_neighborhood_proteins = set(selected_neighborhoods["protein_id"])
    missing_neighborhood = sorted(expected_neighborhood_proteins - set(neighborhood_sequences))
    if missing_neighborhood:
        raise SystemExit(
            "Selected neighborhood sequences missing: "
            + ", ".join(missing_neighborhood[:10])
        )
    with (input_dir / "MCRII_HypA_8_neighborhood_proteins_v01.faa").open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(neighborhood_sequences[row["protein_id"]]),
                    id=row["protein_id"],
                    description=(
                        f"family={row['family_id'] or 'NO_FAMILY'} "
                        f"locus={row['MCR_locus_id']} cluster={row['ANI_cluster_id']}"
                    ),
                )
                for _, row in selected_neighborhoods.drop_duplicates(subset=["protein_id"]).iterrows()
            ],
            handle,
            "fasta",
        )

    r447_files = sorted(r447_proteome_dir.glob("*.faa"))
    combined_faa = tmp_dir / "R447_ALL_TARGET_all_proteins_v01.faa"
    if combined_faa.is_file():
        observed_files = len(r447_files)
        observed_proteins = sum(1 for _ in SeqIO.parse(str(combined_faa), "fasta"))
    else:
        observed_files, observed_proteins = concatenate_fastas(r447_files, combined_faa)
    if observed_files != EXPECTED["R447_proteomes"]:
        raise SystemExit(f"Expected 447 R447 proteomes; observed={observed_files}")
    if observed_proteins != EXPECTED["R447_proteins"]:
        raise SystemExit(f"Expected 701799 combined proteins; observed={observed_proteins}")

    ko_list = parse_kofam_ko_list(ko_list_path)
    selected_rows = []
    for _, row in ko_list.iterrows():
        categories = module_categories(row["KO"], row["definition"])
        if not categories:
            continue
        profile = locate_profile(profiles_root, row["KO"])
        selected_rows.append(
            {
                "KO": row["KO"],
                "categories": ";".join(categories),
                "threshold": row["threshold"],
                "score_type": row["score_type"],
                "definition": row["definition"],
                "profile_available": profile is not None,
                "profile_path": str(profile) if profile else "",
            }
        )
    selected_profiles = pd.DataFrame(selected_rows).sort_values("KO").reset_index(drop=True)
    if not selected_profiles["KO"].eq("K04651").any():
        raise SystemExit("K04651 was not selected from KOfam")
    if not selected_profiles.loc[
        selected_profiles["KO"].eq("K04651"), "profile_available"
    ].all():
        raise SystemExit("K04651 profile is unavailable")
    selected_profiles.to_csv(
        input_dir / "selected_hydrogenase_methanogenesis_KOfam_profiles_v01.tsv",
        sep="\t",
        index=False,
    )

    selected_hmm = tmp_dir / "selected_hydrogenase_methanogenesis_KOfam_v01.hmm"
    with selected_hmm.open("wb") as destination:
        for profile in selected_profiles.loc[selected_profiles["profile_available"], "profile_path"]:
            with Path(profile).open("rb") as source:
                shutil.copyfileobj(source, destination)
    if selected_hmm.stat().st_size == 0:
        raise SystemExit("Selected KOfam HMM database is empty")

    auxiliary = pd.DataFrame(
        [
            {"resource": "protein_to_family_map", "path": str(protein_map_path)},
            {"resource": "master_manifest", "path": str(manifest_path)},
            {"resource": "cluster_covariates", "path": str(cluster_covariates_path)},
            {"resource": "matched_pairs", "path": str(matched_pairs_path)},
            {"resource": "species_tree", "path": str(tree_path)},
            {"resource": "combined_R447_fasta", "path": str(combined_faa)},
            {"resource": "selected_KOfam_HMM", "path": str(selected_hmm)},
        ]
    )
    auxiliary.to_csv(
        input_dir / "phase10g_auxiliary_resource_paths_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        *list(frozen.items()),
        ("OG0002535_exact_haplotypes", len(og_haplotypes)),
        ("MCRII_McrA_exact_haplotypes_in_8_clusters", len(mcra_haplotypes)),
        ("selected_locus_representatives", len(representatives)),
        ("selected_neighborhood_gene_rows", len(selected_neighborhoods)),
        ("selected_neighborhood_unique_proteins", len(expected_neighborhood_proteins)),
        ("recovered_neighborhood_sequences", len(neighborhood_sequences)),
        ("R447_proteomes", observed_files),
        ("R447_combined_proteins", observed_proteins),
        ("selected_KOfam_profiles", len(selected_profiles)),
        ("selected_KOfam_profiles_available", int(selected_profiles["profile_available"].sum())),
        ("K04651_profile_available", True),
    ]
    write_metrics(qa_dir / "phase10g_input_QA_v01.tsv", qa_rows)
    checks = {
        "OG0002535_16_sequences": len(og_sequences) == 16,
        "one_locus_per_8_clusters": len(representatives) == 8,
        "eight_matched_McrA_sequences": len(mcra_sequences) == 8,
        "all_neighborhood_sequences_recovered": len(neighborhood_sequences)
        == len(expected_neighborhood_proteins),
        "R447_input_complete": observed_files == 447 and observed_proteins == 701799,
        "K04651_profile_selected": selected_profiles["KO"].eq("K04651").any(),
    }
    check_table = pd.DataFrame(
        [{"check": key, "passed": bool(value)} for key, value in checks.items()]
    )
    check_table.to_csv(
        qa_dir / "phase10g_input_expected_checks_v01.tsv",
        sep="\t",
        index=False,
    )
    if not check_table["passed"].all():
        failed = check_table.loc[~check_table["passed"], "check"].tolist()
        raise SystemExit("Phase 10G input checks failed: " + ", ".join(failed))

    print("Phase 10G input QA:")
    for metric, value in qa_rows:
        print(f"{metric}: {value}")
    print("\n[DONE] HypA-MCRII inputs and targeted KOfam HMM database were prepared.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
