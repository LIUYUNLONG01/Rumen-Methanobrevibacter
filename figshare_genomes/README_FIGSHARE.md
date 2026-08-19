# Figshare genome release

## Intended item contents

1. `Methanobrevibacter_all447_v01.tar.gz`: dereferenced FASTA files for the
   complete GTDB-confirmed target cohort.
2. `Methanobrevibacter_ANI99_reps146_v01.tar.gz`: the nested ANI99/AF50
   representative set used for cluster-level analyses.
3. `metadata/`: path-sanitized genome metadata, representative flags, curated
   analysis tables and per-genome SHA256 values.
4. `MANIFEST_v01.tsv`: SHA256 and MD5 values for every deposited artifact.
5. `RELEASE_AUDIT_v01.json`, this README and the completed source-rights table.

## Build on the analysis server

Metadata-only validation:

```bash
python build_figshare_genome_release.py \
  --project-root /path/to/Mb_MCR_smallpaper_v01 \
  --output-dir /path/to/figshare_genomes_v01
```

After the rights review passes, create deterministic dereferenced archives:

```bash
python build_figshare_genome_release.py \
  --project-root /path/to/Mb_MCR_smallpaper_v01 \
  --output-dir /path/to/figshare_genomes_v01 \
  --build-sequence-archives
```

The builder requires exactly 447 unique target genomes and 146 unique
representatives, confirms the representative set is nested, checks every
sequence link, hashes every FASTA, removes host-specific paths from public
tables and records all release artifacts.

## Publication hold

The archive directory is deliberately named
`archives_REVIEW_RIGHTS_BEFORE_PUBLICATION`. Do not upload sequence archives
until every source resource has confirmed redistribution and attribution terms.
For any source that cannot be redistributed, omit its FASTA and publish an
accession/checksum retrieval manifest instead.

Reserve the Figshare DOI before manuscript submission, insert it into the
GitHub metadata files, upload the artifacts, verify checksums after upload and
only then publish the Figshare item.
