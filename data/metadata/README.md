# Public genome metadata subset

This directory provides the compact tables most likely to be used with the
GitHub code. The complete sanitized table set is under
`figshare_genomes/server_release_v01/metadata/`.

## Cohort locks

- GTDB-confirmed target genomes: 447
- ANI99/AF50 representatives: 146
- Representative membership: encoded by `is_ANI99_AF50_representative`
- Missing sequence files in the server build: 0
- Broken source links in the server build: 0

The 447 genomes comprise 155 `ruminant_gut_archaeome`, 126 `CRMC_host_rename`,
126 `RGMC_40812`, 29 `RUG2_PRJEB31266` and 11 genomes from five smaller public
sources. More granular source-group counts and publication-rights review rows
are recorded in `figshare_genomes/SOURCE_RIGHTS_AUDIT_TEMPLATE.tsv`.

`sequence_sha256` is the digest of the dereferenced FASTA content. Archive
member names are relative and can be used to verify an extracted Figshare
bundle. Host filesystem paths have been removed.

These metadata can be published independently of sequence redistribution.
Presence of a row does not by itself grant permission to redistribute the
corresponding third-party assembly.
