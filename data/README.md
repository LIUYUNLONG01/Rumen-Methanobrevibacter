# Data organization

Compact figure-specific source tables live beside their rendering code under
`analysis/figures/FigureXX/source_data/`. This keeps each numerical claim next
to its figure-level QA and avoids a second, divergent copy.

`external/EXTERNAL_DATASETS.tsv` registers public reads, reference databases
and deposits that are intentionally not redistributed. `metadata/` receives
the path-sanitized genome metadata generated on the analysis server by
`figshare_genomes/build_figshare_genome_release.py`.

Raw reads, full genome FASTA archives and MD trajectories are excluded from the
GitHub repository. Their accessions or repository locations are recorded in the
external registry and the Data Availability template.
