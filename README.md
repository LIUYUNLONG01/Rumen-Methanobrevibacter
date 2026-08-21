# Methanobrevibacter MCR reproducibility release

Repository: <https://github.com/LIUYUNLONG01/Rumen-Methanobrevibacter>

Code, figure source data, quality-control records and release metadata for the
population-genomic, structural and in vivo validation analyses of
*Methanobrevibacter* methyl-coenzyme M reductase (MCR) states.

## Release status

This directory is a pre-publication release candidate. Figures 1-9 are frozen
and reproducible from the included source tables. Figure 8 uses the corrected
36 x 200-ns molecular-dynamics release; it reports initialized-pose dynamics
and explicitly withholds an equilibrium affinity ranking because 0/12 cells
passed all registered convergence gates. The earlier 100-ns Figure 8 is
retained only in private project provenance because it predates correction of
the REP04 annotation; it is excluded from this public repository.

No passwords, private keys, raw sequencing reads, GTDB databases or production
MD trajectories are stored in this repository.

## Repository layout

| Path | Contents |
| --- | --- |
| `analysis/figures/` | Frozen source data and render code for main figures |
| `analysis/supplementary/` | Supplementary source data, code and legends |
| `figures/` | Stable public publication PDFs |
| `workflow/upstream/` | Population-genomics and MCR analysis code |
| `workflow/md/portable/` | Public MD production, analysis and 200-ns extension workflow |
| `workflow/md/parameters/` | Frozen 3-NOP parameterization and QM validation records |
| `methods/` | Complete methods, parameter registry and software checklist |
| `data/external/` | Public accession and external-dependency registry |
| `figshare_genomes/` | Figshare build script, metadata template and rights audit |
| `provenance/` | Active-asset registry, checksums and release audit |

## Quick start

Create the figure-rendering environment:

```bash
conda env create -f envs/figures.yml
conda activate mb-mcr-figures
python scripts/reproduce_figures.py --figures all
python scripts/reproduce_supplementary.py
python scripts/audit_release.py
```

To inspect commands without running them:

```bash
python scripts/reproduce_figures.py --figures all --dry-run
python scripts/reproduce_supplementary.py --dry-run
```

Figure 2 additionally requires R and the packages pinned in `envs/figures.yml`.
PyMOL-rendered structure panels are frozen inputs, so Figures 4-7 can be rebuilt
without a licensed PyMOL installation. See `docs/REPRODUCIBILITY_LEVELS.md` for
the distinction between exact figure redraw, upstream recomputation and full MD
reruns.

## Data split

GitHub is intended for code, compact derived tables and figures. The Figshare
item is intended for the 447-genome target cohort, the nested 146-genome
ANI99/AF50 representative set, sanitized metadata and checksums. Sequence
archives must not be published until the source-by-source redistribution review
in `figshare_genomes/SOURCE_RIGHTS_AUDIT_TEMPLATE.tsv` is complete.

Large genome FASTA archives, raw reads, MD trajectories and restart checkpoints
are not stored in Git. Their accession/checksum metadata and deterministic
workflow interfaces are included here.

## Citation and licences

Complete `CITATION.cff.template` after the author list and repository DOI are
known. Code is released under the MIT License. Derived data and figures require
the author-selected licence described in `LICENSE_DATA.md`; third-party genome
assemblies retain their original source terms.

## Contact

Add the corresponding author and repository-maintainer contact before public
release. All remaining metadata fields are listed in
`provenance/PENDING_FIELDS.tsv`.
