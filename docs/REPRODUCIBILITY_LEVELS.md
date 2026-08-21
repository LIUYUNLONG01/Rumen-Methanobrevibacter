# Reproducibility levels

## Level 1: exact figure redraw

Figures 1-9 can be regenerated from the frozen compact source tables and
structure renders included in this repository. The unified command is
`python scripts/reproduce_figures.py --figures all`. Numerical and render QA
files are written inside each figure directory.

## Level 2: upstream analysis recomputation

`workflow/upstream/` preserves the analysis scripts used for genome QC,
taxonomy, MCR extraction, phylogenetics, pangenomics, C452A validation and
linked-HypA analyses. These scripts require public genome/read accessions,
large reference databases such as GTDB R232 and KOfam, and an HPC scheduler.
Historical cluster paths are provenance, not portable defaults. Reconfigure
paths and resources before execution.

## Level 3: molecular-dynamics rerun

`workflow/md/` contains setup and analysis scripts, the no-fee GAFF2/AM1-BCC
3-NOP parameter route, run registries and the 200-ns extension controller.
Complete reruns additionally require the deposited starting systems,
checkpoints and trajectories. Independent MD runs are expected to be
statistically comparable rather than byte-identical. The active Figure 8 was
frozen after all corrected 200-ns trajectories passed production and
whole/unwrapped/aligned trajectory QA. Because the preregistered convergence
decision remained negative, the figure reports initialized-pose dynamics and
does not claim a converged affinity ranking.
