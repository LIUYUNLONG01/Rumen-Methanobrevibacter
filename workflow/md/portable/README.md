# Portable molecular-dynamics workflow

This directory contains the public, host-independent subset of the registered
3-NOP/MCR workflow. It covers formal 100-ns production, correction-aware
100-to-200-ns continuation, trajectory QA and the registered analysis endpoints.

## Runtime variables

Set both variables before submitting a Slurm job:

```bash
export MBMCR_PROJECT_ROOT=/path/to/Mb_MCR_3NOP_MD_project
export MBMCR_ENV_BIN=/path/to/conda/envs/mb-mcr-md/bin
```

The project root must contain the frozen manifests, preflight records, receptor
systems and 100-ns checkpoints described by the Figshare/MD data deposit. Large
trajectories and checkpoints are deliberately not versioned in GitHub.

## Layout

- `production/`: registered 36-cell GPU production runner and Slurm launcher.
- `extension_200ns/`: fail-closed readiness audit and resume-safe continuation.
- `analysis/`: whole/unwrapped/aligned QA, RMSD/O-Ni/contact summaries, snapshots
  and release packaging.
- `registries/`: analysis endpoints, contrasts, state definitions and claim
  guardrails.
- `../parameters/`: frozen GAFF2/AM1-BCC and molecule-specific torsion records.

## Scientific boundary

REP04 must use the table-11-corrected receptor and corrected six-row manifest
for array indices 18-23. Pre-correction `mcrDG-fusion` manifests and the former
100-ns Figure 8 are not public active inputs. The correction-aware 36 x 200-ns
release, Figure 8 and Extended Data 8 passed the registered production,
whole/unwrapped/aligned, integrity and render audits. Because no receptor-pose
cell passed every convergence gate, the frozen interpretation remains limited
to initialized-pose dynamics rather than an equilibrium affinity ranking.
