# Molecular-dynamics release boundary

The no-fee 3-NOP route uses GAFF2 bonded/Lennard-Jones terms, AM1-BCC charges
and the registered molecule-specific torsion correction supplied under
`parameters/`. Production and whole/unwrapped/aligned analysis scripts are under
`scripts/`; the current 200-ns extension registry is under `extension_200ns/`.

The final MD deposit must contain, for all 36 receptor-pose-replicate cells:

- corrected starting topology and coordinates;
- random-seed and parameter hashes;
- restart checkpoints and 0-200 ns trajectories;
- whole/unwrapped/aligned analysis-ready trajectories or deterministic build commands;
- RMSD, target O-Ni distance, contact occupancy, pose survival and dual-F430 QA tables;
- convergence and between-replicate decision tables;
- file checksums and job accounting.

Figure 8 remains pending until this inventory and its scientific QA pass. The
pre-correction 100-ns Figure 8 is excluded from the public repository and is not
an active result. Portable public scripts are under `portable/`; environment-
specific server snapshots and pre-correction manifests are intentionally not
part of the GitHub release.
