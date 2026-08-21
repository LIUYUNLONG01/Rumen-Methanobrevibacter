# 200 ns correction-aware formal analysis pipeline v01

This pipeline reuses the frozen hybrid manifest in which array indices 18-23
point to the table-11-corrected REP04 systems. It never reads the superseded
pre-correction REP04 trajectories as active inputs.

The ordered stages are:

1. Verify 36 run-status files, 7,200 complete chunks, DCD/state headers and
   720,000 online-metric rows.
2. Reconstruct whole molecules, continuously unwrap each molecule, align the
   protein backbone and write one 0-200 ns aligned solute DCD per trajectory.
3. Recompute 50-ps RMSD, target O-Ni distances, pose survival, F430 integrity
   and homologous 4/5-A contact occupancies for 20-200 and 100-200 ns windows.
4. Independently rescan all aligned coordinates and source-DCD hashes.
5. Aggregate trajectory-level endpoints, compare 20-100 with 100-200 ns and
   apply the registered last-two-20-ns and final-half replicate gates at 200 ns.

All CPU work is submitted to AMD partitions. SMP is not used. Frames remain
autocorrelated observations; independent trajectories are the inferential unit.

Before submission, set `MBMCR_PROJECT_ROOT` and `MBMCR_ENV_BIN`, create the
pipeline `logs/` directory, and submit from the analysis-pipeline directory so
the relative Slurm log paths resolve consistently. The public launch registry
uses host-neutral placeholders; job identifiers and frozen script hashes are
retained as execution provenance.
