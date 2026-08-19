# REP04 corrected connected-channel revalidation v01

## Decision

The original Figure 6 connected-probe protocol was recovered from the Slurm accounting
record and rerun without algorithmic changes. The frozen REP04 result was first reproduced
as a legacy control. The corrected HAP0127 dual-background MCRII receptor was then analysed
with the same 40-A cube, 0.50/0.25-A grids, sulfonate-S2/distal-centroid targets, 0.40-1.60-A
probe series, and uniform van-der-Waals radius sensitivity of plus or minus 0.10 A.

The frozen, legacy-control and corrected files are byte-identical for all four condition
summaries, all 100 probe-curve records and the per-state QA table. The corrected consensus
bottleneck is 1.375 A (range 1.35-1.40 A), and all four conditions remain connected for a
1.0-A probe. The common-probe and measured-bottleneck masks are also exactly identical,
containing 10,271 and 2,534 voxels, respectively.

All 22 gate-contact records are geometrically identical after the registered McrG
renumbering. The only changed gate labels are F:307:LEU to F:120:LEU and F:310:ARG to
F:123:ARG. The former `mcrDG-fusion MCRII` display label is replaced by
`HAP0127 dual-background MCRII` throughout the corrected source tables.

## Publication boundary

Figure 6 can be released after relabelling because the corrected connected-channel result
is exactly robust. This remains a static steric-accessibility calculation. It does not
measure ligand-entry kinetics, dynamic opening probability, affinity, residence time,
Ni coordination chemistry, or catalytic energetics. The corrected 100-ns REP04 rerun and
the receptor-level Figure 7 refit remain separate requirements.
