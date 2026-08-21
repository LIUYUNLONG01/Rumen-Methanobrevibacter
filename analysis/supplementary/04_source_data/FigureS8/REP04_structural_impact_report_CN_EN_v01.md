# REP04 structural-impact audit v01

## Decision

The old REP04 receptor is not only mislabeled. Chains C and F each contain 452 residues,
whereas the table-11 gene model supports a 265-aa McrG. The first 187 residues of each chain
are the false McrD/stop-spacer extension generated from the code-4 composite ORF.

The false extension is spatially remote from site-1 F430 (40.27 A),
the selected 3-NOP (41.05 A), and the 5-A F430 protein shell
(35.77 A). It nevertheless contacts McrB at
4.10 A and is covalently attached to the retained McrG N terminus.
Consequently, direct static active-site geometry may prove robust after correction, but the
old REP04 trajectories cannot support receptor-level inference without a corrected rerun.

## Publication-action resolution

1. The five unaffected receptor datasets were retained.
2. REP04 was replaced by `HAP0127 dual-background MCRII` and a corrected McrA2B2G2 receptor.
3. REP04 channel and static-refinement metrics were recomputed and revalidated.
4. All 36 production trajectories, including the six corrected REP04 trajectories, were run uniformly to 200 ns using the registered seeds.
5. Corrected whole/unwrapped/aligned trajectories were reanalysed for the final Figure 8 and Extended Data 8 release.

The final release contains 36 complete trajectories, 144,000 analysed frames and
36/36 passing F430 integrity QA. No receptor-pose cell passed every registered
convergence criterion; therefore the result is interpreted as initialized-pose
accommodation and survival, not an equilibrium affinity ranking.

The PDB files in `corrected_candidates/` remain historical geometry-preserving
truncation candidates and are not the final inferential structures. The active
release uses the corrected, relaxed and revalidated REP04 model.
