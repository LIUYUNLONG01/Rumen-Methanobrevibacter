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

## Required publication action

1. Retain the five unaffected receptor datasets.
2. Replace REP04 with `HAP0127 dual-background MCRII` and a corrected McrA2B2G2 receptor.
3. Recompute REP04 channel/static-refinement metrics and quantify old-versus-corrected changes.
4. Rerun the six REP04 production trajectories (two poses x three registered seeds x 100 ns).
5. Refit Figure 7 statistics after substituting corrected REP04 trajectories.

The PDB files in `corrected_candidates/` are geometry-preserving truncation candidates, not
final inferential structures; they require relaxation and all original receptor/F430 QA gates.
