# Release status

| Asset | Status | Public interpretation |
| --- | --- | --- |
| Figure 1 | Frozen | Cohort construction and phylogenomic landscape |
| Figure 2 | Frozen | Quality-aware open pangenome and MCRII associations |
| Figure 3 | Frozen, REP04-corrected | Linked HypA recruitment and locus architecture |
| Figure 4 | Frozen | HypA structural conservation and divergence |
| Figure 5 | Frozen | McrA PTM-proximal variation and C452A validation |
| Figure 6 | Frozen, REP04-corrected | Static pocket-channel states |
| Figure 7 | Frozen, REP04 label corrected | Controlled 3-NOP local accommodation |
| Figure 8 | Frozen, corrected 200 ns | Receptor- and pose-dependent initialized 3-NOP dynamics; no converged affinity ranking |
| Figure 9 | Frozen | Pitta in vivo broad MCRI/MCRII response |

The former REP04 `mcrDG-fusion MCRII` annotation arose from an inappropriate
translation-table branch. The corrected structure is HAP0127 MCRII from a
dual-MCRI/MCRII genomic background, with separate `mcrD` and `mcrG`. Static
geometry was revalidated and the Figure 7 display label was updated without
changing the frozen numerical results.

The 100-ns Figure 8 predates this correction. It is retained only in private
project provenance, is excluded from the public repository and must not be
cited as the final MD result. The active 200-ns release contains 36 complete
trajectories, 144,000 whole/unwrapped/aligned frames and passing dual-F430 QA.
Twenty-six trajectories pass the within-trajectory gate, but no receptor-pose
cell passes all registered convergence criteria. Figure 8 therefore reports
initialized-pose accommodation and survival rather than affinity or physical
off-rates.
