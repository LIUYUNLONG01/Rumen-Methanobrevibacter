# Figure 8 corrected 200-ns release

This directory contains the active, correction-aware molecular-dynamics release
for Figure 8. It replaces the historical 100-ns Figure 8, which predates the
REP04 translation-table correction and remains excluded from submission.

## Registered design

- Six MCR receptor structures.
- Two matched 3-NOP starting orientations.
- Three independent seed sets per receptor-orientation cell.
- Thirty-six 200-ns trajectories; 7.2 microseconds aggregate production.
- 144,000 whole, unwrapped and aligned 50-ps frames.
- Primary window: 20-200 ns.
- Extension-validation window: 100-200 ns.
- Original-checkpoint comparison window: 20-100 ns.

The active REP04 identity is `HAP0127 dual-background MCRII`; the obsolete
`mcrDG-fusion MCRII` label is prohibited in active outputs.

## Release status

The production, independent aligned-DCD and aggregate audits all pass 36/36.
Both F430 cofactors pass the registered integrity gate in every trajectory.
Twenty-six of 36 trajectories pass the 160-180 versus 180-200 ns
within-trajectory gate. One receptor-orientation cell passes the final-half
between-replicate gate, but no cell passes all registered convergence gates.
The frozen decision is therefore `200NS_CONVERGENCE_NOT_ESTABLISHED`.

The supported claim is receptor- and orientation-dependent initialized-pose
accommodation and survival. The release does not estimate affinity, physical
off-rates, redox chemistry, bond cleavage or in vivo efficacy.

## Reproduction

```bash
python analysis/figures/Figure08/scripts/prepare_figure8_200ns_v01.py
python analysis/figures/Figure08/scripts/assemble_figure8_200ns_v01.py
python analysis/figures/Figure08/scripts/validate_figure8_200ns_v01.py
```

Use the repository `envs/figures.yml` environment. Final outputs, standalone
panels, source tables, server audits and render QA are retained under
`outputs/`, `source_data/`, `provenance/` and `QA/`, respectively.
