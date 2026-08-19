# Figure 6 v04 editorial release

## Scope

This release refines the corrected Figure 6 v03 into a compact journal-scale layout. It preserves the frozen static connected-probe analysis and does not recalculate receptor geometry or channel maps.

## Scientific corrections retained

- REP04 is **HAP0127 dual-background MCRII**, not a fusion state.
- REP04 retains a consensus bottleneck of 1.375 A, a four-condition range of 1.35-1.40 A and 4/4 open conditions at a 1.0-A probe.
- Corrected REP04 channel summaries, 100-point probe curves, voxel maps and registered gate-contact geometry reproduce the frozen result.
- Corrected McrG gate positions are F120 and F123 in the supporting analysis.
- REP01 is left-censored below 0.40 A because no connected path was found at the tested radii.

## Editorial changes

- Six-state 2 x 3 structure atlas with consistent camera, labels and active-site magnification.
- Status-aware open/closed labeling without treating technical conditions as biological replicates.
- Bottleneck intervals and exact values shown together.
- Discrete connectivity matrix with the 1.0-A decision column highlighted.
- Explicit boundary separating static accessibility from ligand-entry kinetics, dynamic opening and affinity.

## Reproduction

Run:

```bash
bash scripts/263_run_Figure6_v04_editorial.sh
```

The bundle contains frozen corrected source tables, six frozen PyMOL renders, REP04 revalidation evidence, source-data exports, vector and raster figures, QA records and an SHA256 manifest.
