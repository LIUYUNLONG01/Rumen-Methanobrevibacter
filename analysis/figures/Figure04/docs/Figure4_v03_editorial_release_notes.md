# Figure 4 v03 editorial release

## Purpose

This release refines Figure 4 for journal submission without changing the frozen HypA sequence, model, RMSD, solvent-accessibility or fixed-shift data. It separates global-fold conservation from local Cys-region and lineage-fixed differences.

## Editorial changes

- Panels a, b and e use newly ray-traced PyMOL assets generated from the frozen rank-1 PDB models.
- Panel a combines the complete HAP0041-HAP0007 overlay with an explicit four-Cys scaffold focus.
- Panel b shows two orthogonal views of the aligned Cys-rich region and preserves the paired quartet-distance result.
- Panel c combines boxplots, all pairwise values, low-confidence HAP0036 flags, medians, sample sizes and descriptive rank-sum comparisons.
- Panel d uses direct linked-minus-canonical Cys SASA differences, preserving the eight same-genome pairs and the exploratory paired test.
- Panel e links two orthogonal structure views to all 16 alignment-defined shifts and the seven predefined priority shifts.
- The seven priority shifts are displayed as three charge changes, two hydrophobic/aromatic changes, one Cys change and one other-polar change.
- Vector PDF and SVG files, 600-dpi PNG files and five standalone panels are supplied.

## Statistical and interpretation guardrails

- Pairwise structural distances in panel c are not independent. The displayed two-sided rank-sum P values are descriptive and are not treated as replicate-level confirmatory tests.
- The within-canonical versus within-linked descriptive comparison is P=0.014; it is not labelled nonsignificant.
- The panel d paired Wilcoxon result is exploratory because only eight unique genome pairs are available.
- All structures are predicted apo models. Metal identity, occupancy and direct MCRII interaction are not inferred.

## Reproduction

Run:

```bash
bash scripts/237_run_Figure4_v03_editorial.sh
```

The command rerenders the structural assets, rebuilds the main figure and five standalone panels, performs frozen-value and render QA, and creates the submission archive.
