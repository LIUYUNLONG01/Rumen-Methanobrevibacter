# Figure 4 v01 panel-by-panel production checklist

## Scope
This package is a data-grounded draft for the HypA structural-divergence main figure. It uses 15 non-redundant HypA haplotypes, 75 AlphaFold2-ptm models and the actual rank-1 PDB coordinates. Manuscript text is intentionally excluded.

## Panel a - Reference-pair structural overlay
- Inputs: HAP0041 canonical and HAP0007 linked rank-1 PDBs.
- Alignment: global sequence correspondence followed by Kabsch superposition of matched C-alpha atoms.
- Values: 47.9% pairwise sequence identity, 1.59 A core C-alpha RMSD, 92.4% core fraction.
- Current draft: real coordinate C-alpha traces; replace with PyMOL/ChimeraX cartoon rendering during final refinement without changing orientation or statistics.

## Panel b - Cys-rich core
- Inputs: the same two rank-1 PDBs.
- Canonical positions: C73/C76/C96/C99.
- Linked positions: C73/C76/C95/C98.
- Current draft: real local backbone and side-chain coordinates. No metal is drawn.

## Panel c - Structural-core divergence
- Inputs: all pairwise core RMSDs, excluding HAP0036-containing comparisons from the global-fold summary.
- Groups: within canonical, within linked and between paralogs.
- Frozen medians: 0.77, 0.92 and 1.41 A.

## Panel d - Paired Cys-region exposure
- Inputs: five-model ensemble medians for eight unique canonical-linked haplotype pairs.
- Frozen paired median difference: +7.25 A2.
- HAP0036-related comparison is square-marked.

## Panel e - Fixed shifts
- Inputs: 16 sequence shifts and HAP0041 alignment-to-residue mapping.
- Current draft combines real-coordinate structure mapping and an alignment-position lollipop.
- Priority labels: Q43K, F46Y, L48F, C52S, I68T, E71K and E101G.

## Deferred refinement
- Replace C-alpha traces with publication-grade cartoon/surface renders.
- Harmonize final sizing and panel lettering with Figures 1-3.
- Review whether quartet-distance inset remains main or supplementary.
