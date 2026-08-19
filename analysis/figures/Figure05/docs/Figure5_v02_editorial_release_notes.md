# Figure 5 v02 editorial release

## Purpose

This release refines Figure 5 for journal submission while preserving every frozen analytical value from v01. It links McrA PTM-site conservation, MCRI-MCRII fixed differences, the C452A lineage, and raw-read validation in one evidence hierarchy.

## Editorial changes

- Panels a and c use coordinate-faithful 1MRO renders with a shared view and enlarged structural content.
- Panel a reports the complete PTM abbreviations and parent residues; F430 is retained as a teal spatial landmark.
- Panel b is rendered as an explicit 69 x 17 cell matrix with group separators and three independent side tracks: lineage (L), genome quality (Q), and C452A state (A).
- Panel c distinguishes fixed differences within +/-5 and +/-10 alignment columns of PTM sites from all other mapped differences.
- Panel d separates phylogenetic support from the A+/B/C evidence hierarchy.
- Panel e presents whole-contig coverage, allele/strand support, competitive specificity, and focal k-mer uniqueness in aligned evidence blocks.
- Vector PDF and SVG files, 600-dpi PNG files, and five standalone panels are supplied.

## Interpretation guardrails

- The three C452A haplotypes form an exact unrooted split with moderate branch support (SH-aLRT 83.1; UFBoot 92).
- HAP0021 has raw-read and competitive-remapping support for the genomic AGC codon and contig assignment.
- The analysis does not establish S-methylation of A452, a PTM state at A452, or a catalytic consequence of the amino-acid substitution.
- Figure 5 does not display or infer an mcrDG fusion state.

## Reproduction

Run:

```bash
bash scripts/250_run_Figure5_v02_editorial.sh
```

The command rerenders the 1MRO structural assets, rebuilds the main figure and five standalone panels, runs frozen-value and render QA, and creates the submission archive.
