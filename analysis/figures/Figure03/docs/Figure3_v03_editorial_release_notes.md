# Figure 3 v03 editorial release

## Purpose

This release refines the visual hierarchy of the corrected Figure 3 without changing the frozen biological evidence. It uses a landscape five-panel layout and exports the complete figure plus every panel in PNG, PDF and SVG formats.

## Scientific safeguards

- Panel a uses `Figure3a_MCRII_cluster_trait_source_data_v02.tsv`.
- Panel b uses the translation-table-corrected v02 locus tables.
- `CL0002` and `CL0029` are rendered with separate `mcrD` and `mcrG` genes under genetic code 11.
- No `mcrDG` fusion state or fusion legend is retained.
- Panel d shows a 7-window centered rolling mean for readability, with the original values plotted faintly and retained unchanged in the source table.
- Panels c and e retain the frozen clade and model-support statistics.

## Reproduction

```bash
bash scripts/319_run_Figure3_v03_editorial.sh
```

The renderer performs source-data assertions, writes a render QA table and records SHA256 hashes for source and output artifacts.
The run script also creates `outputs/Figure3_v03_editorial_submission_bundle.zip` and records its checksum in `provenance/Figure3_v03_editorial_submission_bundle_SHA256.tsv`.

## Proposed legend

**Figure 3 | Repeated recruitment of a linked HypA paralog remodels MCRII neighborhoods.**
**a,** Distribution of linked HypA across the 17 MCRII-positive population clusters. Filled circles denote linked HypA and squares identify complete MCRII loci used in panel b. The patchy distribution is inconsistent with simple vertical inheritance. **b,** Gene architecture of 15 complete MCRII loci aligned to the midpoint of `mcrB`; shaded rows contain linked HypA. All eight linked loci position HypA upstream of and co-oriented with the MCRII core. `CL0002` and `CL0029` contain separate `mcrD` and `mcrG` genes after genetic-code-11 correction. **c,** HypA family tree showing a strongly supported, restricted linked-HypA paralog clade distinct from canonical HypA. **d,** Sliding-window ancestry affinity across the HypA-centered segment. Lines are centered 7-window rolling means and faint traces show the unsmoothed values. **e,** Evidence-supported model in which an extended HypA-centered segment was repeatedly recruited into lineage-native electron-transfer and MCRII recipient backgrounds. Alternative transfer of a preassembled four-gene cassette, whole-core cotransfer and a demonstrated transposase-mediated insertion are not supported by the available evidence.
