# Figure 2 refined v03

## Status

Publication-ready refinement of Figure 2. The v03 renderer changes only visual
encoding and layout. All numerical values, cohort definitions, statistical
results and biological qualifications are read from the frozen v02 source
tables without re-estimation.

Automated validation status: **PASS (99/99 checks; 0 warnings)**.

## Main deliverables

- outputs/Figure2_pangenome_refined_v03.pdf: one-page, vector-only PDF with
  subset-embedded Arial fonts.
- outputs/Figure2_pangenome_refined_v03.svg: editable vector artwork.
- outputs/Figure2_pangenome_refined_v03.png: 600-dpi RGB raster.
- outputs/Figure2_pangenome_refined_v03.tiff: 600-dpi LZW TIFF.
- outputs/Figure2_pangenome_refined_v03_preview.png: 180-dpi review copy.
- outputs/single_panels_v03/: panels a-e in PDF, SVG, PNG and TIFF.

The composite figure is designed at 183 x 137 mm. The PDF MediaBox is
183.092 x 136.878 mm because R PDF devices quantize page dimensions to whole
PostScript points; PNG, TIFF and SVG retain the requested dimensions directly.

## Reproduction

Run from this directory:

    Rscript scripts/207_render_Figure2_pangenome_refined_v03.R .
    python3 scripts/208_validate_Figure2_refined_v03.py

The renderer requires data.table, ggplot2, patchwork, scales, svglite and ragg.
Set MB_MCR_FIG_FONT to override Arial.

## Scientific locks

- Panel a: 146 ANI99/AF50 clusters, 500 random orders, Heaps' gamma 0.328
  (2.5th-97.5th percentiles 0.241-0.415), and 10.6 mean families added by
  the final cluster.
- Panel b: 17,673 complete families = 7,782 assigned orthogroups + 9,891
  unassigned singleton families; 6,777 assigned, non-short-dominated families
  are displayed.
- Panel c: 447 genomes; Spearman rho = 0.923, P = 3.33 x 10^-186.
- Panel d: Tier A = 248, Tier B = 683, Tier C = 1,147; the 162 stable
  single-copy families are a Tier B subset.
- Panel e: 17 MCRII-positive versus 59 MCRI-only ANI clusters. Tier 1 contains
  12 families in nine patterns; Tier 2 contains three families in three
  patterns. No non-MCR candidate reached phylogeny-adjusted q < 0.05.
  OG0002535 occurred in 8/17 versus 0/59 clusters and was within 20 kb of MCRII
  in all eight family-positive clusters.

The candidate-module analysis is associative. Repeated HypA linkage does not
establish direct regulation, metal delivery to MCR or causality.

## QA and provenance

- QA/Figure2_refined_v03_validation.tsv: all individual checks.
- QA/Figure2_refined_v03_validation_summary.json: machine-readable summary.
- QA/Figure2_refined_v03_sha256.tsv: SHA-256 manifest.
- QA/Figure2_refined_v03_manual_visual_QA.md: manual layout review.
- provenance/Figure2_refined_v03_version_lock.json: version and claim lock.
