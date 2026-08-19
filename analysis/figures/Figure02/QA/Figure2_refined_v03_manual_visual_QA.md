# Figure 2 refined v03 manual visual QA

Review date: 2026-08-17

## Composite

- PASS: panel letters a-e are present and aligned with panel titles.
- PASS: no title, axis label, legend, annotation or caption is clipped.
- PASS: panels d and e retain separate captions with no overlap.
- PASS: colour use is consistent across panels and remains distinguishable
  without relying on hue alone.
- PASS: all plotted text remains legible in the 183-mm-wide composite.
- PASS: the preview and 600-dpi render have the same geometry.

## Panel-specific checks

- a: both accumulation curves and percentile bands are visible; the annotation
  does not obscure the curves; the legend remains inside the plotting field.
- b: stack order is >=90%, shell, cloud, rare/singleton and not detected from
  left to right. Labels 1,707, 2,180, 2,762, 902, 1,016, 2,539 and 2,048 are
  centred in their correct segments.
- c: all points are within the axis field; the 2,500 y-axis tick is retained;
  the locally weighted fit, tier medians and legend are unobstructed.
- d: Tier A is visibly nested in Tier B, which is nested in Tier C; the
  162-family stable single-copy box is inside Tier B but outside Tier A.
- e: control and case markers, HypA diamond, q column, Tier 2 background and
  footnote are unobstructed; prevalence segments align with the source values.

## Output review

- PASS: full PDF is one page, vector-only and text-searchable.
- PASS: Arial regular, bold and italic fonts are subset embedded.
- PASS: PNG and TIFF are 600 dpi.
- PASS: standalone panels a-e were inspected independently.
