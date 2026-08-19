#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  required <- c("data.table", "ggplot2", "patchwork", "scales", "grid", "svglite", "ragg")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) stop("Missing R packages: ", paste(missing, collapse = ", "))
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
src <- file.path(base_dir, "source_data")
out <- file.path(base_dir, "outputs")
panel_out <- file.path(out, "single_panels_v03")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(panel_out, recursive = TRUE, showWarnings = FALSE)

font <- Sys.getenv("MB_MCR_FIG_FONT", unset = "Arial")

pal <- list(
  ink = "#172027",
  muted = "#66727B",
  axis = "#30383E",
  rule = "#D9E0E4",
  pale = "#F3F5F6",
  blue = "#1F5A85",
  blue_band = "#9FB9CD",
  teal = "#26877F",
  cloud = "#9BB1BC",
  orange = "#E87516",
  orange_band = "#F3C79E",
  green = "#4C956C",
  below_mq = "#84A7BA",
  tier_c = "#EEF5F1",
  tier_b = "#D6E8E2",
  tier_a = "#67A096"
)

theme_fig <- function(base_size = 7.15) {
  theme_classic(base_size = base_size, base_family = font) +
    theme(
      text = element_text(colour = pal$ink),
      plot.title.position = "plot",
      plot.title = element_text(
        face = "bold", size = base_size + 1.05, hjust = 0,
        margin = margin(l = 13, b = 2.2)
      ),
      plot.subtitle = element_text(
        size = base_size - 0.85, colour = pal$ink,
        lineheight = 1.08, margin = margin(l = 13, b = 3.2)
      ),
      plot.tag = element_text(face = "bold", size = base_size + 2.5, colour = pal$ink),
      plot.tag.position = c(0, 1),
      axis.title = element_text(size = base_size, colour = pal$ink),
      axis.text = element_text(size = base_size - 0.65, colour = pal$ink),
      axis.line = element_line(linewidth = 0.42, colour = pal$axis),
      axis.ticks = element_line(linewidth = 0.38, colour = pal$axis),
      axis.ticks.length = unit(1.35, "mm"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.05, colour = pal$ink),
      legend.key = element_blank(),
      plot.margin = margin(4.0, 3.5, 3.0, 3.0)
    )
}

tag_panel <- function(plot, tag) {
  plot + labs(tag = tag)
}

export_plot <- function(plot, stem, width_mm, height_mm, directory = out, preview = FALSE) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  # R PDF devices quantize the MediaBox to whole points. The 0.1-mm width
  # compensation yields 183.092 mm instead of truncating 183 mm to 182.739 mm.
  pdf_width_in <- (width_mm + 0.1) / 25.4

  ggsave(
    file.path(directory, paste0(stem, ".pdf")), plot,
    width = pdf_width_in, height = height_in, units = "in",
    device = grDevices::cairo_pdf, bg = "white"
  )
  ggsave(
    file.path(directory, paste0(stem, ".svg")), plot,
    width = width_in, height = height_in, units = "in",
    device = svglite::svglite, bg = "white"
  )
  ggsave(
    file.path(directory, paste0(stem, ".png")), plot,
    width = width_in, height = height_in, units = "in", dpi = 600,
    device = ragg::agg_png, bg = "white"
  )
  ggsave(
    file.path(directory, paste0(stem, ".tiff")), plot,
    width = width_in, height = height_in, units = "in", dpi = 600,
    device = ragg::agg_tiff, compression = "lzw", bg = "white"
  )
  if (preview) {
    ggsave(
      file.path(directory, paste0(stem, "_preview.png")), plot,
      width = width_in, height = height_in, units = "in", dpi = 180,
      device = ragg::agg_png, bg = "white"
    )
  }
}

# Panel a: pangenome accumulation --------------------------------------------
a <- fread(file.path(src, "Figure2a_open_pangenome_curve_v02.tsv"))
ah <- fread(file.path(src, "Figure2a_heaps_summary_v02.tsv"))
a[, cohort_label := factor(
  cohort_label,
  levels = c("All 146 ANI clusters", "85 HQ/MQ-supported ANI clusters")
)]
primary <- ah[cohort_id == "R146_ALL_MEMBER_CLUSTER"]

label_map_a <- c(
  "All 146 ANI clusters" = "All 146 ANI clusters",
  "85 HQ/MQ-supported ANI clusters" = "HQ/MQ-supported clusters (n = 85)"
)
col_map_a <- c(
  "All 146 ANI clusters" = pal$blue,
  "85 HQ/MQ-supported ANI clusters" = pal$orange
)

p_a <- ggplot(
  a,
  aes(sampled_units, cumulative_families_mean, colour = cohort_label, fill = cohort_label)
) +
  geom_ribbon(
    aes(ymin = cumulative_families_q025, ymax = cumulative_families_q975),
    alpha = 0.24, colour = NA
  ) +
  geom_line(linewidth = 0.78, lineend = "round") +
  annotate(
    "text", x = 5.0, y = 6970,
    label = sprintf(
      "Heaps’ γ = %.3f (%.3f–%.3f)\n%.1f families added at cluster 146",
      primary$heaps_gamma_median, primary$heaps_gamma_q025,
      primary$heaps_gamma_q975, primary$mean_families_added_by_final_unit
    ),
    hjust = 0, vjust = 1, size = 2.28, lineheight = 1.08,
    family = font, colour = pal$ink
  ) +
  scale_colour_manual(values = col_map_a, labels = label_map_a) +
  scale_fill_manual(values = col_map_a, labels = label_map_a) +
  scale_x_continuous(
    limits = c(0, 150), breaks = seq(0, 150, 25), expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = c(1000, 3000, 5000, 7000), labels = comma, expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(800, 7200), clip = "on") +
  labs(
    title = "Open pangenome across ANI clusters",
    x = "ANI99/AF50 clusters sampled",
    y = "Cumulative QC families"
  ) +
  theme_fig() +
  theme(
    legend.position = c(0.53, 0.11),
    legend.direction = "vertical",
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = alpha("white", 0.82), colour = NA),
    legend.spacing.y = unit(0.2, "mm"),
    legend.key.height = unit(2.7, "mm"),
    legend.margin = margin(0, 0, 0, 0)
  ) +
  guides(
    colour = guide_legend(override.aes = list(linewidth = 0.9, alpha = 1)),
    fill = "none"
  )
p_a <- tag_panel(p_a, "a")

# Panel b: quality-aware family-frequency spectrum ---------------------------
b_audit <- fread(file.path(src, "Figure2b_family_universe_audit_v02.tsv"))
b <- fread(file.path(src, "Figure2b_quality_aware_frequency_spectrum_v02.tsv"))
b2 <- b[, .(
  family_count = sum(family_count)
), by = .(cohort_id, cohort_label, display_stratum, display_order)]
b2[, cohort_plot := factor(
  cohort_id,
  levels = c("R85_HQMQ_CLUSTER", "R146_ALL_MEMBER_CLUSTER"),
  labels = c("HQ/MQ-supported\nclusters\n(n = 85)", "All 146\nclusters")
)]

strata_levels <- c(
  ">=90% prevalence", "Shell (15-<90%)", "Cloud (2-<15%)",
  "Rare/singleton (<2%)", "Not detected"
)
b2[, display_stratum := factor(display_stratum, levels = strata_levels)]
strata_cols <- c(
  ">=90% prevalence" = pal$blue,
  "Shell (15-<90%)" = pal$teal,
  "Cloud (2-<15%)" = pal$cloud,
  "Rare/singleton (<2%)" = pal$orange,
  "Not detected" = "#DDE2E5"
)
strata_labels <- c(
  ">=90% prevalence" = "≥90% prevalence",
  "Shell (15-<90%)" = "Shell (15–<90%)",
  "Cloud (2-<15%)" = "Cloud (2–<15%)",
  "Rare/singleton (<2%)" = "Rare/singleton (<2%)",
  "Not detected" = "Not detected"
)

complete <- b_audit[1, denominator]
assigned <- b_audit[category == "Assigned orthogroups", family_count]
unassigned <- b_audit[category == "Unassigned singleton families", family_count]
qc <- b_audit[grepl("Assigned, non-short", category), family_count]
b2[, segment_label := ifelse(family_count >= 700, comma(family_count), "")]
b2[, label_colour := ifelse(
  as.character(display_stratum) %in% c("Cloud (2-<15%)", "Not detected"),
  pal$ink, "white"
)]
b2[, cohort_y := ifelse(cohort_id == "R146_ALL_MEMBER_CLUSTER", 2, 1)]
setorder(b2, cohort_id, display_order)
b2[, segment_xmax := cumsum(family_count), by = cohort_id]
b2[, segment_xmin := segment_xmax - family_count]
b2[, segment_xmid := segment_xmin + family_count / 2]

p_b <- ggplot(b2) +
  geom_rect(
    aes(
      xmin = segment_xmin, xmax = segment_xmax,
      ymin = cohort_y - 0.24, ymax = cohort_y + 0.24,
      fill = display_stratum
    ),
    colour = "white", linewidth = 0.32
  ) +
  geom_text(
    aes(x = segment_xmid, y = cohort_y, label = segment_label, colour = label_colour),
    size = 2.05, family = font, show.legend = FALSE
  ) +
  scale_colour_identity() +
  scale_fill_manual(values = strata_cols, labels = strata_labels, drop = FALSE) +
  scale_x_continuous(
    limits = c(0, 7000), breaks = c(0, 2000, 4000, 6000),
    labels = comma, expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0.54, 2.46), breaks = c(1, 2),
    labels = c("HQ/MQ-supported\nclusters\n(n = 85)", "All 146\nclusters"),
    expand = c(0, 0)
  ) +
  labs(
    title = "Quality-aware family-frequency spectrum",
    subtitle = sprintf(
      "%s total = %s assigned + %s unassigned singletons\n%s assigned, non-short-dominated families shown",
      comma(complete), comma(assigned), comma(unassigned), comma(qc)
    ),
    x = "Families", y = NULL
  ) +
  theme_fig() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 6.15, lineheight = 0.92, margin = margin(r = 2.2)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "vertical",
    legend.key.width = unit(3.1, "mm"),
    legend.key.height = unit(2.5, "mm"),
    legend.spacing.x = unit(1.0, "mm"),
    legend.spacing.y = unit(0.2, "mm"),
    legend.margin = margin(t = 1.0, b = -1.5),
    plot.subtitle = element_text(size = 6.0, lineheight = 1.08, margin = margin(l = 13, b = 2.0))
  ) +
  guides(fill = guide_legend(nrow = 3, byrow = FALSE))
p_b <- tag_panel(p_b, "b")

# Panel c: completeness and family richness ----------------------------------
c <- fread(file.path(src, "Figure2c_completeness_family_richness_v02.tsv"))
cc <- fread(file.path(src, "Figure2c_correlation_summary_v02.tsv"))
ct <- fread(file.path(src, "Figure2c_quality_tier_summary_v02.tsv"))
c[, quality_label := factor(quality_label, levels = c("Below MQ", "MQ", "HQ"))]
ct[, quality_label := factor(quality_label, levels = c("Below MQ", "MQ", "HQ"))]
qcols <- c("Below MQ" = pal$below_mq, "MQ" = pal$orange, "HQ" = pal$green)

p_c <- ggplot(c, aes(checkm2_completeness, families_present, colour = quality_label)) +
  geom_point(alpha = 0.72, size = 0.72) +
  geom_smooth(
    aes(group = 1), method = "loess", span = 0.55, se = FALSE,
    colour = pal$ink, linewidth = 0.62
  ) +
  geom_point(
    data = ct,
    aes(completeness_median, families_present_median, fill = quality_label),
    inherit.aes = FALSE, shape = 23, size = 2.15,
    colour = "white", stroke = 0.5
  ) +
  annotate(
    "text", x = 25.5, y = 2440,
    label = sprintf("Spearman ρ = %.3f; P = 3.33 × 10⁻¹⁸⁶", cc$Spearman_rho),
    hjust = 0, vjust = 1, size = 2.12, family = font, colour = pal$ink
  ) +
  scale_colour_manual(values = qcols) +
  scale_fill_manual(values = qcols, guide = "none") +
  scale_x_continuous(
    limits = c(24, 102), breaks = c(30, 50, 70, 90), expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(250, 2500), breaks = c(500, 1000, 1500, 2000, 2500),
    labels = comma, expand = c(0, 0)
  ) +
  labs(
    title = "Completeness and family richness",
    x = "CheckM2 completeness (%)",
    y = "Families detected per genome"
  ) +
  theme_fig() +
  theme(
    plot.title = element_text(
      face = "bold", size = 7.75, hjust = 0,
      margin = margin(l = 13, b = 2.2)
    ),
    legend.position = c(0.74, 0.15),
    legend.background = element_rect(fill = alpha("white", 0.82), colour = NA),
    legend.key.height = unit(2.6, "mm"),
    legend.spacing.y = unit(0.1, "mm"),
    legend.margin = margin(0, 0, 0, 0)
  )
p_c <- tag_panel(p_c, "c")

# Panel d: nested persistent-family evidence tiers ---------------------------
d <- fread(file.path(src, "Figure2d_persistent_family_tiers_v02.tsv"))
d_count <- setNames(d$family_count, d$set_id)

round_rect <- function(xmin, xmax, ymin, ymax, fill, colour, linewidth = 0.6, radius = 2.0) {
  annotation_custom(
    grob = roundrectGrob(
      r = unit(radius, "mm"),
      gp = gpar(fill = fill, col = colour, lwd = linewidth)
    ),
    xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax
  )
}

p_d <- ggplot() +
  round_rect(0.02, 0.98, 0.02, 0.96, pal$tier_c, "#7F9F94", 0.8, 2.1) +
  round_rect(0.13, 0.89, 0.16, 0.79, pal$tier_b, "#4D8E83", 0.75, 2.1) +
  round_rect(0.27, 0.76, 0.39, 0.67, pal$tier_a, "white", 0.8, 2.1) +
  round_rect(0.47, 0.86, 0.20, 0.34, "white", pal$axis, 0.8, 1.5) +
  annotate(
    "text", x = 0.075, y = 0.895,
    label = sprintf("Tier C  %s", comma(d_count[["Tier_C"]])),
    hjust = 0, family = font, fontface = "bold", size = 2.55, colour = pal$ink
  ) +
  annotate(
    "text", x = 0.075, y = 0.825,
    label = "model-dependent sensitivity",
    hjust = 0, family = font, fontface = "italic", size = 2.05, colour = pal$muted
  ) +
  annotate(
    "text", x = 0.175, y = 0.725,
    label = sprintf("Tier B  %s", comma(d_count[["Tier_B"]])),
    hjust = 0, family = font, fontface = "bold", size = 2.55, colour = pal$ink
  ) +
  annotate(
    "text", x = 0.175, y = 0.655,
    label = "preferred persistent set",
    hjust = 0, family = font, fontface = "italic", size = 2.05, colour = pal$axis
  ) +
  annotate(
    "text", x = 0.515, y = 0.545,
    label = sprintf("Tier A  %s", comma(d_count[["Tier_A"]])),
    family = font, fontface = "bold", size = 2.55, colour = "white"
  ) +
  annotate(
    "text", x = 0.515, y = 0.475,
    label = "conservative observed",
    family = font, fontface = "italic", size = 2.00, colour = "white"
  ) +
  annotate(
    "text", x = 0.665, y = 0.270,
    label = sprintf("%s stable\nsingle-copy", comma(d_count[["Tier_B_stable_single_copy"]])),
    family = font, size = 2.05, lineheight = 0.96, colour = pal$ink
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  labs(
    title = "Nested persistent-family evidence tiers",
    caption = "Tier A is nested within Tier B and Tier C.\nThe 162-family stable single-copy set is a Tier B subset.\nTier B is the primary downstream set."
  ) +
  theme_void(base_family = font) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(
      face = "bold", size = 8.2, hjust = 0,
      margin = margin(l = 13, b = 2.2), colour = pal$ink
    ),
    plot.tag = element_text(face = "bold", size = 9.65, colour = pal$ink),
    plot.tag.position = c(0, 1),
    plot.caption = element_text(
      size = 5.35, hjust = 0, colour = pal$muted,
      lineheight = 1.04, margin = margin(t = 2.0)
    ),
    plot.margin = margin(4.0, 4.0, 3.0, 3.0)
  )
p_d <- tag_panel(p_d, "d")

# Panel e: MCRII-associated accessory candidate modules ----------------------
e <- fread(file.path(src, "Figure2e_MCRII_accessory_modules_v02.tsv"))
setorder(e, display_order)
e[, y := .N - display_order + 1]
e[, tier_label := factor(tier_label, levels = c("Tier 1", "Tier 2"))]
e[, `:=`(
  control_pct = 100 * control_prevalence,
  case_pct = 100 * case_prevalence
)]
tier_cols <- c("Tier 1" = pal$teal, "Tier 2" = pal$orange)

p_e <- ggplot(e) +
  annotate(
    "rect", xmin = -64, xmax = 116, ymin = 0.48, ymax = 3.52,
    fill = pal$orange_band, alpha = 0.13
  ) +
  geom_segment(
    aes(x = 0, xend = 100, y = y, yend = y),
    colour = pal$rule, linewidth = 0.30
  ) +
  geom_hline(yintercept = c(8.5, 7.5, 3.5), colour = "#C9D1D6", linewidth = 0.38) +
  geom_segment(
    aes(x = control_pct, xend = case_pct, y = y, yend = y, colour = tier_label),
    linewidth = 0.66, lineend = "round"
  ) +
  geom_point(
    aes(control_pct, y), shape = 21, size = 1.70,
    fill = "white", colour = pal$ink, stroke = 0.48
  ) +
  geom_point(
    data = e[repeated_MCRII_neighborhood_linkage == FALSE],
    aes(case_pct, y, fill = tier_label),
    shape = 21, size = 1.82, colour = "white", stroke = 0.38
  ) +
  geom_point(
    data = e[repeated_MCRII_neighborhood_linkage == TRUE],
    aes(case_pct, y, fill = tier_label),
    shape = 23, size = 2.18, colour = "white", stroke = 0.42
  ) +
  geom_text(
    aes(
      x = -62.0, y = y, label = module_label,
      fontface = ifelse(repeated_MCRII_neighborhood_linkage, "bold", "plain")
    ),
    hjust = 0, size = 2.00, family = font, colour = pal$ink, show.legend = FALSE
  ) +
  geom_text(
    aes(x = 105.5, y = y, label = phylo_q_label),
    hjust = 0, size = 1.95, family = font, colour = pal$muted
  ) +
  annotate(
    "point", x = 6, y = 13.10, shape = 21, size = 1.70,
    fill = "white", colour = pal$ink, stroke = 0.48
  ) +
  annotate(
    "text", x = 8.8, y = 13.10, label = "MCRI-only",
    hjust = 0, size = 1.95, family = font, colour = pal$ink
  ) +
  annotate(
    "point", x = 40.0, y = 13.10, shape = 21, size = 1.82,
    fill = pal$teal, colour = "white", stroke = 0.38
  ) +
  annotate(
    "text", x = 42.8, y = 13.10, label = "MCRII+, Tier 1",
    hjust = 0, size = 1.95, family = font, colour = pal$ink
  ) +
  annotate(
    "point", x = 75.0, y = 13.10, shape = 21, size = 1.82,
    fill = pal$orange, colour = "white", stroke = 0.38
  ) +
  annotate(
    "text", x = 77.8, y = 13.10, label = "MCRII+, Tier 2",
    hjust = 0, size = 1.95, family = font, colour = pal$ink
  ) +
  annotate(
    "text", x = 105.5, y = 13.10, label = "q_phylo",
    hjust = 0, size = 1.95, family = font, colour = pal$muted
  ) +
  scale_colour_manual(values = tier_cols, guide = "none") +
  scale_fill_manual(values = tier_cols, guide = "none") +
  scale_x_continuous(
    limits = c(-64, 116), breaks = c(0, 25, 50, 75, 100),
    labels = c("0", "25", "50", "75", "100"), expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(0.15, 13.65), expand = c(0, 0)) +
  labs(
    title = "MCRII-associated accessory candidate modules",
    subtitle = "17 MCRII+ versus 59 MCRI-only clusters; Tier 1: phylogeny-adjusted q < 0.10 plus matched support",
    x = "ANI-cluster prevalence (%)", y = NULL,
    caption = "* OG0002535 was within 20 kb of MCRII in all 8 family-positive clusters;\n  other modules were distal or lineage-associated."
  ) +
  theme_fig() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major.x = element_line(colour = pal$rule, linewidth = 0.28),
    panel.grid.minor = element_blank(),
    plot.subtitle = element_text(size = 5.95, margin = margin(l = 13, b = 1.2)),
    plot.caption = element_text(
      size = 5.45, hjust = 0, colour = pal$muted,
      lineheight = 1.03, margin = margin(t = 2.0)
    ),
    plot.margin = margin(4.0, 3.0, 2.0, 3.0)
  )
p_e <- tag_panel(p_e, "e")

# Composite layout ------------------------------------------------------------
top <- p_a + p_b + p_c + plot_layout(widths = c(1.15, 1.24, 0.95))
bottom <- p_d + p_e + plot_layout(widths = c(0.99, 2.12))
final <- top / bottom +
  plot_layout(heights = c(1.00, 1.02)) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(2.5, 2.5, 2.5, 2.5)
    )
  )

export_plot(
  final, "Figure2_pangenome_refined_v03",
  width_mm = 183, height_mm = 137, directory = out, preview = TRUE
)

panel_specs <- list(
  a = list(plot = p_a, width = 68, height = 62),
  b = list(plot = p_b, width = 72, height = 66),
  c = list(plot = p_c, width = 56, height = 62),
  d = list(plot = p_d, width = 67, height = 65),
  e = list(plot = p_e, width = 116, height = 62)
)

for (panel_id in names(panel_specs)) {
  spec <- panel_specs[[panel_id]]
  export_plot(
    spec$plot,
    paste0("Figure2", panel_id, "_refined_v03"),
    width_mm = spec$width, height_mm = spec$height,
    directory = panel_out, preview = FALSE
  )
}

message("[DONE] Figure 2 refined v03 rendered in: ", out)
