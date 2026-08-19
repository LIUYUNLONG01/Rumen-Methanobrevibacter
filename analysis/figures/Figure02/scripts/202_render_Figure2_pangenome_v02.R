#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  required <- c("data.table", "ggplot2", "patchwork", "scales", "grid")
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
dir.create(out, recursive = TRUE, showWarnings = FALSE)
font <- Sys.getenv("MB_MCR_FIG_FONT", unset = "Arial")

pal <- list(
  blue = "#2F5D7C", orange = "#D38445", teal = "#3B7F78", green = "#6B9A78",
  dark = "#222222", mid = "#6F7478", light = "#D7DADD", pale = "#EEF0F1",
  tierC = "#DCE7DF", tierB = "#AFC9C0", tierA = "#5D8E86"
)

theme_fig <- function(base_size = 7.3) {
  theme_classic(base_size = base_size, base_family = font) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.0, hjust = 0, margin = margin(b = 2)),
      plot.subtitle = element_text(size = base_size - 0.8, colour = pal$dark, margin = margin(b = 3)),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.7, colour = pal$dark),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.0),
      plot.margin = margin(4, 5, 4, 5)
    )
}

# Panel a ---------------------------------------------------------------------
a <- fread(file.path(src, "Figure2a_open_pangenome_curve_v02.tsv"))
ah <- fread(file.path(src, "Figure2a_heaps_summary_v02.tsv"))
a[, cohort_label := factor(cohort_label, levels = c(
  "All 146 ANI clusters", "85 HQ/MQ-supported ANI clusters"
))]
primary <- ah[cohort_id == "R146_ALL_MEMBER_CLUSTER"]
label_map_a <- c(
  "All 146 ANI clusters" = "All 146 ANI clusters",
  "85 HQ/MQ-supported ANI clusters" = "HQ/MQ-supported clusters (n=85)"
)
col_map_a <- c(
  "All 146 ANI clusters" = pal$blue,
  "85 HQ/MQ-supported ANI clusters" = pal$orange
)

p_a <- ggplot(a, aes(sampled_units, cumulative_families_mean, colour = cohort_label, fill = cohort_label)) +
  geom_ribbon(aes(ymin = cumulative_families_q025, ymax = cumulative_families_q975),
              alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.82) +
  annotate(
    "text", x = 2, y = 7080,
    label = sprintf("Heaps' gamma = %.3f (%.3f-%.3f)\n%.1f families added at cluster 146",
                    primary$heaps_gamma_median, primary$heaps_gamma_q025,
                    primary$heaps_gamma_q975, primary$mean_families_added_by_final_unit),
    hjust = 0, vjust = 1, size = 2.35, family = font, colour = pal$dark
  ) +
  scale_colour_manual(values = col_map_a, labels = label_map_a) +
  scale_fill_manual(values = col_map_a, labels = label_map_a) +
  scale_x_continuous(limits = c(0, 150), breaks = seq(0, 150, 25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(500, 7300), breaks = c(1000, 3000, 5000, 7000),
                     labels = comma, expand = c(0, 0)) +
  labs(
    title = "Open pangenome across ANI clusters",
    x = "ANI99/AF50 clusters sampled", y = "Cumulative QC families"
  ) +
  theme_fig() +
  theme(legend.position = "bottom", legend.direction = "vertical",
        legend.margin = margin(t = -4), legend.key.height = unit(2.8, "mm"))

# Panel b ---------------------------------------------------------------------
b_audit <- fread(file.path(src, "Figure2b_family_universe_audit_v02.tsv"))
b <- fread(file.path(src, "Figure2b_quality_aware_frequency_spectrum_v02.tsv"))
b2 <- b[, .(family_count = sum(family_count)), by = .(cohort_id, cohort_label, display_stratum, display_order)]
b2[, cohort_plot := factor(cohort_id, levels = c("R85_HQMQ_CLUSTER", "R146_ALL_MEMBER_CLUSTER"),
                           labels = c("HQ/MQ-supported\nclusters (n=85)", "All 146 clusters"))]
strata_levels <- c(">=90% prevalence", "Shell (15-<90%)", "Cloud (2-<15%)",
                   "Rare/singleton (<2%)", "Not detected")
b2[, display_stratum := factor(display_stratum, levels = strata_levels)]
strata_cols <- c(
  ">=90% prevalence" = pal$blue,
  "Shell (15-<90%)" = pal$teal,
  "Cloud (2-<15%)" = "#91A9B4",
  "Rare/singleton (<2%)" = pal$orange,
  "Not detected" = pal$light
)
complete <- b_audit[1, denominator]
assigned <- b_audit[category == "Assigned orthogroups", family_count]
unassigned <- b_audit[category == "Unassigned singleton families", family_count]
qc <- b_audit[grepl("Assigned, non-short", category), family_count]
b2[, segment_label := ifelse(family_count >= 700, comma(family_count), "")]

p_b <- ggplot(b2, aes(family_count, cohort_plot, fill = display_stratum)) +
  geom_col(width = 0.52, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = segment_label), position = position_stack(vjust = 0.5),
            size = 2.05, family = font, colour = "white") +
  scale_fill_manual(values = strata_cols, drop = FALSE) +
  scale_x_continuous(limits = c(0, 7000), breaks = c(0, 2000, 4000, 6000),
                     labels = comma, expand = c(0, 0)) +
  labs(
    title = "Quality-aware family-frequency spectrum",
    subtitle = sprintf("%s total = %s assigned + %s unassigned singletons\n%s assigned, non-short-dominated families shown",
                       comma(complete), comma(assigned), comma(unassigned), comma(qc)),
    x = "Families", y = NULL
  ) +
  theme_fig() +
  theme(
    axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.box = "vertical", legend.key.width = unit(3.2, "mm"),
    legend.margin = margin(t = 1), plot.subtitle = element_text(size = 6.1)
  ) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

# Panel c ---------------------------------------------------------------------
c <- fread(file.path(src, "Figure2c_completeness_family_richness_v02.tsv"))
cc <- fread(file.path(src, "Figure2c_correlation_summary_v02.tsv"))
ct <- fread(file.path(src, "Figure2c_quality_tier_summary_v02.tsv"))
c[, quality_label := factor(quality_label, levels = c("Below MQ", "MQ", "HQ"))]
ct[, quality_label := factor(quality_label, levels = c("Below MQ", "MQ", "HQ"))]
qcols <- c("Below MQ" = "#8EA7B8", "MQ" = pal$orange, "HQ" = pal$green)

p_c <- ggplot(c, aes(checkm2_completeness, families_present, colour = quality_label)) +
  geom_point(alpha = 0.58, size = 0.85) +
  geom_smooth(aes(group = 1), method = "loess", span = 0.55, se = FALSE,
              colour = pal$dark, linewidth = 0.62) +
  geom_point(data = ct, aes(completeness_median, families_present_median, fill = quality_label),
             inherit.aes = FALSE, shape = 23, size = 2.45, colour = "white", stroke = 0.45) +
  scale_colour_manual(values = qcols) +
  scale_fill_manual(values = qcols, guide = "none") +
  scale_x_continuous(limits = c(24, 102), breaks = c(30, 50, 70, 90), expand = c(0, 0)) +
  scale_y_continuous(limits = c(300, 2225), breaks = c(500, 1000, 1500, 2000),
                     labels = comma, expand = c(0, 0)) +
  labs(
    title = "Completeness and family richness",
    subtitle = sprintf("Spearman rho = %.3f; P = 3.3 x 10^-186", cc$Spearman_rho),
    x = "CheckM2 completeness (%)", y = "Families detected per genome"
  ) +
  theme_fig() +
  theme(legend.position = c(0.72, 0.13), legend.background = element_blank(),
        legend.key.height = unit(2.7, "mm"))

# Panel d ---------------------------------------------------------------------
p_d <- ggplot() +
  annotate("rect", xmin = 0.02, xmax = 0.98, ymin = 0.08, ymax = 0.86,
           fill = pal$tierC, colour = "white", linewidth = 0.45) +
  annotate("rect", xmin = 0.13, xmax = 0.87, ymin = 0.22, ymax = 0.72,
           fill = pal$tierB, colour = "white", linewidth = 0.45) +
  annotate("rect", xmin = 0.28, xmax = 0.72, ymin = 0.38, ymax = 0.56,
           fill = pal$tierA, colour = "white", linewidth = 0.45) +
  annotate("rect", xmin = 0.47, xmax = 0.78, ymin = 0.255, ymax = 0.35,
           fill = "white", colour = pal$dark, linewidth = 0.45) +
  annotate("text", x = 0.055, y = 0.79, label = "Tier C  1,147", hjust = 0,
           family = font, fontface = "bold", size = 2.65) +
  annotate("text", x = 0.055, y = 0.70, label = "model-dependent sensitivity", hjust = 0,
           family = font, size = 2.15, colour = pal$mid) +
  annotate("text", x = 0.17, y = 0.64, label = "Tier B  683", hjust = 0,
           family = font, fontface = "bold", size = 2.65) +
  annotate("text", x = 0.17, y = 0.54, label = "preferred persistent set", hjust = 0,
           family = font, size = 2.15, colour = pal$dark) +
  annotate("text", x = 0.50, y = 0.49, label = "Tier A  248", family = font,
           fontface = "bold", size = 2.65, colour = "white") +
  annotate("text", x = 0.50, y = 0.42, label = "conservative observed", family = font,
           size = 2.05, colour = "white") +
  annotate("text", x = 0.625, y = 0.302, label = "162 stable single-copy", family = font,
           size = 2.15) +
  annotate("text", x = 0.02, y = 0.015,
           label = "Tier A is nested within Tier B, which is nested within Tier C.\nTier B is the primary downstream set.",
           hjust = 0, vjust = 0, family = font, size = 2.05, colour = pal$mid) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  labs(title = "Nested persistent-family evidence tiers") +
  theme_void(base_family = font) +
  theme(plot.title = element_text(face = "bold", size = 8.3, hjust = 0),
        plot.margin = margin(4, 5, 4, 5))

# Panel e ---------------------------------------------------------------------
e <- fread(file.path(src, "Figure2e_MCRII_accessory_modules_v02.tsv"))
setorder(e, display_order)
e[, y := rev(seq_len(.N))]
e[, tier_label := factor(tier_label, levels = c("Tier 1", "Tier 2"))]
e[, linked_shape := ifelse(repeated_MCRII_neighborhood_linkage, 23, 21)]
tier_cols <- c("Tier 1" = pal$teal, "Tier 2" = pal$orange)

p_e <- ggplot(e) +
  annotate("rect", xmin = -0.62, xmax = 1.16,
           ymin = min(e[tier_label == "Tier 2", y]) - 0.45,
           ymax = max(e[tier_label == "Tier 2", y]) + 0.45,
           fill = pal$orange, alpha = 0.06) +
  geom_hline(yintercept = e[display_order %in% c(4, 5, 6, 9), y - 0.5],
             colour = pal$pale, linewidth = 0.4) +
  geom_segment(aes(x = control_prevalence, xend = case_prevalence, y = y, yend = y,
                   colour = tier_label), linewidth = 0.72) +
  geom_point(aes(control_prevalence, y), shape = 21, size = 1.75,
             fill = "white", colour = pal$dark, stroke = 0.45) +
  geom_point(aes(case_prevalence, y, fill = tier_label, shape = linked_shape),
             size = 1.95, colour = "white", stroke = 0.4) +
  geom_text(aes(x = -0.60, y = y, label = module_label,
                fontface = ifelse(repeated_MCRII_neighborhood_linkage, "bold", "plain")),
            hjust = 0, size = 2.1, family = font, show.legend = FALSE) +
  geom_text(aes(x = 1.055, y = y, label = phylo_q_label), hjust = 0,
            size = 2.05, family = font, colour = pal$mid) +
  annotate("text", x = -0.60, y = -0.47,
           label = "* OG0002535 was within 20 kb of MCRII in all 8 family-positive clusters; other modules were distal/lineage-associated.",
           hjust = 0, size = 1.95, family = font, colour = pal$mid) +
  annotate("text", x = 1.055, y = max(e$y) + 0.72, label = "q_phylo", hjust = 0,
           size = 2.05, family = font, colour = pal$mid) +
  scale_colour_manual(values = tier_cols) +
  scale_fill_manual(values = tier_cols) +
  scale_shape_identity() +
  scale_x_continuous(limits = c(-0.62, 1.16), breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     labels = c("0", "25", "50", "75", "100"), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.75, max(e$y) + 1.05), expand = c(0, 0)) +
  labs(
    title = "MCRII-associated accessory candidate modules",
    subtitle = "17 MCRII+ versus 59 MCRI-only clusters; Tier 1: q_phylo < 0.10 plus matched support",
    x = "ANI-cluster prevalence (%)", y = NULL,
    colour = NULL, fill = NULL
  ) +
  theme_fig() +
  theme(
    axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
    legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal",
    legend.margin = margin(t = -5, b = -2),
    plot.subtitle = element_text(size = 6.1),
    plot.margin = margin(4, 5, 4, 5)
  ) +
  guides(colour = "none", fill = guide_legend(override.aes = list(shape = 21), nrow = 1))

# Layout and export -----------------------------------------------------------
top <- p_a + p_b + p_c + plot_layout(widths = c(1.24, 1.05, 1.08))
bottom <- p_d + p_e + plot_layout(widths = c(1.0, 2.25))
final <- top / bottom +
  plot_layout(heights = c(1.0, 1.12)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(family = font, face = "bold", size = 9),
      plot.tag.position = c(0, 1),
      plot.margin = margin(3, 3, 3, 3)
    )
  )

w <- 183 / 25.4
h <- 170 / 25.4
ggsave(file.path(out, "Figure2_pangenome_integration_v02.pdf"), final,
       width = w, height = h, units = "in", device = grDevices::cairo_pdf)
ggsave(file.path(out, "Figure2_pangenome_integration_v02.png"), final,
       width = w, height = h, units = "in", dpi = 600, bg = "white")
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(file.path(out, "Figure2_pangenome_integration_v02.svg"), final,
         width = w, height = h, units = "in", device = svglite::svglite)
}
message("[DONE] Figure 2 v02 rendered in: ", out)
