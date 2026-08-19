#!/usr/bin/env Rscript

# Export the five Figure 2 ggplot objects as clean standalone publication panels.
# The version-locked renderer is sourced first so all data transformations,
# annotations, scales and styling remain identical to the final composite.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript export_figure2_standalone_v01.R <Figure2_v02_bundle_dir>")
}

base_dir <- normalizePath(args[[1]], mustWork = TRUE)
renderer <- file.path(base_dir, "scripts", "202_render_Figure2_pangenome_v02.R")
if (!file.exists(renderer)) {
  stop("Figure 2 renderer not found: ", renderer)
}

source(renderer, local = .GlobalEnv)

panel_dir <- file.path(base_dir, "outputs", "standalone_panels_v01")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

panels <- list(
  a = list(plot = p_a, width = 3.55, height = 3.45),
  b = list(plot = p_b, width = 3.55, height = 3.45),
  c = list(plot = p_c, width = 3.55, height = 3.45),
  d = list(plot = p_d, width = 3.70, height = 3.55),
  e = list(plot = p_e, width = 6.15, height = 3.55)
)

for (panel_id in names(panels)) {
  item <- panels[[panel_id]]
  tagged <- item$plot +
    ggplot2::labs(tag = panel_id) +
    ggplot2::theme(
      plot.tag = ggplot2::element_text(family = font, face = "bold", size = 9),
      plot.tag.position = c(0, 1),
      plot.margin = ggplot2::margin(7, 8, 7, 8)
    )
  stem <- file.path(panel_dir, sprintf("Figure2_panel_%s_v01", panel_id))
  ggplot2::ggsave(
    paste0(stem, ".png"), tagged,
    width = item$width, height = item$height, units = "in", dpi = 600, bg = "white"
  )
  ggplot2::ggsave(
    paste0(stem, ".pdf"), tagged,
    width = item$width, height = item$height, units = "in", device = grDevices::cairo_pdf
  )
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggplot2::ggsave(
      paste0(stem, ".svg"), tagged,
      width = item$width, height = item$height, units = "in", device = svglite::svglite
    )
  }
}

message("[DONE] Clean Figure 2 standalone panels exported to: ", panel_dir)
