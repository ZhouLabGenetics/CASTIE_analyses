#!/usr/bin/env Rscript

# =============================================================================
# umap.R
#
# Usage:
#   Rscript umap.R CD4.Naive
#   Rscript umap.R CD4.CM
#   Rscript umap.R Cytotoxic
#
# Input:
#   /humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/phenofile/0430/t_all.tsv
#
# Required columns:
#   UMAP1, UMAP2, and one context column
#
# Output:
#   umap_<context>.pdf
#   umap_<context>.png
#
# Designed for ~900,000 cells:
#   - reads only UMAP1, UMAP2, and selected context
#   - rasterizes points with ggrastr
#   - draws high-score cells last
#   - clips color scale at 1st/99th percentile
#   - keeps original title/subtitle/sidebar style
#   - uses smaller/clearer dots
# =============================================================================

# -----------------------------------------------------------------------------
# Library path and temp/cache setup
# -----------------------------------------------------------------------------
.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))

Sys.setenv(
  TMPDIR = "/humgen/atgu1/fin/cliu/tmp",
  XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp"
)

if (!dir.exists(Sys.getenv("TMPDIR"))) {
  dir.create(Sys.getenv("TMPDIR"), recursive = TRUE)
}

if (!dir.exists("/humgen/atgu1/fin/cliu/Rlibs")) {
  dir.create("/humgen/atgu1/fin/cliu/Rlibs", recursive = TRUE)
}

# -----------------------------------------------------------------------------
# Install missing packages
# -----------------------------------------------------------------------------
required_pkgs <- c(
  "data.table",
  "ggplot2",
  "ggrastr"
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing missing package: ", pkg)
    install.packages(
      pkg,
      lib = "/humgen/atgu1/fin/cliu/Rlibs",
      repos = "https://cloud.r-project.org"
    )
  }
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrastr)
  library(grid)
})

# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript umap.R <context>\nExample: Rscript umap.R CD4.Naive")
}

context <- args[1]

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
phenofile <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/phenofile/0430/t_all.tsv"

out_prefix <- paste0("umap_", gsub("[^A-Za-z0-9]+", "_", context))

out_pdf <- paste0(out_prefix, ".pdf")
out_png <- paste0(out_prefix, ".png")

# -----------------------------------------------------------------------------
# Context groups and colors
# -----------------------------------------------------------------------------
t_group_colors <- c(
  "Demographic"             = "#91BBDD",
  "Cell cycle"              = "#D8CDEA",
  "CD4 state"               = "#8FA4D8",
  "CD4 helper state"        = "#B3A6D8",
  "CD8 state"               = "#B085B8",
  "Innate-like/cytotoxic T" = "#C0D5E8"
)

context_group <- c(
  "CellCycle.S"   = "Cell cycle",
  "CellCycle.G2M" = "Cell cycle",
  
  "CD4.Naive" = "CD4 state",
  "CD4.CM"    = "CD4 state",
  
  "Th1.Like"        = "CD4 helper state",
  "Th2.Resting"     = "CD4 helper state",
  "Th2.Activated"   = "CD4 helper state",
  "Th17.Activated"  = "CD4 helper state",
  "Th22"            = "CD4 helper state",
  "Tfh.1"           = "CD4 helper state",
  "Tfh.2"           = "CD4 helper state",
  "Tph"             = "CD4 helper state",
  
  "CD8.EM"  = "CD8 state",
  "CD8.Trm" = "CD8 state",
  "TEMRA"   = "CD8 state",
  
  "MAIT"       = "Innate-like/cytotoxic T",
  "Cytotoxic"  = "Innate-like/cytotoxic T",
  "Exhaustion" = "Innate-like/cytotoxic T"
)

all_contexts <- names(context_group)

if (!context %in% all_contexts) {
  stop(
    "Context not recognized: ", context, "\n\nAvailable contexts:\n",
    paste(all_contexts, collapse = ", ")
  )
}

group <- context_group[[context]]
group_color <- t_group_colors[[group]]

# -----------------------------------------------------------------------------
# Dot tuning only
# -----------------------------------------------------------------------------
# Keep title/subtitle/sidebar/theme the same.
# Only make dots smaller and clearer.
bg_point_size  <- 0.025
bg_point_alpha <- 0.10

fg_point_size  <- 0.025
fg_point_alpha <- 0.35

raster_dpi <- 1000
plot_dpi   <- 1000

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------
darken_color <- function(color, factor = 0.65) {
  rgb_mat <- grDevices::col2rgb(color)
  rgb_vec <- as.numeric(rgb_mat[, 1])
  
  rgb_vec <- pmax(0, pmin(255, rgb_vec * factor))
  
  grDevices::rgb(
    red   = rgb_vec[1] / 255,
    green = rgb_vec[2] / 255,
    blue  = rgb_vec[3] / 255
  )
}

make_context_palette <- function(group_color) {
  colorRampPalette(c(
    "#F2F2F2",
    "#D9D9D9",
    group_color,
    darken_color(group_color, 0.60)
  ))(256)
}

clean_title <- function(x) {
  gsub("\\.", "-", x)
}

# -----------------------------------------------------------------------------
# Read only needed columns
# -----------------------------------------------------------------------------
message("Reading: ", phenofile)
message("Context: ", context)

needed_cols <- c("UMAP1", "UMAP2", context)

df <- fread(
  phenofile,
  select = needed_cols,
  showProgress = TRUE
)

setnames(df, context, "score")

df[, UMAP1 := as.numeric(UMAP1)]
df[, UMAP2 := as.numeric(UMAP2)]
df[, score := as.numeric(score)]

df <- df[
  is.finite(UMAP1) &
    is.finite(UMAP2) &
    is.finite(score)
]

message("Cells used: ", format(nrow(df), big.mark = ","))

# -----------------------------------------------------------------------------
# Clip color scale for clearer visualization
# -----------------------------------------------------------------------------
q_low  <- as.numeric(quantile(df$score, 0.01, na.rm = TRUE))
q_high <- as.numeric(quantile(df$score, 0.99, na.rm = TRUE))

# For non-negative scores, keep lower limit at zero.
if (all(df$score >= 0, na.rm = TRUE)) {
  q_low <- 0
}

if (!is.finite(q_low) || !is.finite(q_high) || q_low == q_high) {
  q_low <- min(df$score, na.rm = TRUE)
  q_high <- max(df$score, na.rm = TRUE)
}

message("Color scale limits: ", signif(q_low, 4), " to ", signif(q_high, 4))

df[, score_plot := pmin(pmax(score, q_low), q_high)]

# Draw low-score cells first and high-score cells last.
setorder(df, score_plot)

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
p <- ggplot(df, aes(x = UMAP1, y = UMAP2)) +
  
  # Faint gray background layer.
  # This gives the transparent / airy shape without changing the original style.
  ggrastr::geom_point_rast(
    color = "#D9D9D9",
    size = bg_point_size,
    alpha = bg_point_alpha,
    raster.dpi = raster_dpi
  ) +
  
  # Colored score layer.
  ggrastr::geom_point_rast(
    aes(color = score_plot),
    size = fg_point_size,
    alpha = fg_point_alpha,
    raster.dpi = raster_dpi
  ) +
  
  scale_color_gradientn(
    colors = make_context_palette(group_color),
    limits = c(q_low, q_high),
    name = NULL
  ) +
  coord_equal() +
  labs(
    title = clean_title(context),
    subtitle = group,
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 16,
      face = "bold",
      color = darken_color(group_color, 0.55)
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 12,
      color = "gray35"
    ),
    axis.title = element_text(
      size = 12,
      color = "black"
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    legend.position = "right",
    legend.key.height = unit(0.55, "cm"),
    legend.key.width = unit(0.22, "cm"),
    legend.text = element_text(size = 9),
    plot.margin = margin(6, 6, 6, 6)
  )

# -----------------------------------------------------------------------------
# Save
# -----------------------------------------------------------------------------
ggsave(
  filename = out_pdf,
  plot = p,
  width = 4.2,
  height = 4.0,
  device = cairo_pdf
)

ggsave(
  filename = out_png,
  plot = p,
  width = 4.2,
  height = 4.0,
  dpi = plot_dpi
)

message("Wrote: ", out_pdf)
message("Wrote: ", out_png)