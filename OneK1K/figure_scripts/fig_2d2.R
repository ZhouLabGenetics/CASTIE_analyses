#!/usr/bin/env Rscript

# =============================================================================
# Fig 2d - B-cell subtypes separate continuously along pseudotime (ridgeline)
#
# Ridgeline densities of naive and memory B cells over the CONTINUOUS pseudotime
# axis. Shares theme_fig2_ridge() and ridge aesthetics with fig_2e.R.
#
# Input:  .../saige-dynamic/phenofile/0430/b_all_0417.tsv
# Required columns: cell_type, pseudotime
# =============================================================================

.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggridges)
  library(scales)
  library(grid)
})


# =============================================================================
# User settings
# =============================================================================

input_file <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/phenofile/0430/b_all_0417.tsv"
)

out_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.5.7_results/manuscript/plots"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_prefix <- file.path(out_dir, "fig_2d_bcell_pseudotime_ridge")

cell_type_col  <- "cell_type"
pseudotime_col <- "pseudotime"

fill_alpha  <- 0.9
show_median <- TRUE
show_title  <- TRUE
x_window    <- c(0.02, 0.17)        # NULL for auto

# canvas (single panel; same short height as fig_2e)
fig_w <- 4.8
fig_h <- 4.4

cell_type_colors <- c(
  "Naive B cells"  = "#6F69B0",
  "Memory B cells" = "#73BED8"
)


# =============================================================================
# Shared ridge theme  (IDENTICAL copy lives in fig_2e.R)
# =============================================================================

theme_fig2_ridge <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.grid.major.x = element_line(color = "grey88", linewidth = 0.3),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.title.x       = element_text(size = base_size, color = "black",
                                        margin = margin(t = 8)),
      axis.title.y       = element_text(size = base_size, color = "black",
                                        margin = margin(r = 8)),
      axis.text          = element_text(size = base_size - 2, color = "black"),
      axis.ticks         = element_line(color = "black", linewidth = 0.45),
      strip.background   = element_blank(),
      strip.text         = element_text(size = base_size, color = "black"),
      legend.position    = "none",
      plot.title         = element_text(size = base_size + 1, color = "black",
                                        margin = margin(b = 4)),
      plot.subtitle      = element_text(size = base_size - 3, color = "gray35",
                                        margin = margin(b = 10)),
      plot.margin        = margin(t = 8, r = 12, b = 8, l = 10)
    )
}


# =============================================================================
# Read + clean
# =============================================================================

if (!file.exists(input_file)) stop("Input file does not exist:\n", input_file)

df <- fread(input_file, select = c(cell_type_col, pseudotime_col),
            showProgress = TRUE)
setnames(df, c(cell_type_col, pseudotime_col), c("cell_type", "pseudotime"))

df <- df %>%
  mutate(
    cell_type  = tolower(trimws(as.character(cell_type))),
    pseudotime = suppressWarnings(as.numeric(pseudotime))
  ) %>%
  filter(cell_type %in% c("naive", "memory"), is.finite(pseudotime)) %>%
  mutate(
    cell_type = factor(cell_type,
                       levels = c("naive", "memory"),
                       labels = c("Naive B cells", "Memory B cells"))
  )

if (nrow(df) == 0) stop("No valid naive/memory B cells with finite pseudotime.")

med <- df %>%
  group_by(cell_type) %>%
  summarise(med_pt = median(pseudotime), n = n(), .groups = "drop")
message("\nCell counts and median pseudotime:"); print(med)


# =============================================================================
# Plot
# =============================================================================

ridge_args <- list(
  scale          = 0.95,
  alpha          = fill_alpha,
  color          = "black",
  linewidth      = 0.4,
  rel_min_height = 0.005
)
if (show_median) {
  ridge_args <- c(ridge_args, list(
    quantile_lines = TRUE, quantiles = 2,
    vline_color = "grey25", vline_linetype = "dashed", vline_size = 0.4
  ))
}

# in-plot labels (placed in the empty left region, just above each baseline)
lab_x  <- if (!is.null(x_window)) x_window[1] + 0.004 else min(df$pseudotime)
lab_df <- data.frame(
  cell_type = factor(c("Naive B cells", "Memory B cells"),
                     levels = levels(df$cell_type)),
  x = lab_x
)

p <- ggplot(df, aes(x = pseudotime, y = cell_type, fill = cell_type)) +
  do.call(geom_density_ridges, ridge_args) +
  geom_text(data = lab_df,
            aes(x = x, y = cell_type, label = cell_type, color = cell_type),
            hjust = 0, vjust = -0.4, nudge_y = 0.08, size = 4, fontface = "bold") +
  scale_fill_manual(values = cell_type_colors, drop = FALSE, name = NULL) +
  scale_color_manual(values = cell_type_colors, drop = FALSE, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.05, 0.55))) +
  { if (!is.null(x_window)) coord_cartesian(xlim = x_window) else NULL } +
  labs(
    title = if (show_title) "B-cell subtypes separate continuously along pseudotime" else NULL,
    subtitle = if (show_title)
      "Naive B cells occupy early pseudotime; memory B cells shift later" else NULL,
    x = "Pseudotime",
    y = NULL
  ) +
  theme_fig2_ridge(base_size = 13) +
  # drop the wide left-side subtype labels; subtypes named in-plot instead
  theme(
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  )


# =============================================================================
# Save
# =============================================================================

ggsave(paste0(out_prefix, ".pdf"), p, width = fig_w, height = fig_h,
       device = cairo_pdf, bg = "white")
ggsave(paste0(out_prefix, ".png"), p, width = fig_w, height = fig_h,
       dpi = 600, bg = "white")

print(p)
message("\nSaved:\n  ", out_prefix, ".pdf / .png")
