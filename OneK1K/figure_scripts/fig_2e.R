#!/usr/bin/env Rscript

# =============================================================================
# Fig 2e - Cell-cycle phase scores (ridgeline), harmonized with Fig 2d.
#
# For each assigned phase (G1, G2M, S), the distribution of the S and G2M
# scores. Validates the phase calls. Faceted S score | G2M score.
# Shares theme_fig2_ridge() and ridge aesthetics with fig_2d.R.
#
# Input columns: barcode, S.Score, G2M.Score, Phase
# =============================================================================

.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggridges)
  library(grid)
})


# =============================================================================
# User settings
# =============================================================================

input_file <- "b_all_cellcycle_scores_umap_pcs.tsv"

out_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.5.7_results/manuscript/plots"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_prefix <- file.path(out_dir, "fig_2e_cellcycle_ridge")

fill_alpha  <- 0.9
show_median <- TRUE                 # dashed median inside each ridge
x_limits    <- c(-0.08, 0.12)
x_breaks    <- seq(-0.08, 0.12, by = 0.04)

# canvas (mimic old combined ridge: wide + short)
fig_w <- 10.5
fig_h <- 4.4

phase_colors <- c(
  "G1"  = "#F3E3A1",
  "G2M" = "#F1CFA6",
  "S"   = "#E0A39A"
)


# =============================================================================
# Shared ridge theme  (IDENTICAL copy lives in fig_2d.R) -- nothing bold except
# nothing; axis + strip titles plain, harmonized fonts, fixed border width.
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
# Load + reshape
# =============================================================================

if (!file.exists(input_file)) stop("Missing input file: ", input_file)

df <- fread(input_file)
req <- c("barcode", "S.Score", "G2M.Score", "Phase")
miss <- setdiff(req, names(df))
if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))

df <- df[!is.na(S.Score) & !is.na(G2M.Score) & !is.na(Phase)]

long <- melt(
  df,
  id.vars       = c("barcode", "Phase"),
  measure.vars  = c("S.Score", "G2M.Score"),
  variable.name = "Score_type",
  value.name    = "Score"
)
long[, Score_type := fifelse(Score_type == "S.Score", "S score", "G2M score")]
long[, Score_type := factor(Score_type, levels = c("S score", "G2M score"))]
long[, Phase := factor(Phase, levels = c("G1", "G2M", "S"))]   # G1 bottom

message("\nPhase counts:"); print(table(df$Phase))


# =============================================================================
# Plot
# =============================================================================

ridge_args <- list(
  scale          = 0.95,           # shorter ridges -> wide/short like the old plot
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

p <- ggplot(long, aes(x = Score, y = Phase, fill = Phase)) +
  do.call(geom_density_ridges, ridge_args) +
  facet_wrap(~ Score_type, nrow = 1) +
  scale_fill_manual(values = phase_colors, drop = FALSE) +
  scale_y_discrete(expand = expansion(add = c(0.05, 0.55))) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks) +
  labs(x = "Score", y = "Phase") +
  theme_fig2_ridge(base_size = 13)


# =============================================================================
# Save
# =============================================================================

ggsave(paste0(out_prefix, ".pdf"), p, width = fig_w, height = fig_h,
       device = cairo_pdf, bg = "white")
ggsave(paste0(out_prefix, ".png"), p, width = fig_w, height = fig_h,
       dpi = 600, bg = "white")

print(p)
message("\nSaved:\n  ", out_prefix, ".pdf / .png")
