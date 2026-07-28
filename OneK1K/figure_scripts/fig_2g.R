#!/usr/bin/env Rscript

# ============================================================
# Fig 2g - context-dependent-only eGene heatmap with marginal bars.
# Standalone, directly runnable. Cell-cycle contexts merged:
#   S.Score, CellCycle.S     -> S
#   G2M.Score, CellCycle.G2M -> G2M
# No bold, thin (0.6) frame to match the other Fig 2 panels.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
summary_dir <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript"
out_dir     <- file.path(summary_dir, "fancy_plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

context_file <- file.path(out_dir, "context_level_dynamic_egene_summary.tsv")

save_plot_both <- function(filename_base, plot, width, height, dpi = 600) {
  ggsave(file.path(out_dir, paste0(filename_base, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(out_dir, paste0(filename_base, ".png")), plot, width = width, height = height,
         dpi = dpi, bg = "white")
}

# ------------------------------------------------------------
# Load
# ------------------------------------------------------------
if (!file.exists(context_file)) stop("Missing file: ", context_file)

context_summary <- fread(context_file) %>%
  mutate(context = as.character(context))
context_summary$context[context_summary$context == "cell_type"] <- "cell_type_context"

cell_type_order <- c("b_all", "t_all", "plasma", "mono", "dc", "nk", "nk_r")
context_summary$cell_type <- factor(context_summary$cell_type, levels = cell_type_order)

# ------------------------------------------------------------
# Plot 5. Heatmap with marginal bars
# ------------------------------------------------------------

# merge the two cell-cycle naming schemes
merge_map <- c("S.Score" = "S", "CellCycle.S" = "S",
               "G2M.Score" = "G2M", "CellCycle.G2M" = "G2M")

heat_dat <- context_summary %>%
  mutate(context = ifelse(context %in% names(merge_map), merge_map[context], context)) %>%
  group_by(cell_type, context) %>%
  summarise(n_dynamic_only = sum(n_dynamic_only, na.rm = TRUE), .groups = "drop")

# re-derive context order (by total) after the merge
heat_context_order <- heat_dat %>%
  group_by(context) %>%
  summarise(tot = sum(n_dynamic_only, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(tot)) %>%
  pull(context)

heat_dat <- heat_dat %>%
  mutate(context   = factor(context, levels = heat_context_order),
         cell_type = factor(cell_type, levels = cell_type_order))

context_totals <- heat_dat %>%
  group_by(context) %>%
  summarise(n_dynamic_only = sum(n_dynamic_only, na.rm = TRUE), .groups = "drop")

cell_totals <- heat_dat %>%
  group_by(cell_type) %>%
  summarise(n_dynamic_only = sum(n_dynamic_only, na.rm = TRUE), .groups = "drop")

p_top <- ggplot(context_totals, aes(x = context, y = n_dynamic_only)) +
  geom_col(fill = "#C6DBEC", color = NA) +
  theme_classic() +
  labs(x = NULL, y = "Total") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 9, color = "black"),
    axis.title.y = element_text(size = 10, color = "black"),
    panel.border = element_blank()
  )

p_heat <- ggplot(heat_dat, aes(x = context, y = cell_type, fill = n_dynamic_only)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = n_dynamic_only, color = n_dynamic_only > 150), size = 3, show.legend = FALSE) +
  scale_fill_gradient(low = "#EEEBF8", high = "#3C3489") +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
  labs(
    title = "Context-dependent-only eGene counts by cell type and context",
    x = "Context",
    y = "Cell type",
    fill = "Context-dependent only"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 17, color = "black"),
    axis.text.x = element_text(size = 10, color = "black", angle = 45, hjust = 1),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 10, color = "black"),
    axis.line    = element_line(color = "black", linewidth = 0.6),  # open frame: x + y axis only
    panel.border = element_blank()
  )

p_right <- ggplot(cell_totals, aes(x = n_dynamic_only, y = cell_type)) +
  geom_col(fill = "#5B4B9E", color = NA) +
  theme_classic() +
  labs(x = "Total", y = NULL) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    panel.border = element_blank()
  )

top_row       <- p_top + patchwork::plot_spacer() + patchwork::plot_layout(widths = c(4.2, 1.2))
bottom        <- p_heat + p_right + patchwork::plot_layout(widths = c(4.2, 1.2))
combined_heat <- top_row / bottom + patchwork::plot_layout(heights = c(1.2, 4))

save_plot_both("fancy5_heatmap_with_marginal_bars", combined_heat, 12, 8)

message("Done. Saved to: ", out_dir)
