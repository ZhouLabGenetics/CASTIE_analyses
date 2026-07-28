#!/usr/bin/env Rscript

# ============================================================
# Fig 2f - additional eGenes recovered by context-dependent mapping.
# Stacked horizontal bar per cell type:
#   gray   = static map (Static total)
#   mauve  = context-dependent-only (Dynamic only)
# Gain label = Dynamic only / Static total.
# Harmonized with panel g: no bold, thin (0.6) frame, "context-dependent".
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
summary_dir <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript"
out_dir     <- file.path(summary_dir, "fancy_plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

category_file <- file.path(out_dir, "celltype_level_discovery_category_summary.tsv")
out_prefix    <- file.path(out_dir, "fig_2f_additional_egenes")

save_plot_both <- function(filename_base, plot, width, height, dpi = 600) {
  ggsave(file.path(out_dir, paste0(filename_base, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(out_dir, paste0(filename_base, ".png")), plot, width = width, height = height,
         dpi = dpi, bg = "white")
}

# ------------------------------------------------------------
# Colors (your palette; context-dependent accent kept)
# ------------------------------------------------------------
# single mauve family so the two segments harmonize (no blue/pink clash)
col_static <- "#E4D7E1"   # static map (pale mauve-gray)
col_ctx    <- "#A8527E"   # context-dependent only (deep mauve)

# labels and order matched to panel g (codes; nk_r on top, b_all at bottom)
cell_type_order  <- c("b_all", "t_all", "plasma", "mono", "dc", "nk", "nk_r")
cell_type_labels <- c(b_all = "b_all", t_all = "t_all", plasma = "plasma",
                      mono = "mono", dc = "dc", nk = "nk", nk_r = "nk_r")

# ------------------------------------------------------------
# Load + compute
# ------------------------------------------------------------
if (!file.exists(category_file)) stop("Missing file: ", category_file)

cat <- fread(category_file)

dat <- cat %>%
  filter(category %in% c("Static total", "Dynamic only")) %>%
  mutate(
    segment = recode(category,
                     "Static total" = "Static map",
                     "Dynamic only" = "Context-dependent only"),
    label   = cell_type_labels[cell_type]
  )

# per-cell-type totals + gain for the end label
gain <- dat %>%
  select(cell_type, category, n_egenes) %>%
  pivot_wider(names_from = category, values_from = n_egenes) %>%
  mutate(total = `Static total` + `Dynamic only`,
         gain_pct = 100 * `Dynamic only` / `Static total`,
         label = cell_type_labels[cell_type])

# factor order matched to panel g (nk_r on top, b_all at bottom)
lev <- cell_type_labels[cell_type_order]
dat$label  <- factor(dat$label,  levels = lev)
gain$label <- factor(gain$label, levels = lev)
dat$segment <- factor(dat$segment, levels = c("Static map", "Context-dependent only"))

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------
p <- ggplot(dat, aes(x = n_egenes, y = label, fill = segment)) +
  geom_col(position = position_stack(reverse = TRUE),
           color = "white", linewidth = 0.6, width = 0.72) +
  geom_text(data = gain,
            aes(x = total, y = label, label = sprintf("+%.1f%%", gain_pct)),
            inherit.aes = FALSE, hjust = -0.15, size = 3.3, color = col_ctx) +
  scale_fill_manual(values = c("Static map" = col_static,
                               "Context-dependent only" = col_ctx),
                    name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Additional eGenes recovered by context-dependent mapping",
    subtitle = "Gray baseline is the static map; colored extension is context-dependent-only discoveries",
    x = "Number of unique eGenes", y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, color = "black", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 10, color = "grey35", margin = margin(b = 8)),
    axis.text     = element_text(size = 11, color = "black"),
    axis.title.x  = element_text(size = 12, color = "black", margin = margin(t = 8)),
    axis.line     = element_line(color = "black", linewidth = 0.6),  # open frame: x + y axis only
    legend.position = "top",
    legend.text   = element_text(size = 10, color = "black"),
    legend.key.size = unit(0.45, "cm"),
    panel.border  = element_blank()
  )

save_plot_both("fig_2f_additional_egenes", p, width = 6.8, height = 6.3)

# ------------------------------------------------------------
# Companion panel (Option A): context-dependent-only GAIN per lineage.
# The stacked tips are invisible for small lineages (13-47 genes on a
# ~6,500-wide axis); here bar length = % gain over the static map, so
# every lineage shows a visible bar. Label = absolute context-dependent-
# only eGene count, so % and count are both on the page.
# ------------------------------------------------------------
p_pct <- ggplot(gain, aes(x = gain_pct, y = label)) +
  geom_col(fill = col_ctx, width = 0.72, alpha = 0.95) +
  geom_text(aes(label = sprintf("%d", `Dynamic only`)),
            hjust = -0.25, size = 3.1, color = "black") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = "Context-dependent-only gain per lineage",
    subtitle = "Numbers = context-dependent-only eGene count",
    x = "Gain over static map (%)", y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, color = "black", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 10, color = "grey35", margin = margin(b = 8)),
    axis.text     = element_text(size = 11, color = "black"),
    axis.title.x  = element_text(size = 12, color = "black", margin = margin(t = 8)),
    axis.line     = element_blank(),
    panel.border  = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

save_plot_both("fig_2f_gain_pct", p_pct, width = 4.8, height = 6.3)

# combined two-panel: absolute stacked (left) + % gain (right)
if (requireNamespace("patchwork", quietly = TRUE)) {
  suppressPackageStartupMessages(library(patchwork))
  combined <- p |
    (p_pct + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()))
  combined <- combined + plot_layout(widths = c(1.6, 1))
  save_plot_both("fig_2f_combined", combined, width = 11.2, height = 6.3)
  message("saved combined two-panel: fig_2f_combined.pdf/png")
} else {
  message("patchwork not installed -> standalone fig_2f_gain_pct saved; combine manually")
}

message("Done. Saved to: ", out_dir)
