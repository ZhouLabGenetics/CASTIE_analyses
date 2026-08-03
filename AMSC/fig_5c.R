#!/usr/bin/env Rscript
# AMSC UMAP: HUE = cell type, GRADIENT (shade) = condition (baseline -> stimulated).
suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
  ok_pw <- requireNamespace("patchwork", quietly = TRUE)
})

DIR <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/yi"
d <- fread(file.path(DIR, "metadata.all_CAST.csv"))
setnames(d, make.unique(names(d)))

# hue = cell type; within each, 4 shades = condition (Basal light -> Hypoxia dark)
celltype_cols <- list(
  `AMSCs quiescent`     = c("#D4C1DC","#B793BD","#8D5FA3","#744B7A"),  # purple
  `AMSCs proliferating` = c("#D6DEBA","#CAD961","#83B756","#5F9856"),  # green
  `SWAT cells`          = c("#C4E3CC","#CCE1DE","#95D1D7","#748EBB"),  # blue
  `Adipocytes`          = c("#CCA7AF","#CB7EA8","#C24A7A","#8E2F58")   # rose
)
ct_lv  <- names(celltype_cols)
ctx_lv <- c("Basal","Low Glucose","FFA","Hypoxia")   # gradient order: light -> dark

ctx_map <- c(basal="Basal", LowGlucose="Low Glucose", FFA="FFA", LongTermHypoxia="Hypoxia")
ct_map  <- c(AMSC_quiescent="AMSCs quiescent", AMSC_proliferating="AMSCs proliferating",
             `SWAT cells`="SWAT cells", `Adipogenic cells`="Adipocytes")
d[, ctx := factor(ctx_map[condition1], levels = ctx_lv)]
d[, ct  := factor(ct_map[annotation],  levels = ct_lv)]
d <- d[!is.na(ctx) & !is.na(ct)]

combo_col <- c()
for (ctn in ct_lv) for (j in seq_along(ctx_lv))
  combo_col[paste(ctn, ctx_lv[j], sep = "||")] <- celltype_cols[[ctn]][j]
d[, key := paste(ct, ctx, sep = "||")]

set.seed(1); d <- d[sample(.N)]

p_umap <- ggplot(d, aes(umaprpca_1, umaprpca_2, colour = key)) +
  geom_point(shape = 16, size = 0.12, alpha = 0.55) +
  scale_colour_manual(values = combo_col, guide = "none") +
  coord_equal() +
  labs(x = NULL, y = NULL,
       caption = sprintf("%s nuclei", format(nrow(d), big.mark = ","))) +
  theme_void(base_size = 12) +
  theme(plot.caption = element_text(hjust = 0.5, size = 11, colour = "black",
                                    margin = margin(t = 8)),
        plot.margin = margin(6, 6, 6, 6))

# legend: rows = cell type (hue), columns = condition (gradient light->dark)
leg <- data.table(expand.grid(ctx = ctx_lv, ct = ct_lv, stringsAsFactors = FALSE))
leg[, key := paste(ct, ctx, sep = "||")]
leg[, x := as.integer(factor(ctx, levels = ctx_lv))]
leg[, y := as.integer(factor(ct,  levels = rev(ct_lv)))]
p_leg <- ggplot(leg, aes(x, y, colour = key)) +
  geom_point(size = 6.2) +
  scale_colour_manual(values = combo_col, guide = "none") +
  scale_x_continuous(breaks = 1:4, labels = ctx_lv, position = "top",
                     limits = c(0.65, 4.35), expand = expansion(add = 0.065)) +
  scale_y_continuous(breaks = 1:4, labels = rev(ct_lv),
                     limits = c(0.65, 4.35), expand = expansion(add = 0.065)) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.title = element_blank(),
        aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.ticks.length = unit(0, "pt"),
        axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, colour = "black",
                                       size = 10, margin = margin(b = 0)),
        axis.text.y = element_text(colour = "black", size = 10, margin = margin(r = 0)),
        plot.margin = margin(2, 6, 0, 6))

if (ok_pw) {
  suppressPackageStartupMessages(library(patchwork))
  fig <- p_leg / p_umap + plot_layout(heights = c(0.65, 3))
  ggsave(file.path(DIR, "amsc_umap_bycelltype.png"), fig, width = 7.2, height = 8.45, dpi = 300, bg = "white")
  ggsave(file.path(DIR, "amsc_umap_bycelltype.pdf"), fig, width = 7.2, height = 8.45, bg = "white")
}
cat("done:", nrow(d), "cells plotted\n")
