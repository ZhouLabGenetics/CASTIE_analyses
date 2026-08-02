#!/usr/bin/env Rscript
# Fig 3f (replacement) — colocalizing loci by disease category, split into
# context-dependent-only (bucket 1+2) vs also static-findable (bucket 3).
# Shows the disease-resolved discovery gain from context-dependent mapping.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

COLOC <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/coloc"
OUT   <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/figures_scripts/fig_3f_discovery_by_disease"

# match Fig 3e donut inner-ring (dynamic vs static) colours
col_ctx    <- "#C989AE"   # context-dependent only (donut inner_dyn)
col_shared <- "#B4C3D9"   # also static-findable   (donut inner_sta)
lab_col    <- "#A8527E"   # darker mauve for the end labels (donut dyn_b1)
bar_alpha  <- 0.85        # a bit transparent

d   <- fread(file.path(COLOC, "static_coloc_classified.tsv"))
cat <- fread(file.path(COLOC, "trait_category_full.tsv"))          # gwas -> category

d[, cls := ifelse(bucket %in% c("1_not_eGene","2_main_no_coloc"),
                  "Context-dependent only", "Also static-findable")]
d <- merge(d, cat, by = "gwas", all.x = TRUE)
d[is.na(category) | category == "", category := "Other"]

tab <- d[, .N, by = .(category, cls)]
tot <- tab[, .(total = sum(N),
               ctx   = sum(N[cls == "Context-dependent only"])), by = category]
tot[, pct := round(100 * ctx / total)]
setorder(tot, total)                     # smallest -> largest (ggplot: bottom->top)
lev <- tot$category
tab[, category := factor(category, levels = lev)]
tot[, category := factor(category, levels = lev)]
tab[, cls := factor(cls, levels = c("Also static-findable","Context-dependent only"))]
print(tot[order(-total)])

p <- ggplot(tab, aes(N, category, fill = cls)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4, alpha = bar_alpha) +
  geom_text(data = tot, aes(x = total, y = category,
            label = sprintf("%d  (%d%%)", ctx, pct)), inherit.aes = FALSE,
            hjust = -0.12, size = 3.1, colour = lab_col) +
  scale_fill_manual(values = c("Context-dependent only" = col_ctx,
                               "Also static-findable" = col_shared),
                    breaks = c("Context-dependent only","Also static-findable"),
                    name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = "colocalizing loci", y = NULL,
       title = "Colocalizing loci by disease (context-dependent-only in mauve)") +
  theme_bw(base_size = 12) +
  theme(panel.border = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.title = element_text(colour = "black"),
        legend.position = "top", legend.text = element_text(size = 10),
        legend.key.size = unit(0.45, "cm"),
        plot.title = element_text(size = 12, colour = "black"))

ggsave(paste0(OUT, ".png"), p, width = 6.6, height = 4.6, dpi = 300, bg = "white")
ggsave(paste0(OUT, ".pdf"), p, width = 6.6, height = 4.6, bg = "white")
cat_out <- paste0(OUT, ".png"); cat("saved", cat_out, "\n")
