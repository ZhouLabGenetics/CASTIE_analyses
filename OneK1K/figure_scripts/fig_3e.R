#!/usr/bin/env Rscript
# Fig 3d — two-ring donut of the dynamic-only colocalization partition.
# Inner ring: dynamic-only vs static-findable. Outer ring: the 4 buckets.
# Data-driven from static_coloc_classified.tsv (bucket column).
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

args  <- commandArgs(trailingOnly = TRUE)
INPUT <- if (length(args) >= 1) args[1] else "/Users/liuyijia/Desktop/static_coloc_classified.tsv"
OUT   <- if (length(args) >= 2) args[2] else "/Users/liuyijia/Desktop/fig3d_dynamic_only_donut"

d   <- fread(INPUT)
tot <- nrow(d)
b   <- d[, .N, by = bucket]
gn  <- function(x) { v <- b[bucket == x, N]; if (length(v)) v else 0 }
n1  <- gn("1_not_eGene"); n2 <- gn("2_main_no_coloc")
n3b <- gn("3b_static_diff_variant"); n3a <- gn("3a_static_same_variant")
dyn <- n1 + n2

lab <- c(sprintf("Not a static eGene: %d (%d%%)",       n1,  round(100*n1/tot)),
         sprintf("Static eQTL, no coloc: %d (%d%%)",    n2,  round(100*n2/tot)),
         sprintf("Static coloc, different variant: %d", n3b),
         sprintf("Static coloc, same variant: %d",      n3a))
# user palette: dynamic-only = mauve family, static = blue-gray family
# two clearly distinct shades per family for legibility
dyn_b1 <- "#A8527E"   # darker mauve     -> Not an eGene (106)
dyn_b2 <- "#E0B3CE"   # lighter mauve    -> Main eQTL, no coloc (91)
sta_b1 <- "#8CA3C4"   # darker blue-gray -> Static, different variant (41)
sta_b2 <- "#D7E0EA"   # light blue-gray  -> Static, same variant (32)
inner_dyn <- "#C989AE"; inner_sta <- "#B4C3D9"   # mid tones for inner ring
cols <- c(dyn_b1, dyn_b2, sta_b1, sta_b2); names(cols) <- lab

inner <- data.table(xmin = 2, xmax = 3,
                    ymin = c(0, dyn), ymax = c(dyn, tot),
                    fill = c(inner_dyn, inner_sta))
outer <- data.table(xmin = 3.05, xmax = 4.2,
                    ymin = c(0, n1, dyn, dyn + n3b),
                    ymax = c(n1, dyn, dyn + n3b, tot),
                    grp  = factor(lab, levels = lab))

p <- ggplot() +
  geom_rect(data = inner, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = inner$fill, color = "white", linewidth = 0.8) +
  geom_rect(data = outer, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = grp),
            color = "white", linewidth = 0.8) +
  scale_fill_manual(values = cols, name = sprintf("%d colocalizing loci", tot)) +
  coord_polar(theta = "y") + xlim(0, 4.3) +
  annotate("text", x = 0, y = 0, label = sprintf("%d%%", round(100*dyn/tot)),
           size = 13, color = dyn_b1, fontface = "bold") +
  annotate("text", x = 1.05, y = 0, label = "context-dependent\nonly", size = 3.4,
           color = "#5F5E5A", lineheight = 0.9) +
  theme_void(base_size = 12) +
  theme(legend.position = "right", legend.title = element_text(size = 11),
        legend.text = element_text(size = 10))

ggsave(paste0(OUT, ".pdf"), p, width = 8, height = 5, bg = "white")
ggsave(paste0(OUT, ".png"), p, width = 8, height = 5, dpi = 300, bg = "white")
cat(sprintf("Saved %s.pdf/.png  | dynamic-only %d/%d (%d%%) | buckets: 1=%d 2=%d 3b=%d 3a=%d\n",
            OUT, dyn, tot, round(100*dyn/tot), n1, n2, n3b, n3a))
