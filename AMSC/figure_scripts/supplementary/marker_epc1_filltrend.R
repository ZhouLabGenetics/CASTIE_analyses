#!/usr/bin/env Rscript
# "Filled trend" ridge: height = MEAN expression per ePC1 bin (not cell density),
# each gene on its own baseline. Markers slope up toward high ePC1; DBI slopes
# down -> opposing filled shapes. Library-normalised.
#   Rscript marker_epc1_filltrend.R [GENE1 ...]   (default ADIPOQ LIPE PLIN1 DBI)
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(ggplot2); library(ggridges) })

args  <- commandArgs(trailingOnly = TRUE)
genes <- if (length(args)) args else c("ADIPOQ","LIPE","PLIN1","DBI")

DIR <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/yi"
RDS <- file.path(DIR, "AMSC_sc_village1+2+3+4_integration_RNA_subclustering_Adipogenic_20241224.rds")
obj <- readRDS(RDS)
try(DefaultAssay(obj) <- "RNA", silent = TRUE)
obj <- NormalizeData(obj, verbose = FALSE)

have <- intersect(genes, rownames(obj)); if (!length(have)) stop("no genes found")
epc1 <- Embeddings(obj[["pca"]])[, 1]
expr <- FetchData(obj, vars = have, layer = "data")
d <- data.table(ePC1 = as.numeric(epc1[rownames(expr)]))
for (g in have) d[[g]] <- as.numeric(expr[[g]])
d <- d[is.finite(ePC1)]
qq <- quantile(d$ePC1, c(.005,.995), na.rm=TRUE); d <- d[ePC1 >= qq[1] & ePC1 <= qq[2]]

NB <- 40
br <- unique(quantile(d$ePC1, seq(0,1,length.out=NB+1), na.rm=TRUE))
d[, bin := cut(ePC1, br, include.lowest=TRUE)]
long <- melt(d, id.vars = c("ePC1","bin"), measure.vars = have, variable.name="gene", value.name="expr")
tr <- long[, .(x = mean(ePC1), m = mean(expr)), by = .(gene, bin)]

# height = mean expression minus each gene's own minimum -> shows the SLOPE/shape
tr[, h := m - min(m), by = gene]
sc <- 0.92 / max(tr$h)                       # scale so tallest ridge ~ 0.92 of the row spacing
tr[, hh := h * sc]
tr[, base := match(gene, rev(have))]         # rev(have): have[1] top, last (DBI) bottom
setorder(tr, gene, x)

# markers = mauve family, DBI = contrasting gold
contrast_gene <- "DBI"; markers <- setdiff(have, contrast_gene)
pal <- setNames(rep(NA_character_, length(have)), have)
if (length(markers)) pal[markers] <- colorRampPalette(c("#7C2E56", "#C98BAE"))(length(markers))
if (contrast_gene %in% have) pal[contrast_gene] <- "#E0A536"
pal[is.na(pal)] <- "#4C8CC4"

p <- ggplot(tr, aes(x = x, y = base, height = hh, fill = gene, group = gene)) +
  geom_ridgeline(colour = "white", linewidth = 0.3, alpha = 0.92) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_y_continuous(breaks = seq_along(have), labels = rev(have), expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = "ePC1", y = NULL, title = "Mean expression along ePC1 (filled trend)") +
  theme_ridges(font_size = 11, grid = FALSE) +
  theme(axis.text = element_text(colour = "black"), plot.title = element_text(size = 12))

ggsave(file.path(DIR, "marker_epc1_filltrend.png"), p, width = 5.6, height = 3.8, dpi = 300, bg = "white")
ggsave(file.path(DIR, "marker_epc1_filltrend.pdf"), p, width = 5.6, height = 3.8, bg = "white")
cat("saved marker_epc1_filltrend.png/.pdf | genes:", paste(have, collapse=", "), "\n")
