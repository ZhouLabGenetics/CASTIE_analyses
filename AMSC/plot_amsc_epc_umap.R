#!/usr/bin/env Rscript
# UMAP (umaprpca) of adipogenic AMSCs colored by expression PC1 / PC2 (CAST context axes).
suppressPackageStartupMessages({
  library(ggplot2); library(data.table)
  requireNamespace("SeuratObject", quietly = TRUE) || requireNamespace("Seurat", quietly = TRUE)
})

DIR  <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/yi"
RDS  <- file.path(DIR, "AMSC_sc_village1+2+3+4_integration_RNA_subclustering_Adipogenic_20241224.rds")

obj <- readRDS(RDS)
cat("class:", paste(class(obj), collapse=","), "\n")
cat("reductions:", paste(names(obj@reductions), collapse=", "), "\n")
cat("n meta cols:", ncol(obj@meta.data), "| some:",
    paste(grep("PC|pc", colnames(obj@meta.data), value=TRUE)[1:min(8,sum(grepl('PC|pc',colnames(obj@meta.data))))], collapse=", "), "\n")

# ---- UMAP embedding ----
umn <- grep("umaprpca", names(obj@reductions), value=TRUE, ignore.case=TRUE)[1]
if (is.na(umn)) umn <- grep("umap", names(obj@reductions), value=TRUE, ignore.case=TRUE)[1]
um  <- obj@reductions[[umn]]@cell.embeddings
cat("umap reduction:", umn, "| cols:", paste(colnames(um), collapse=", "), "\n")

# ---- expression PCs: prefer meta PC_1/PC_2 (what CAST used); else pca reduction ----
md <- obj@meta.data
if (all(c("PC_1","PC_2") %in% colnames(md))) {
  pc1 <- md$PC_1; pc2 <- md$PC_2; src <- "meta PC_1/PC_2"
} else {
  pcn <- grep("^pca$|rpca", names(obj@reductions), value=TRUE, ignore.case=TRUE)[1]
  pce <- obj@reductions[[pcn]]@cell.embeddings; pc1 <- pce[,1]; pc2 <- pce[,2]
  src <- paste0(pcn, " [,1:2]")
}
cat("ePC source:", src, "\n")

df <- data.table(u1 = um[,1], u2 = um[,2], PC_1 = as.numeric(pc1), PC_2 = as.numeric(pc2))
set.seed(1); df <- df[sample(.N)]

mk <- function(col, lab) {
  lim <- as.numeric(quantile(abs(df[[col]]), 0.98, na.rm = TRUE))   # symmetric, clip outliers
  ggplot(df, aes(u1, u2, colour = .data[[col]])) +
    geom_point(size = 0.25, alpha = 0.6, shape = 16) +
    scale_colour_gradient2(low = "#4C8CC4", mid = "grey92", high = "#A8527E",
                           midpoint = 0, limits = c(-lim, lim),
                           oob = scales::squish, name = lab) +
    coord_equal() +
    labs(x = "UMAP 1", y = "UMAP 2", title = lab) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(size = 12, hjust = 0.5),
          legend.position = "right", legend.key.width = unit(0.3, "cm"))
}

p1 <- mk("PC_1", "Expression PC1"); p2 <- mk("PC_2", "Expression PC2")

# individual panels
ggsave(file.path(DIR, "amsc_adipogenic_ePC1_umap.png"), p1, width = 5.4, height = 4.6, dpi = 300, bg = "white")
ggsave(file.path(DIR, "amsc_adipogenic_ePC1_umap.pdf"), p1, width = 5.4, height = 4.6, bg = "white")
ggsave(file.path(DIR, "amsc_adipogenic_ePC2_umap.png"), p2, width = 5.4, height = 4.6, dpi = 300, bg = "white")
ggsave(file.path(DIR, "amsc_adipogenic_ePC2_umap.pdf"), p2, width = 5.4, height = 4.6, bg = "white")

# combined
if (requireNamespace("patchwork", quietly = TRUE)) {
  suppressPackageStartupMessages(library(patchwork))
  fig <- p1 | p2
  ggsave(file.path(DIR, "amsc_adipogenic_ePC_umap.png"), fig, width = 10, height = 4.6, dpi = 300, bg = "white")
  ggsave(file.path(DIR, "amsc_adipogenic_ePC_umap.pdf"), fig, width = 10, height = 4.6, bg = "white")
}

# export the embedding + ePCs (barcodes included) so no reload needed
export <- data.table(barcode = rownames(um), umaprpca_1 = um[,1], umaprpca_2 = um[,2],
                     PC_1 = as.numeric(pc1), PC_2 = as.numeric(pc2))
fwrite(export, file.path(DIR, "amsc_adipogenic_umap_ePC_coords.tsv.gz"), sep = "\t")
cat("done:", nrow(df), "cells | wrote coords tsv.gz + individual panels\n")
