#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})

quantile_gaussianize <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  out <- rep(NA_real_, length(x))
  if (sum(ok) == 0L) return(out)
  
  r <- rank(-x[ok], ties.method = "average")
  p <- r / (sum(ok) + 1)
  out[ok] <- qnorm(1 - p)
  out
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  cat(
    "Usage:\n",
    "  Rscript 001_make_y_per_gene_reordered_txt.R <df_file> <barcode_col> <cell_order_file> <outdir> <gene1> [gene2 ...]\n",
    sep = ""
  )
  quit(status = 1)
}

infile          <- args[1]
barcode_col     <- args[2]
cell_order_file <- args[3]
outdir          <- args[4]
genes           <- args[5:length(args)]

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

df <- fread(infile)

if (!(barcode_col %in% names(df))) {
  stop("Barcode column not found in df: ", barcode_col)
}

missing_genes <- setdiff(genes, names(df))
if (length(missing_genes) > 0) {
  warning("Missing gene columns in phenotype file: ", paste(head(missing_genes, 20), collapse = ", "))
  genes <- intersect(genes, names(df))
}

cell_order <- fread(cell_order_file, header = FALSE)
if (ncol(cell_order) < 1) stop("cell_order_file must have at least one column")
setnames(cell_order, 1, "barcode")
cell_order[, barcode := as.character(barcode)]

df[, (barcode_col) := as.character(get(barcode_col))]

df <- merge(
  cell_order,
  df,
  by.x = "barcode",
  by.y = barcode_col,
  all.x = TRUE,
  sort = FALSE
)

if (nrow(df) != nrow(cell_order)) {
  stop("Row mismatch after merge with cell order")
}

for (g in genes) {
  y <- quantile_gaussianize(df[[g]])
  
  out <- file.path(outdir, paste0("y_", g, ".reordered.txt"))
  fwrite(
    data.table(y = y),
    file = out,
    sep = "\t",
    quote = FALSE,
    col.names = FALSE
  )
  message("[OK] wrote ", out)
}