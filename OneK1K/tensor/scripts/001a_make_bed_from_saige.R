#!/usr/bin/env Rscript
# 001_make_bed_from_saige.R
# Convert SAIGE-QTL-dynamic cell-level phenotype table to tensorQTL phenotype BED
# Aggregation options:
#   --agg mean      : donor mean of raw values (your current behavior)
#   --agg sum       : donor sum of raw values
#   --agg mean_cpm  : compute per-cell CPM then donor mean

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage:\n")
  cat("  Rscript 001_make_bed_from_saige.R <cell_pheno.tsv[.gz]> <causal_snp_per_gene.tsv[.gz]> <out.bed.gz> [--agg mean|sum|mean_cpm] [--libsize-col COL]\n")
  quit(status = 1)
}

cell_pheno_path <- args[1]
map_path        <- args[2]
out_bed_gz      <- args[3]

# defaults
agg <- "mean"
libsize_col <- ""

# parse optional flags
if (length(args) > 3) {
  i <- 4
  while (i <= length(args)) {
    if (args[i] == "--agg") {
      agg <- args[i + 1]
      i <- i + 2
      next
    }
    if (args[i] == "--libsize-col") {
      libsize_col <- args[i + 1]
      i <- i + 2
      next
    }
    stop("Unknown option: ", args[i])
  }
}

if (!agg %in% c("mean", "sum", "mean_cpm")) {
  stop("--agg must be one of: mean, sum, mean_cpm")
}

# -----------------------
# 0) Read inputs
# -----------------------
dt <- fread(cell_pheno_path)

if (!all(c("barcode", "individual.x") %in% names(dt))) {
  stop("Input cell phenotype must contain columns: barcode, individual.x")
}

m <- fread(map_path)
need <- c("gene", "chr", "bp")
miss <- setdiff(need, names(m))
if (length(miss) > 0) stop("Mapping file missing columns: ", paste(miss, collapse = ", "))

# -----------------------
# 1) Define covariates to drop
# -----------------------
covar_cols <- c(
  "individual.y", "age", "sex", "pseudotime", "S.Score", "G2M.Score", "log_cell_read_counts",
  "pc1", "pc2", "pc3", "pc4", "pc5", "pc6", "pf1", "pf2", "const1"
)

# -----------------------
# 2) Define gene columns safely
# -----------------------
gene_cols <- intersect(
  m$gene,
  setdiff(names(dt), c("barcode", "individual.x", covar_cols))
)

if (length(gene_cols) == 0) {
  stop("No gene columns found after filtering. Check that mapping file 'gene' values match dt column names.")
}

cat("Cells:", nrow(dt), "\n")
cat("Donors (unique individual.x):", uniqueN(dt$individual.x), "\n")
cat("Genes kept:", length(gene_cols), "\n")
cat("Aggregation:", agg, "\n")

# -----------------------
# 3) Coerce gene columns to numeric
# -----------------------
for (g in gene_cols) {
  set(dt, j = g, value = suppressWarnings(as.numeric(dt[[g]])))
}

# -----------------------
# 4) Aggregation
# -----------------------
if (agg %in% c("mean", "sum")) {
  fun <- if (agg == "mean") mean else sum
  pb <- dt[, lapply(.SD, fun, na.rm = TRUE), by = individual.x, .SDcols = gene_cols]

} else if (agg == "mean_cpm") {

  # determine library size per cell
  # priority:
  #   1) --libsize-col provided
  #   2) log_cell_read_counts if present -> exp(log_cell_read_counts)
  # otherwise stop (to avoid silently doing the wrong thing)
  if (nzchar(libsize_col)) {
    if (!libsize_col %in% names(dt)) stop("--libsize-col '", libsize_col, "' not found in dt")
    libsize <- suppressWarnings(as.numeric(dt[[libsize_col]]))
  } else if ("log_cell_read_counts" %in% names(dt)) {
    libsize <- exp(suppressWarnings(as.numeric(dt[["log_cell_read_counts"]])))
  } else {
    stop("For --agg mean_cpm, need either --libsize-col COL or a 'log_cell_read_counts' column.")
  }

  if (any(!is.finite(libsize)) || any(libsize <= 0, na.rm = TRUE)) {
    stop("Library size contains non-finite or non-positive values. Check libsize source.")
  }

  # compute CPM for each gene column, in-place (memory friendly-ish)
  # CPM = counts / libsize * 1e6
  for (g in gene_cols) {
    x <- dt[[g]]
    dt[[g]] <- (x / libsize) * 1e6
  }

  pb <- dt[, lapply(.SD, mean, na.rm = TRUE), by = individual.x, .SDcols = gene_cols]
}

donors <- pb[["individual.x"]]
expr_mat <- as.matrix(pb[, ..gene_cols])
rownames(expr_mat) <- donors

# -----------------------
# 5) Build BED: coords come from causal SNP chr/bp, phenotype_id = gene
# -----------------------
m2 <- m[gene %in% gene_cols, .(gene, chr, bp)]
setkey(m2, gene)
m2 <- unique(m2, by = "gene")

gene_order <- m2$gene

bed <- data.table(
  `#chr` = as.character(m2$chr),
  start = as.integer(m2$bp - 1L),
  end   = as.integer(m2$bp),
  phenotype_id = gene_order
)

expr_gene_by_donor <- t(expr_mat[, gene_order, drop = FALSE])
colnames(expr_gene_by_donor) <- donors

bed <- cbind(bed, as.data.table(expr_gene_by_donor))

# -----------------------
# 6) Write gzipped BED
# -----------------------
fwrite(bed, file = out_bed_gz, sep = "\t", quote = FALSE, compress = "gzip")

cat("Wrote:", out_bed_gz, "\n")
cat("Rows (phenotypes/genes):", nrow(bed), "\n")
cat("Donors (samples):", length(donors), "\n")
