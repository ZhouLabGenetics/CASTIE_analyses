#!/usr/bin/env Rscript
# make_tensorqtl_bed_from_saige_cells.R
# Convert SAIGE-QTL-dynamic cell-level phenotype table to tensorQTL phenotype BED (pseudobulk mean per donor),
# using causal SNP chr/bp as phenotype coordinates so cis mapping includes the intended variant.

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript make_tensorqtl_bed_from_saige_cells.R <cell_pheno.tsv[.gz]> <causal_snp_per_gene.tsv.gz> <out.bed.gz>")
}

cell_pheno_path <- args[1]
map_path        <- args[2]
out_bed_gz      <- args[3]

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
#    (restrict to genes present in the mapping file, and drop covariates)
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

# -----------------------
# 3) Coerce gene columns to numeric (suppress warnings; we'll sanity-check)
# -----------------------
for (g in gene_cols) {
  set(dt, j = g, value = suppressWarnings(as.numeric(dt[[g]])))
}

# Optional sanity check: report any gene columns that still have non-numeric junk
bad_cols <- c()
for (g in gene_cols) {
  x <- dt[[g]]
  if (all(is.na(x))) bad_cols <- c(bad_cols, g)
}
if (length(bad_cols) > 0) {
  warning("Some gene columns became entirely NA after numeric coercion (check input): ",
          paste(bad_cols, collapse = ", "))
}

# -----------------------
# 4) Pseudobulk: mean per donor for each gene
# -----------------------
pb <- dt[, lapply(.SD, mean, na.rm = TRUE), by = individual.x, .SDcols = gene_cols]

donors <- pb[["individual.x"]]
expr_mat <- as.matrix(pb[, ..gene_cols])
rownames(expr_mat) <- donors

# -----------------------
# 5) Build BED: coords come from causal SNP chr/bp, phenotype_id = gene
# -----------------------
m2 <- m[gene %in% gene_cols, .(gene, chr, bp)]
setkey(m2, gene)
m2 <- unique(m2, by = "gene")

# keep phenotype order same as mapping file order
gene_order <- m2$gene

bed <- data.table(
  `#chr` = as.character(m2$chr),
  start = as.integer(m2$bp - 1L),  # BED start is 0-based
  end   = as.integer(m2$bp),       # BED end is 1-based exclusive
  phenotype_id = gene_order
)

# genes x donors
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
