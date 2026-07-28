#!/usr/bin/env Rscript
# 05_extract_causal_gxc_pvals.R
# Collect GxC p-values at the causal SNP for each gene and (optionally) ACAT combine across contexts.
#
# Inputs:
#   --truth=1_prepared/causal_snp_per_gene.tsv.gz
#   --step2_dir=3_saige_runs/sigma.../rep.../step2_out   (contains per-gene step2 result files)
#   --out=4_results/gxc_causal_pvals.tsv.gz
#
# Assumption:
#   Step2 output per gene is a TSV with columns including SNP and one or more GxC p-value columns.
#   This script takes all columns whose name matches /Gx|GxC|Int|interaction/i AND looks like p-values.

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
getArg <- function(k, default=NULL) {
  hit <- grep(paste0("^--", k, "="), args, value=TRUE)
  if (length(hit)) sub(paste0("^--", k, "="), "", hit[1]) else default
}

truth_path <- getArg("truth")
step2_dir  <- getArg("step2_dir")
out_path   <- getArg("out", "4_results/gxc_causal_pvals.tsv.gz")

truth <- fread(truth_path)
setkey(truth, gene)

# ACAT (standard)
acat <- function(p) {
  p <- p[is.finite(p) & !is.na(p)]
  if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  t <- mean(tan((0.5 - p) * pi))
  0.5 - atan(t) / pi
}

# find step2 files
files <- list.files(step2_dir, full.names=TRUE, pattern="\\.txt$|\\.tsv$|\\.gz$")
stopifnot(length(files) > 0)

res_list <- list()

for (f in files) {
  # gene name assumed to be prefix before first underscore
  base <- basename(f)
  gene <- strsplit(base, "_", fixed=TRUE)[[1]][1]
  if (!(gene %in% truth$gene)) next

  dt <- fread(f)
  # identify SNP column
  snp_col <- intersect(c("SNP","snp","MarkerID","variant","rsid"), names(dt))
  if (!length(snp_col)) next
  snp_col <- snp_col[1]

  causal_snp <- truth[gene == gene, snp][1]
  row <- dt[get(snp_col) == causal_snp]
  if (nrow(row) == 0L) next

  # pick interaction p-value columns
  pcols <- names(row)[grepl("p", names(row), ignore.case=TRUE) &
                        grepl("Gx|GxC|Int|interact", names(row), ignore.case=TRUE)]
  if (!length(pcols)) next

  pvals <- as.numeric(row[1, ..pcols])
  names(pvals) <- pcols
  p_acat <- acat(pvals)

  out <- data.table(
    gene = gene,
    causal_snp = causal_snp
  )
  for (pc in pcols) out[[pc]] <- as.numeric(row[[pc]][1])
  out[, p_acat := p_acat]

  res_list[[length(res_list) + 1]] <- out
}

res <- rbindlist(res_list, fill=TRUE)
dir.create(dirname(out_path), showWarnings=FALSE, recursive=TRUE)
fwrite(res, out_path, sep="\t")
cat(out_path, "\n")

