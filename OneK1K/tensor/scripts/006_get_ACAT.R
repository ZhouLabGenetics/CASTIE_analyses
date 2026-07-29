library(data.table)

infile  <- "/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/all_rho_all_rep.causal_pairs_selected_pvals.tsv"
outfile <- "/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/all_rho_all_rep.causal_pairs_selected_pvals.with_ACAT.tsv"

ACAT_vec <- function(pvals) {
  pvals <- as.numeric(pvals)
  pvals <- pvals[!is.na(pvals)]

  if (length(pvals) == 0) return(NA_real_)
  if (any(pvals < 0 | pvals > 1)) stop("p-values must be in [0,1]")
  if (any(pvals == 0)) return(0)
  if (all(pvals == 1)) return(1)

  # avoid Inf from tan(pi/2)
  pvals[pvals == 1] <- 1 - 1e-15

  t_stat <- mean(tan((0.5 - pvals) * pi))
  p_acat <- 0.5 - atan(t_stat) / pi

  # numerical guard
  p_acat <- max(min(p_acat, 1), 0)
  return(p_acat)
}

dt <- fread(infile)

pcols <- c("pval_g-age", "pval_g-sex")

dt[, ACAT_p := apply(.SD, 1, ACAT_vec), .SDcols = pcols]

fwrite(dt, outfile, sep = "\t")

cat("Saved:", outfile, "\n")
cat("Rows:", nrow(dt), "\n")
cat("Non-missing ACAT:", sum(!is.na(dt$ACAT_p)), "\n")
