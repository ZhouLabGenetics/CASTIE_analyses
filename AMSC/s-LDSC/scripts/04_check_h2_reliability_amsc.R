#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
# Check each trait's TOTAL observed-scale h2 z-score before trusting its
# per-annotation enrichment estimate. Mirrors the reliability filter the
# T-cell project used for its per-context analysis
# (scripts/04c_plot_percontext_heatmap.R: H2_THRESHOLD <- 4, "traits h2
# z>4"), just applied here to analysis-1's pooled all_dynamic/all_main
# results instead of the per-context ones.
#
# Every ldsc.py --h2 run logs a line like:
#   Total Observed scale h2: 0.1234 (0.0456)
# i.e. estimate (SE). h2z = estimate / SE. A LOW h2z means the trait's
# heritability itself isn't estimated precisely enough here for its
# per-annotation enrichment number to be trustworthy, regardless of what
# that number says.
# ============================================================
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/amsc"
RES_DIR  <- file.path(BASE_DIR, "results")
H2_THRESHOLD <- 4
# ============================================================

logs <- list.files(RES_DIR, pattern="^(all_dynamic|all_main)__.*\\.log$", full.names=TRUE)
cat(sprintf("Found %d h2 log files\n", length(logs)))

h2 <- rbindlist(lapply(logs, function(f){
  bn    <- sub("\\.log$", "", basename(f))
  annot <- sub("__.*$", "", bn)
  trait <- sub("^[^_]*_[^_]*__", "", bn)
  ln <- readLines(f)
  hl <- grep("Total Observed scale h2:", ln, value=TRUE)
  if (!length(hl)) return(NULL)
  m <- regmatches(hl, regexec("h2: ([-0-9.eE]+) \\(([-0-9.eE]+)\\)", hl))[[1]]
  if (length(m) < 3) return(NULL)
  h2_est <- as.numeric(m[2]); h2_se <- as.numeric(m[3])
  data.table(annot=annot, gwas=trait, h2=h2_est, h2_se=h2_se, h2z=h2_est/h2_se)
}), fill=TRUE)

if (!nrow(h2)) stop("No h2 lines parsed -- check that results/*.log files exist and have the expected format.")

fwrite(h2, file.path(BASE_DIR, "h2_reliability_amsc.tsv"), sep="\t")

# per-trait summary across the two annotation models (should be similar,
# both include the same baselineLD -- reports both plus their mean).
wide <- dcast(h2, gwas ~ annot, value.var="h2z")
setnames(wide, c("all_dynamic","all_main"), c("h2z_all_dynamic","h2z_all_main"), skip_absent=TRUE)
wide[, h2z_mean := rowMeans(cbind(h2z_all_dynamic, h2z_all_main), na.rm=TRUE)]
wide[, reliable := h2z_mean > H2_THRESHOLD]
setorder(wide, -h2z_mean)
fwrite(wide, file.path(BASE_DIR, "h2_reliability_amsc_wide.tsv"), sep="\t")

cat(sprintf("\nTraits with mean h2 z > %d (reliable enough to interpret enrichment):\n", H2_THRESHOLD))
print(wide[reliable == TRUE])
cat(sprintf("\nTraits with mean h2 z <= %d (enrichment estimates here are NOT trustworthy):\n", H2_THRESHOLD))
print(wide[reliable == FALSE | is.na(reliable)])

cat(sprintf("\n%d / %d traits reliable (h2 z > %d)\n",
            sum(wide$reliable, na.rm=TRUE), nrow(wide), H2_THRESHOLD))
cat("\nWritten: h2_reliability_amsc.tsv (long) and h2_reliability_amsc_wide.tsv\n")
