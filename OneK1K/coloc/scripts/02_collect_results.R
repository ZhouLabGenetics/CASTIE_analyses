#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
# ============================================================

RES_DIR  <- file.path(BASE_DIR, "results")
OUT_FILE <- file.path(BASE_DIR, "summary", "coloc_results_all.tsv")
dir.create(file.path(BASE_DIR, "summary"), showWarnings=FALSE)

rds_files <- list.files(RES_DIR, pattern="_coloc\\.rds$", full.names=TRUE)
cat(sprintf("Collecting %d result files\n", length(rds_files)))

results <- rbindlist(lapply(rds_files, function(f) {
  x <- readRDS(f)
  if (isTRUE(x$skipped))
    return(data.table(pair_id=x$pair_id, skipped=TRUE, reason=x$reason))
  x$summary
}), fill=TRUE)

setorder(results, -PP.H4)
fwrite(results, OUT_FILE, sep="\t")
cat("Written to:", OUT_FILE, "\n\n")

cat(sprintf("Total pairs:               %d\n", nrow(results)))
cat(sprintf("PP.H4 >= 0.8 (coloc):      %d\n", sum(results$PP.H4 >= 0.8, na.rm=TRUE)))
cat(sprintf("PP.H4 >= 0.5 (suggestive): %d\n", sum(results$PP.H4 >= 0.5, na.rm=TRUE)))
cat(sprintf("Skipped:                   %d\n", sum(isTRUE(results$skipped), na.rm=TRUE)))
