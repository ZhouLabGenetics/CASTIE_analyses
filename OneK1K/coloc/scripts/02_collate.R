#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
RES_DIR  <- file.path(BASE_DIR, "results")

res_files <- list.files(RES_DIR, pattern="_coloc\\.rds$", full.names=TRUE)
cat(sprintf("Collating %d result files...\n", length(res_files)))

summaries <- lapply(res_files, function(f) {
  r <- readRDS(f)
  if (!is.null(r$skipped) && r$skipped)
    return(data.table(pair_id=r$pair_id, skipped=TRUE, PP.H4=NA_real_))
  r$summary
})
results <- rbindlist(summaries, fill=TRUE)
setorder(results, -PP.H4)
fwrite(results, file.path(RES_DIR, "coloc_results_all.tsv"), sep="\t")

cat(sprintf("  Total pairs: %d\n", nrow(results)))
cat(sprintf("  PP.H4 >= 0.8 (colocalised): %d\n", sum(results$PP.H4 >= 0.8, na.rm=TRUE)))
cat(sprintf("  PP.H4 >= 0.5 (suggestive):  %d\n", sum(results$PP.H4 >= 0.5, na.rm=TRUE)))
cat("Written to:", file.path(RES_DIR, "coloc_results_all.tsv"), "\n")
