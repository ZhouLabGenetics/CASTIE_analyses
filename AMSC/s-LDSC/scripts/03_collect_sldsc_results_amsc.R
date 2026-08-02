#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/amsc"
RES_DIR  <- file.path(BASE_DIR, "results")
OUT_FILE <- file.path(BASE_DIR, "summary_sldsc_amsc_dynamic_vs_main.tsv")
ANNOTS   <- c("all_dynamic","all_main")
# ============================================================

files <- list.files(RES_DIR, pattern="^(all_dynamic|all_main)__.*\\.results$", full.names=TRUE)
cat(sprintf("Found %d results files\n", length(files)))

results <- rbindlist(lapply(files, function(f) {
  bn    <- sub("\\.results$", "", basename(f))
  annot <- sub("__.*$", "", bn)              # all_dynamic / all_main
  trait <- sub("^[^_]*_[^_]*__", "", bn)     # strip "all_dynamic__" / "all_main__"
  res <- fread(f, fill=TRUE)
  # the custom annotation is the FIRST ref-ld annotation -> ldsc names it "L2_0"
  row <- res[Category == "L2_0"]
  if (nrow(row) == 0) row <- res[1]          # fallback: first category row
  if (nrow(row) == 0) return(NULL)
  data.table(
    annot=annot, gwas=trait,
    Prop_SNPs=row$Prop._SNPs, Prop_h2=row$Prop._h2,
    Enrichment=row$Enrichment, Enrichment_se=row$Enrichment_std_error,
    Enrichment_p=row$Enrichment_p,
    Coefficient=row$Coefficient, Coefficient_se=row$Coefficient_std_error,
    Coefficient_z=row$`Coefficient_z-score`
  )
}), fill=TRUE)

results[, Coefficient_p := 2*pnorm(-abs(Coefficient_z))]
# FDR within each annotation across the 13 traits
results[, Enrichment_p_fdr  := p.adjust(Enrichment_p,  method="BH"), by=annot]
results[, Coefficient_p_fdr := p.adjust(Coefficient_p, method="BH"), by=annot]
setorder(results, annot, Coefficient_p)
fwrite(results, OUT_FILE, sep="\t")

# wide: dynamic vs main per trait, for the paired comparison
w <- dcast(results, gwas ~ annot,
           value.var=c("Enrichment","Enrichment_p_fdr","Coefficient_z","Coefficient_p_fdr"))
fwrite(w, sub("\\.tsv$","_wide.tsv",OUT_FILE), sep="\t")

cat(sprintf("\nTotal annot x trait: %d (expect up to %d = 2 x 13)\n", nrow(results), 2*13))
for (a in ANNOTS) {
  s <- results[annot==a]
  cat(sprintf("  %-12s | Enrichment_p<0.05: %d | Coeff_p_fdr<0.05: %d\n",
      a, sum(s$Enrichment_p<0.05,na.rm=TRUE), sum(s$Coefficient_p_fdr<0.05,na.rm=TRUE)))
}
cat("\nTop all_dynamic hits:\n")
print(head(results[annot=="all_dynamic", .(gwas, Enrichment=round(Enrichment,2),
      Enrichment_p, Coefficient_p_fdr)], 15))
cat("\nWritten:", OUT_FILE, "and *_wide.tsv\n")
