#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
# Restrict the analysis-1 dynamic-vs-main comparison to traits with
# well-estimated heritability (mean h2 z > 4, from
# 04_check_h2_reliability_amsc.R), and recompute FDR within just that
# reliable subset -- the original correction across all 13 traits was
# unnecessarily conservative given 2 of them (LDL, IRIFCadjBMI) have
# essentially undetectable heritability here and shouldn't count toward
# the multiple-testing burden.
# ============================================================
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/amsc"
SUMMARY  <- file.path(BASE_DIR, "summary_sldsc_amsc_dynamic_vs_main.tsv")
H2_WIDE  <- file.path(BASE_DIR, "h2_reliability_amsc_wide.tsv")
OUT_FILE <- file.path(BASE_DIR, "summary_sldsc_amsc_dynamic_vs_main_reliable.tsv")
# ============================================================

res <- fread(SUMMARY)
h2  <- fread(H2_WIDE)
reliable_traits <- h2[reliable == TRUE, gwas]
cat(sprintf("Restricting from %d to %d reliable trait(s): %s\n",
            length(unique(res$gwas)), length(reliable_traits), paste(reliable_traits, collapse=", ")))

res <- res[gwas %in% reliable_traits]
res[, Enrichment_p_fdr  := p.adjust(Enrichment_p,  method="BH"), by=annot]
res[, Coefficient_p_fdr := p.adjust(Coefficient_p, method="BH"), by=annot]
setorder(res, annot, Coefficient_p)
fwrite(res, OUT_FILE, sep="\t")

cat(sprintf("\nTotal annot x trait: %d (2 x %d reliable traits)\n", nrow(res), length(reliable_traits)))
for (a in c("all_dynamic","all_main")) {
  s <- res[annot==a]
  cat(sprintf("  %-12s | Enrichment_p<0.05: %d | Coeff_p_fdr<0.05: %d\n",
      a, sum(s$Enrichment_p<0.05,na.rm=TRUE), sum(s$Coefficient_p_fdr<0.05,na.rm=TRUE)))
}

cat("\nall_dynamic (reliable traits only), ranked by enrichment p-value:\n")
print(res[annot=="all_dynamic", .(gwas, Enrichment=round(Enrichment,2), Enrichment_p,
          Enrichment_p_fdr, Coefficient_z=round(Coefficient_z,2), Coefficient_p_fdr)])

cat("\nall_main (reliable traits only), ranked by enrichment p-value:\n")
print(res[annot=="all_main", .(gwas, Enrichment=round(Enrichment,2), Enrichment_p,
          Enrichment_p_fdr, Coefficient_z=round(Coefficient_z,2), Coefficient_p_fdr)])

cat("\nWritten:", OUT_FILE, "\n")
