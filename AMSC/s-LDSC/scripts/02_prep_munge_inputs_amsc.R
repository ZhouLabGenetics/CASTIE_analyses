#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
# Format one AMSC-project GWAS file for munge_sumstats.py.
#
# Unlike the T-cell project's 02_prep_munge_inputs.R, no chr:pos -> rsID
# lookup is needed here: these 13 GWAS files already carry rsIDs directly
# in their SNP column. The only real work is (a) parsing them -- they are
# comma-delimited CSVs with quoted fields despite the .txt/.tsv extension,
# which munge_sumstats.py's whitespace-delimited reader can't handle
# directly -- and (b) attaching each trait's total N (no per-SNP N column
# exists; N comes from inputs/amsc_gwas_traits.tsv, sourced from the
# user's MCL_GWAS_fullnames.xlsx).
# ============================================================
BASE_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/amsc"
GWAS_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/coloc/gwas/for_coloc"
MANIFEST  <- file.path(BASE_DIR, "inputs/amsc_gwas_traits.tsv")
OUT_DIR   <- file.path(BASE_DIR, "munged_gwas/formatted")
# ============================================================

dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

manifest <- fread(MANIFEST)

# array-task: process one trait per SGE_TASK_ID (or arg); serial if neither set
tid <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_ID", unset="")))
if (length(commandArgs(trailingOnly=TRUE)) >= 1) tid <- as.integer(commandArgs(trailingOnly=TRUE)[1])
rows <- if (!is.na(tid) && tid >= 1 && tid <= nrow(manifest)) manifest[tid] else manifest
cat(sprintf("Processing %d GWAS trait(s)\n", nrow(rows)))

for (i in seq_len(nrow(rows))) {
  trait <- rows$trait[i]; fn <- rows$file[i]; N_val <- rows$N[i]
  cat("\n", trait, "(", fn, ")\n")

  gwas_file <- file.path(GWAS_DIR, fn)
  if (!file.exists(gwas_file)) { warning("  not found: ", gwas_file); next }

  # comma-delimited, quoted fields -- fread auto-detects both.
  gwas <- fread(gwas_file)
  gwas <- gwas[!is.na(SNP) & SNP != ""]
  cat(sprintf("  GWAS rows read: %d (after dropping blank SNP rows)\n", nrow(gwas)))

  out <- gwas[, .(SNP, A1, A2, P, BETA, N = N_val)]
  fwrite(out, file.path(OUT_DIR, paste0(trait, ".tsv")), sep="\t")
}
cat("\nDone.\n")
