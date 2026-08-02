#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)
options(warn=1)

# ============================================================
BASE_DIR    <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc"
# GWAS sumstats: FinnGen+UKBB meta in meta_cleaned/, blood lipids in blood_lipid_hg38/
GWAS_DIRS   <- list(
  finngen     = "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/meta_cleaned",
  blood_lipid = "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/blood_lipid_hg38"
)
MANIFEST    <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/inputs/FinnGen_R12_UKBB_meta_mapping.tsv"
GWAS_LIST   <- file.path(BASE_DIR, "inputs/immune_blood_gwas_list.txt")
CHRPOS_RSID <- file.path(BASE_DIR, "inputs/chrpos_to_rsid.tsv")
OUT_DIR     <- file.path(BASE_DIR, "munged_gwas/formatted")
LIPID_TRAITS <- c("HDL_INV_EUR_HRC_1KGP3_others_ALL","LDL_INV_EUR_HRC_1KGP3_others_ALL",
                  "TC_INV_EUR_HRC_1KGP3_others_ALL","logTG_INV_EUR_HRC_1KGP3_others_ALL",
                  "nonHDL_INV_EUR_HRC_1KGP3_others_ALL")
# ============================================================

dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

cat("Loading chr:pos -> rsid map...\n")
map <- fread(CHRPOS_RSID, header=FALSE, col.names=c("snp_id","rsid")); setkey(map, snp_id)
cat(sprintf("Loaded %d SNP mappings\n", nrow(map)))

# FinnGen+UKBB meta sample size per trait:
#   controls==0 -> quantitative (BMI/HEIGHT) -> N = total "cases" (= sample size)
#   else        -> binary -> N = total cases + total controls (combined fg+ukbb)
manifest <- fread(MANIFEST)
num0 <- function(x){x<-as.numeric(x); fifelse(is.na(x),0,x)}
manifest[, tc := num0(fg_n_cases)+num0(ukbb_n_cases)]
manifest[, tk := num0(fg_n_controls)+num0(ukbb_n_controls)]
manifest[, N  := fifelse(tk==0, tc, tc+tk)]
manifest <- manifest[, .(phenocode, N)]; setkey(manifest, phenocode)

traits <- readLines(GWAS_LIST); traits <- traits[traits!=""]
# array-task: process one trait per SGE_TASK_ID (or arg); serial if neither set
tid <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_ID", unset="")))
if (length(commandArgs(trailingOnly=TRUE))>=1) tid <- as.integer(commandArgs(trailingOnly=TRUE)[1])
if (!is.na(tid) && tid>=1 && tid<=length(traits)) traits <- traits[tid]
cat(sprintf("Processing %d GWAS traits\n", length(traits)))

for (trait in traits) {
  cat("\n", trait, "\n")
  is_lipid <- trait %in% LIPID_TRAITS
  dataset  <- if (is_lipid) "blood_lipid" else "finngen"
  gwas_file <- file.path(GWAS_DIRS[[dataset]], paste0(trait, ".ma"))
  if (!file.exists(gwas_file)) { warning("  not found: ", gwas_file); next }

  gwas <- fread(gwas_file)
  if ("SNP" %in% names(gwas)) setnames(gwas, "SNP", "snp")   # lipid files use SNP
  setnames(gwas, "snp", "snp_id")

  merged <- merge(gwas, map, by="snp_id")
  cat(sprintf("  GWAS SNPs: %d | mapped to rsid: %d\n", nrow(gwas), nrow(merged)))
  if (nrow(merged)==0) { warning("  0 mapped SNPs"); next }

  if (is_lipid) {
    # quantitative; per-SNP N from the .ma 'n' column
    out <- merged[, .(SNP=rsid, A1, A2, P=p, BETA=b, N=n)]
  } else {
    N_val <- manifest[trait, N]
    if (length(N_val)==0 || is.na(N_val)) { warning("  no N for trait: ", trait); next }
    out <- merged[, .(SNP=rsid, A1, A2, P=p, BETA=b, N=N_val)]
  }
  fwrite(out, file.path(OUT_DIR, paste0(trait, ".tsv")), sep="\t")
}
cat("\nDone.\n")
