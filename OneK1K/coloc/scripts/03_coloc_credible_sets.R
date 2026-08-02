#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# Derive a credible set from each coloc.abf posterior (SNP.PP.H4) — LD-free,
# internally consistent. For each coloc-positive hit, report:
#   - cs95_size      : # SNPs in the 95% credible set
#   - top_snp        : SNP with highest SNP.PP.H4 (candidate causal variant)
#   - top_snp_pp     : its SNP.PP.H4
#   - eqtl_snp       : the eQTL lead SNP (SMR topSNP, chr:pos)
#   - eqtl_in_cs95   : is the eQTL lead SNP inside the 95% credible set?
#   - eqtl_snp_pp    : SNP.PP.H4 of the eQTL lead SNP
#   - eqtl_snp_rank  : rank of the eQTL lead SNP by SNP.PP.H4

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
RES_DIR  <- file.path(BASE_DIR, "results")
PP4_MIN  <- 0.5   # only annotate coloc-positive hits (high + suggestive)

res_files <- list.files(RES_DIR, pattern="_coloc\\.rds$", full.names=TRUE)
out <- list()

for (f in res_files) {
  r <- readRDS(f)
  if (!is.null(r$skipped) && r$skipped) next
  s <- r$summary
  if (is.na(s$PP.H4) || s$PP.H4 < PP4_MIN) next

  res <- r$full$results
  # coloc.abf returns per-SNP SNP.PP.H4; snp column carries our snp_id
  if (!("SNP.PP.H4" %in% names(res))) next
  setDT(res)
  setorder(res, -SNP.PP.H4)
  res[, cum := cumsum(SNP.PP.H4)]
  # 95% credible set = smallest set of top SNPs whose SNP.PP.H4 sums to >=0.95
  k <- which(res$cum >= 0.95)[1]
  if (is.na(k)) k <- nrow(res)
  cs <- res[1:k]

  eqtl_snp <- paste0(s$chr, ":", s$top_snp_bp)
  hit <- res[snp == eqtl_snp]
  in_cs <- eqtl_snp %in% cs$snp
  eqtl_pp   <- if (nrow(hit)) hit$SNP.PP.H4[1] else NA_real_
  eqtl_rank <- if (nrow(hit)) which(res$snp == eqtl_snp)[1] else NA_integer_

  out[[length(out)+1]] <- data.table(
    pair_id      = s$pair_id,
    gene         = s$gene,
    gwas         = s$gwas,
    context      = s$context,
    cell_type    = s$cell_type,
    dataset      = s$dataset,
    PP.H4        = s$PP.H4,
    cs95_size    = k,
    top_snp      = res$snp[1],
    top_snp_pp   = res$SNP.PP.H4[1],
    eqtl_snp     = eqtl_snp,
    eqtl_in_cs95 = in_cs,
    eqtl_snp_pp  = eqtl_pp,
    eqtl_snp_rank= eqtl_rank,
    eqtl_is_top  = (res$snp[1] == eqtl_snp)
  )
}

dt <- rbindlist(out)
setorder(dt, -PP.H4)
fwrite(dt, file.path(RES_DIR, "coloc_credible_sets.tsv"), sep="\t")

cat(sprintf("Hits annotated (PP.H4>=%.1f): %d\n", PP4_MIN, nrow(dt)))
cat(sprintf("  eQTL lead SNP in 95%% credible set: %d (%.0f%%)\n",
            sum(dt$eqtl_in_cs95), 100*mean(dt$eqtl_in_cs95)))
cat(sprintf("  eQTL lead SNP IS the top causal SNP: %d (%.0f%%)\n",
            sum(dt$eqtl_is_top), 100*mean(dt$eqtl_is_top)))
cat(sprintf("  median credible-set size: %d\n", as.integer(median(dt$cs95_size))))
cat("Written to:", file.path(RES_DIR, "coloc_credible_sets.tsv"), "\n")
