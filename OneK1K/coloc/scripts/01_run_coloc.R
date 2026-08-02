#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)
library(coloc)
options(warn=1)

# ============================================================
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
P1  <- 1e-4
P2  <- 1e-4
P12 <- 1e-5
# ============================================================

PAIR_DIR <- file.path(BASE_DIR, "pairs")
RES_DIR  <- file.path(BASE_DIR, "results")
dir.create(RES_DIR, showWarnings=FALSE, recursive=TRUE)

index <- fread(file.path(PAIR_DIR, "pair_index.tsv"))

# --- Array-task striping ----------------------------------------------------
# qsub -t 1-N : each task handles rows where (row-1) %% N == (task_id-1)
# serial      : process all rows
task_id  <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_ID",   unset="")))
n_tasks  <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_LAST", unset="")))
rows <- seq_len(nrow(index))
if (!is.na(task_id) && !is.na(n_tasks) && n_tasks >= 1) {
  rows <- rows[((rows - 1) %% n_tasks) == (task_id - 1)]
  cat(sprintf("=== Array task %d/%d: %d pairs ===\n", task_id, n_tasks, length(rows)))
} else {
  cat(sprintf("=== Serial mode: %d pairs ===\n", length(rows)))
}

for (i in rows) {
  row     <- index[i]
  pair_id <- row$pair_id
  rds     <- file.path(PAIR_DIR, paste0(pair_id, ".rds"))
  out_rds <- file.path(RES_DIR,  paste0(pair_id, "_coloc.rds"))

  if (!file.exists(rds))    { warning("Input RDS not found (skipped in prep?): ", pair_id); next }
  if (file.exists(out_rds)) { cat("Already done:", pair_id, "\n"); next }

  dat    <- readRDS(rds)
  merged <- dat$merged

  # Drop multi-allelic / duplicated positions — coloc.abf rejects any dataset
  # with duplicated SNP ids. Remove ALL copies (allele ambiguous at that pos).
  dups <- merged$snp_id[duplicated(merged$snp_id)]
  if (length(dups)) merged <- merged[!(snp_id %in% dups)]

  cat(sprintf("[%s] %d SNPs (dropped %d dup-pos) | is_quant=%s\n",
              pair_id, nrow(merged), length(dups), dat$is_quant))

  # GWAS dataset
  if (dat$is_quant) {
    dataset_gwas <- list(
      beta=merged$b, varbeta=merged$se.gwas^2, snp=merged$snp_id,
      type="quant", N=dat$gwas_n, sdY=1, MAF=merged$freq
    )
  } else {
    dataset_gwas <- list(
      beta=merged$b, varbeta=merged$se.gwas^2, snp=merged$snp_id,
      type="cc", s=dat$s, MAF=merged$freq
    )
  }

  # eQTL dataset (always quantitative; n=981 OneK1K donors)
  dataset_eqtl <- list(
    beta=merged$Beta, varbeta=merged$se.eqtl^2, snp=merged$snp_id,
    type="quant", N=dat$eqtl_n, MAF=merged$Freq
  )

  result <- tryCatch(
    coloc.abf(dataset1=dataset_gwas, dataset2=dataset_eqtl, p1=P1, p2=P2, p12=P12),
    error = function(e) { warning(pair_id, ": ", e$message); NULL }
  )
  if (is.null(result)) {
    saveRDS(list(pair_id=pair_id, skipped=TRUE, reason="coloc_error"), out_rds); next
  }

  pp  <- result$summary
  out <- data.table(
    pair_id=pair_id, gene=dat$gene, gwas=dat$gwas_id, context=dat$context,
    cell_type=dat$cell_type, dataset=dat$dataset, chr=dat$chr, top_snp_bp=dat$bp,
    is_quant=dat$is_quant, heidi_pass=dat$heidi_pass, nsnps=pp["nsnps"],
    PP.H0=pp["PP.H0.abf"], PP.H1=pp["PP.H1.abf"], PP.H2=pp["PP.H2.abf"],
    PP.H3=pp["PP.H3.abf"], PP.H4=pp["PP.H4.abf"], coloc_sig=pp["PP.H4.abf"] >= 0.8
  )
  saveRDS(list(pair_id=pair_id, summary=out, full=result), out_rds)
  cat(sprintf("  -> PP.H4=%.3f PP.H3=%.3f %s\n", pp["PP.H4.abf"], pp["PP.H3.abf"],
              ifelse(pp["PP.H4.abf"] >= 0.8, "*** COLOC ***", "")))
}

cat("\nTask done. (Run 02_collate.R after the whole array finishes.)\n")
