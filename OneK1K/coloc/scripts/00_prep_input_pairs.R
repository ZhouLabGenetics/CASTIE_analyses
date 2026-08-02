#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)
options(warn=1)  # print warnings immediately (inline with output), not buffered to end

# ============================================================
# PATHS — edit before running
BASE_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"

# eQTL .esd files: {ESD_ROOT}/{cell_type}/besd/{context}/esd/{gene}.esd
ESD_ROOT  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/finngen_ukb_meta_results"

# GWAS sumstats directories (one per dataset)
GWAS_DIRS <- list(
  finngen     = "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/meta_cleaned",
  blood_lipid = "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/blood_lipid_hg38"
)

# Coloc manifests (generated locally, copy to cluster)
MANIFESTS <- list(
  finngen     = file.path(BASE_DIR, "inputs/finngen_coloc_targets_all_gwas_anchored.tsv"),
  blood_lipid = file.path(BASE_DIR, "inputs/blood_lipid_coloc_targets_all_gwas_anchored.tsv")
)

# FinnGen+UKBB meta phenotype manifest (case/control counts per phenocode)
MANIFEST_FILE <- file.path(BASE_DIR, "inputs/FinnGen_R12_UKBB_meta_mapping.tsv")

EQTL_N        <- 981L
WINDOW_KB     <- 1000L
TRAITS_PER_JOB <- 10L   # array task granularity: each task handles 10 GWAS traits
# ============================================================

PAIR_DIR <- file.path(BASE_DIR, "pairs")
dir.create(PAIR_DIR, showWarnings=FALSE, recursive=TRUE)

win <- WINDOW_KB * 1000L

# --- Argument / array-task handling -----------------------------------------
# Usage:
#   Rscript 00_prep_input_pairs.R            -> serial: process ALL traits
#   Rscript 00_prep_input_pairs.R count      -> print number of array tasks and exit
#   Rscript 00_prep_input_pairs.R <k>        -> process only the k-th (dataset,trait)
#   qsub -t 1-N ...                          -> uses $SGE_TASK_ID as k
args    <- commandArgs(trailingOnly=TRUE)
env_tid <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_ID", unset="")))
task_id <- NA_integer_
if (length(args) >= 1 && args[1] != "count") task_id <- as.integer(args[1])
if (is.na(task_id) && !is.na(env_tid))        task_id <- env_tid

# --- Build job list: one entry per (dataset, gwas_trait) --------------------
job_list <- rbindlist(lapply(names(MANIFESTS), function(ds) {
  mf <- MANIFESTS[[ds]]
  if (!file.exists(mf)) return(NULL)
  t <- fread(mf)
  unique(data.table(dataset = ds, gwas_trait = as.character(t$gwas_trait)))
}))
setorder(job_list, dataset, gwas_trait)

n_tasks_total <- ceiling(nrow(job_list) / TRAITS_PER_JOB)
if (length(args) >= 1 && args[1] == "count") {
  cat(n_tasks_total, "\n"); quit(save="no")
}

# --- FinnGen trait lookup: type (cc/quant), s, N ----------------------------
# total_controls == 0  -> QUANTITATIVE (HEIGHT/BMI): N = total_cases, type="quant"
# else                 -> BINARY: type="cc", s = total_cases / (cases+controls)
# (.ma 'n' for finngen = # meta cohorts, NOT sample size — counts come from manifest)
manifest <- fread(MANIFEST_FILE)
num0 <- function(x) { x <- as.numeric(x); fifelse(is.na(x), 0, x) }
manifest[, total_cases    := num0(fg_n_cases)    + num0(ukbb_n_cases)]
manifest[, total_controls := num0(fg_n_controls) + num0(ukbb_n_controls)]
manifest[, trait_type := fifelse(total_controls == 0, "quant", "cc")]
manifest[, s_val   := fifelse(trait_type == "cc",    total_cases / (total_cases + total_controls), NA_real_)]
manifest[, n_quant := fifelse(trait_type == "quant", total_cases, NA_real_)]
trait_lu <- manifest[, .(phenocode, trait_type, s_val, n_quant)]
setkey(trait_lu, phenocode)

# --- Per-pair processing -----------------------------------------------------
gwas_cache <- list()

process_one <- function(row, dataset) {
  gene    <- row$eGene
  gwas_id <- row$gwas_trait
  ctx     <- row$context
  cell    <- row$cell_type
  chr     <- row$chr
  bp      <- row$topSNP_bp

  pair_id <- paste(gene, gwas_id, ctx, cell, sep="__")
  out_rds <- file.path(PAIR_DIR, paste0(pair_id, ".rds"))
  cat(sprintf("  [pair] %s\n", pair_id))
  if (file.exists(out_rds)) { cat("    Skipping (exists)\n"); return(invisible()) }

  # Trait type / s / N
  if (dataset == "blood_lipid") {
    is_quant <- TRUE; s_val <- NA_real_; gwas_n <- NA_integer_  # N filled after merge
  } else {
    lu <- trait_lu[gwas_id]
    if (nrow(lu) == 0 || is.na(lu$trait_type)) {
      warning("    Trait not in manifest: ", gwas_id); return(invisible())
    }
    is_quant <- lu$trait_type == "quant"
    s_val    <- lu$s_val
    gwas_n   <- if (is_quant) as.integer(lu$n_quant) else NA_integer_
  }

  # eQTL .esd
  esd_file <- file.path(ESD_ROOT, cell, "besd", ctx, "esd", paste0(gene, ".esd"))
  if (!file.exists(esd_file)) { warning("    esd not found: ", esd_file); return(invisible()) }
  eqtl <- fread(esd_file)
  eqtl_win <- eqtl[Chr == chr & Bp >= (bp - win) & Bp <= (bp + win)]
  if (nrow(eqtl_win) == 0) { warning("    No eQTL SNPs in window"); return(invisible()) }
  eqtl_win[, snp_id := SNP]

  # GWAS .ma (cached per trait)
  gwas_file <- file.path(GWAS_DIRS[[dataset]], paste0(gwas_id, ".ma"))
  if (!file.exists(gwas_file)) { warning("    GWAS file not found: ", gwas_file); return(invisible()) }
  cache_key <- paste(dataset, gwas_id, sep="__")
  if (is.null(gwas_cache[[cache_key]])) {
    cat("    Loading GWAS:", gwas_id, "\n")
    gwas <- fread(gwas_file)
    if ("SNP" %in% names(gwas)) setnames(gwas, "SNP", "snp")
    gwas[, c("g_chr","g_pos") := tstrsplit(snp, ":", type.convert=TRUE)]
    gwas[, snp_id := snp]
    setkey(gwas, g_chr, g_pos)
    gwas_cache[[cache_key]] <<- gwas
  }
  gwas     <- gwas_cache[[cache_key]]
  gwas_win <- gwas[g_chr == chr & g_pos >= (bp - win) & g_pos <= (bp + win)]
  if (nrow(gwas_win) == 0) { warning("    No GWAS SNPs in window"); return(invisible()) }

  # Harmonise alleles
  merged <- merge(eqtl_win, gwas_win, by="snp_id", suffixes=c(".eqtl",".gwas"))
  merged[, allele_match := fcase(
    A1.eqtl == A1.gwas & A2.eqtl == A2.gwas, "match",
    A1.eqtl == A2.gwas & A2.eqtl == A1.gwas, "flip",
    default = "ambiguous"
  )]
  n_before <- nrow(merged)
  merged[allele_match == "flip", b := -b]          # keep flips, negate GWAS beta
  merged <- merged[allele_match != "ambiguous"]    # drop only ambiguous (A/T, C/G)
  cat(sprintf("    SNPs — match: %d, flip: %d, ambiguous(dropped): %d\n",
              sum(merged$allele_match == "match"),
              sum(merged$allele_match == "flip"),
              n_before - nrow(merged)))
  if (nrow(merged) < 50) { warning("    Too few shared SNPs (<50): ", nrow(merged)); return(invisible()) }

  if (dataset == "blood_lipid") gwas_n <- as.integer(round(median(merged$n, na.rm=TRUE)))

  cat(sprintf("    -> %d SNPs | is_quant=%s | %s\n", nrow(merged), is_quant,
              if (is_quant) sprintf("N=%s", gwas_n) else sprintf("s=%.4f", s_val)))

  saveRDS(list(
    pair_id=pair_id, gene=gene, gwas_id=gwas_id, context=ctx, cell_type=cell,
    chr=chr, bp=bp, is_quant=is_quant, s=s_val, gwas_n=gwas_n,
    merged=merged, eqtl_n=EQTL_N, dataset=dataset, heidi_pass=row$heidi_pass
  ), out_rds)
}

# --- Determine which traits this invocation handles -------------------------
# Each array task handles a block of TRAITS_PER_JOB consecutive traits.
if (!is.na(task_id) && task_id >= 1 && task_id <= n_tasks_total) {
  lo <- (task_id - 1L) * TRAITS_PER_JOB + 1L
  hi <- min(task_id * TRAITS_PER_JOB, nrow(job_list))
  jobs_to_run <- job_list[lo:hi]
  cat(sprintf("=== Array task %d/%d: traits %d-%d of %d ===\n",
              task_id, n_tasks_total, lo, hi, nrow(job_list)))
} else {
  jobs_to_run <- job_list
  cat(sprintf("=== Serial mode: processing all %d traits ===\n", nrow(job_list)))
}

# --- Run --------------------------------------------------------------------
for (j in seq_len(nrow(jobs_to_run))) {
  ds <- jobs_to_run$dataset[j]
  tr <- jobs_to_run$gwas_trait[j]
  gwas_cache <- list()   # drop previous trait's GWAS — bound memory to one .ma
  targets <- fread(MANIFESTS[[ds]])
  targets <- targets[as.character(gwas_trait) == tr]
  cat(sprintf("\n[trait %d/%d] %s :: %s (%d pairs)\n",
              j, nrow(jobs_to_run), ds, tr, nrow(targets)))
  for (i in seq_len(nrow(targets))) process_one(targets[i], ds)
}

# --- Write pair index (only task 1, or serial mode) -------------------------
if (is.na(task_id) || task_id == 1) {
  all_pairs <- lapply(names(MANIFESTS), function(ds) {
    mf <- MANIFESTS[[ds]]; if (!file.exists(mf)) return(NULL)
    t <- fread(mf)
    t[, pair_id := paste(eGene, gwas_trait, context, cell_type, sep="__")]
    t[, dataset := ds]
    t[, .(pair_id, eGene, gwas_trait, context, cell_type, dataset, heidi_pass)]
  })
  pair_index <- rbindlist(all_pairs[!sapply(all_pairs, is.null)])
  fwrite(pair_index, file.path(PAIR_DIR, "pair_index.tsv"), sep="\t")
  cat(sprintf("\nWrote pair_index.tsv (%d pairs)\n", nrow(pair_index)))
}

cat("\nDone.\n")
