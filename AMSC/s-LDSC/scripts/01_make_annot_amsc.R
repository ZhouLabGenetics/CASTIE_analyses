#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
# Build two S-LDSC annotations, POOLED ACROSS AMSC / SWAT / Adipocyte
# (mirrors dynamicqtl/s-ldsc/scripts/01_make_annot.R's design for the
# T-cell project, pooled across its 7 cell types):
#   all_dynamic = union of significant cis-eQTL SNPs of all CONTEXT-
#                 DEPENDENT eGenes (age/sex/PC_1/PC_2 [+ 3 stimulation
#                 conditions for SWAT/adipogenic])
#   all_main    = union of significant cis-eQTL SNPs of all MAIN-EFFECT
#                 (static) eGenes
#
# Unlike the T-cell project (one .esd file per gene PER CONTEXT, under
# besd/{context}/esd/), the AMSC pipeline writes ONE file per gene per
# cell type containing every test's result together: a single-valued
# main-effect `p.value` column, plus comma-packed `pval_ge` (one value
# per interaction context, in a fixed order per cell type). This script
# reads eGene lists from {cell}/step3_output/{context}_egene.tsv (Gene
# column already IS the final significant-eGene list -- these are the
# exact files plot_amsc_egenes.R uses, no extra qv filtering needed here)
# and pulls the matching per-SNP p-value out of each gene's singleVar file.
#
# ASSUMPTIONS TO VERIFY BEFORE RUNNING (not confirmed from this Mac):
#   1. CHR/POS in the singleVar files are assumed hg38, matching the
#      1000G.EUR.hg38 reference panel already built for the T-cell
#      project's S-LDSC run (BIM_PREFIX below) -- no liftover applied
#      anywhere in the AMSC pipeline (confirmed via fig_adipo_pc1.R,
#      which also merges genotype directly with no liftover step).
# ============================================================
CELLS      <- c("AMSC","SWAT","adipogenic")
EGENE_ROOT <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi"
STEP2_ROOT <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi"
BIM_PREFIX <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/GRCh38/plink_files/1000G.EUR.hg38"
ANNOT_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/amsc/annot"
PMAX       <- 5e-6

# Position of each context within the comma-packed Beta_ge/seBeta_ge/pval_ge
# string, per cell type (1-indexed). Confirmed directly from the user:
#   AMSC:                age,sex,PC_1,PC_2
#   SWAT / adipogenic:   age,sex,PC_1,PC_2,condition1_FFA,condition1_LongTermHypoxia,condition1_LowGlucose
CTX_ORDER <- list(
  AMSC       = c("age","sex","PC_1","PC_2"),
  SWAT       = c("age","sex","PC_1","PC_2","condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose"),
  adipogenic = c("age","sex","PC_1","PC_2","condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose")
)

# eGenes/{cell}/{filename} -> context label used in CTX_ORDER above, OR
# "SKAT" (an extra omnibus/joint test across all interaction contexts,
# present in step3_output but not part of the original per-context design
# -- has its own single-valued pval_ge_SKAT column, handled like MAIN's
# p.value rather than the comma-packed pval_ge). Anything else unrecognized
# returns NA so the caller can skip it with a warning instead of crashing.
# (mirrors the classify() logic already used in plot_amsc_egenes.R)
egene_file_to_context <- function(fname){
  b0 <- sub("_egene\\.tsv$", "", fname)
  if (grepl("^pval_main", b0)) return("MAIN")
  if (b0 == "pval_ge_SKAT") return("SKAT")
  b <- sub("_main$", "", b0)   # e.g. age_main -> age (adipogenic's age file)
  if (b == "PC1") return("PC_1")
  if (b == "PC2") return("PC_2")
  if (b %in% c("age","sex","condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose")) return(b)
  NA_character_   # unrecognized -- caller skips with a warning
}

# List every singleVar file actually present for one cell type ONCE, and
# extract each file's gene name by stripping the known suffix -- robust to
# whatever cis-window size / SAIGE-QTL version is actually on disk (avoids
# hardcoding "cis_window_1000000" / "SAIGEQTL_0.2.5", which silently
# produced 0 matches when the real files used different values).
build_step2_index <- function(cell){
  # Try both names -- step3_output turned out not to be plain "step3", so
  # step2 may similarly be "step2_output" rather than "step2". Whichever
  # exists first wins; if neither does, warn with both paths tried.
  candidates <- file.path(STEP2_ROOT, cell, c("step2_output","step2"))
  dir <- candidates[dir.exists(candidates)][1]
  if (is.na(dir)) {
    warning("no step2 dir for ", cell, " -- tried: ", paste(candidates, collapse=" | "))
    return(character(0))
  }
  cat(sprintf("  [%s] using step2 dir: %s\n", cell, dir))
  all_files <- list.files(dir)
  suffix_re <- paste0("_", cell, "_count_saigeqtl_cis_window_[0-9]+\\.singleVar\\.txt_ge_SAIGEQTL_[0-9.]+$")
  hit <- grepl(suffix_re, all_files)
  genes <- sub(suffix_re, "", all_files[hit])
  idx <- file.path(dir, all_files[hit]); names(idx) <- genes
  cat(sprintf("  [%s] step2 dir: %d total files, %d matched the expected naming pattern\n",
              cell, length(all_files), length(idx)))
  idx
}
# ============================================================
dir.create(ANNOT_DIR, showWarnings=FALSE, recursive=TRUE)

# genes: character vector of eGenes for one (cell, context) pair.
# ctx: context label ("age","sex","PC_1","PC_2","condition1_FFA",...,"MAIN","SKAT").
# step2_idx: named vector from build_step2_index(cell) (gene -> filepath).
sig_snps_for_genes <- function(genes, cell, ctx, step2_idx){
  single_col_ctx <- c(MAIN="p.value", SKAT="pval_ge_SKAT")
  idx <- if (!(ctx %in% names(single_col_ctx))) match(ctx, CTX_ORDER[[cell]]) else NA_integer_
  if (!(ctx %in% names(single_col_ctx)) && is.na(idx))
    stop("context '", ctx, "' not found in CTX_ORDER[['", cell, "']]")
  lst <- list(); nf <- 0
  for (g in genes){
    f <- if (g %in% names(step2_idx)) step2_idx[[g]] else NA_character_
    if (is.na(f) || !file.exists(f)) next
    nf <- nf + 1
    cols_needed <- c("CHR","POS", if (ctx %in% names(single_col_ctx)) single_col_ctx[[ctx]] else "pval_ge")
    dt <- fread(f, select=cols_needed)
    pv <- if (ctx %in% names(single_col_ctx)) {
      dt[[single_col_ctx[[ctx]]]]
    } else {
      vapply(strsplit(dt$pval_ge, ",", fixed=TRUE), function(x) as.numeric(x[idx]), numeric(1))
    }
    hit <- dt[which(pv < PMAX), .(CHR, BP=POS)]
    if (nrow(hit)) lst[[length(lst)+1]] <- hit
  }
  if (!length(lst)) return(list(snps=data.table(CHR=integer(), BP=integer()), n=length(genes), nf=nf))
  list(snps=unique(rbindlist(lst)), n=length(genes), nf=nf)
}

dyn_all <- list(); main_all <- list()
for (cell in CELLS){
  egdir <- file.path(EGENE_ROOT, cell, "step3_output")
  if (!dir.exists(egdir)) { warning("no eGenes dir for ", cell, ": ", egdir); next }
  files <- list.files(egdir, pattern="_egene\\.tsv$")
  cat(sprintf("\n=== %s | %d eGene files ===\n", cell, length(files)))
  step2_idx <- build_step2_index(cell)
  for (fn in files){
    ctx <- egene_file_to_context(fn)
    if (is.na(ctx)) { warning("  skipping unrecognized eGene file: ", cell, "/", fn); next }
    genes <- unique(fread(file.path(egdir, fn))$Gene)
    r <- sig_snps_for_genes(genes, cell, ctx, step2_idx)
    cat(sprintf("  %-11s %-26s | %4d eGenes (%4d files found) | %7d sig SNPs\n",
                cell, ctx, r$n, r$nf, nrow(r$snps)))
    if (ctx == "MAIN") main_all[[cell]] <- r$snps
    else               dyn_all[[paste(cell, ctx)]] <- r$snps   # SKAT pools into dynamic too
  }
}

all_dynamic <- unique(rbindlist(dyn_all))
all_main    <- unique(rbindlist(main_all))
cat(sprintf("\nPOOLED (AMSC+SWAT+Adipocyte): all_dynamic = %d SNPs | all_main = %d SNPs\n",
            nrow(all_dynamic), nrow(all_main)))

annots <- list(all_dynamic=all_dynamic, all_main=all_main)

for (chr in 1:22){
  bim <- fread(paste0(BIM_PREFIX, ".", chr, ".bim"), col.names=c("CHR","SNP","CM","BP","A1","A2"))
  bim_out <- bim[, .(CHR, BP, SNP, CM)]
  for (nm in names(annots)){
    s <- annots[[nm]][CHR==chr]
    out <- copy(bim_out); out[[nm]] <- as.integer(bim$BP %in% s$BP)
    od <- file.path(ANNOT_DIR, nm); dir.create(od, showWarnings=FALSE, recursive=TRUE)
    fwrite(out, file.path(od, paste0(nm, ".", chr, ".annot.gz")), sep="\t", compress="gzip")
  }
  cat(sprintf("Chr %d done (%d bim SNPs)\n", chr, nrow(bim)))
}
cat("\nDone: pooled all_dynamic + all_main annotations ->", ANNOT_DIR, "\n")
