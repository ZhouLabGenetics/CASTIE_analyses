#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# ============================================================
# Build two S-LDSC annotations, POOLED ACROSS ALL CELL TYPES:
#   all_dynamic = union of significant cis-eQTL SNPs of all DYNAMIC (context) eGenes
#   all_main    = union of significant cis-eQTL SNPs of all MAIN-effect eGenes
#
# Per cell type:
#   eGene lists : {EGENE_ROOT}/{cell}/step3/{context}_egene_genes.txt  (dynamic)
#                 {EGENE_ROOT}/{cell}/step3/pval_main_egene_genes.txt   (main)
#   cis-SNPs    : {ESD_ROOT}/{cell}/besd/{context}/esd/{gene}.esd
# Only SNPs with eQTL p < PMAX are kept (tags signal, not whole cis-window).
# ============================================================
CELLS      <- c("t_all","b_all","mono","nk","nk_r","dc","plasma")
EGENE_ROOT <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results"
ESD_ROOT   <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/finngen_ukb_meta_results"
BIM_PREFIX <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/GRCh38/plink_files/1000G.EUR.hg38"
ANNOT_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/annot"
PMAX       <- 5e-6
# ============================================================
dir.create(ANNOT_DIR, showWarnings=FALSE, recursive=TRUE)

read_genes <- function(f){
  x <- trimws(readLines(f)); x <- x[x!=""]
  if (length(x) && tolower(x[1]) %in% c("gene","genes","x","v1")) x <- x[-1]
  unique(x)
}
esd_snps <- function(genes, esd_dir){
  lst <- list(); nf <- 0
  for (g in genes){
    f <- file.path(esd_dir, paste0(g, ".esd"))
    if (!file.exists(f)) next
    e <- fread(f, select=c("Chr","Bp","p")); e <- e[p < PMAX]
    if (nrow(e)) lst[[length(lst)+1]] <- e[, .(Chr, Bp)]
    nf <- nf+1
  }
  if (!length(lst)) return(list(snps=data.table(Chr=integer(),Bp=integer()), n=length(genes), nf=nf))
  list(snps=unique(rbindlist(lst)), n=length(genes), nf=nf)
}

dyn_all <- list(); main_all <- list()
for (cell in CELLS){
  egdir   <- file.path(EGENE_ROOT, cell, "step3")
  esdbase <- file.path(ESD_ROOT, cell, "besd")
  if (!dir.exists(egdir)) { warning("no step3 dir for ", cell); next }
  files <- list.files(egdir, pattern="_egene_genes\\.txt$")
  dynf  <- files[!grepl("^pval_", files) & !grepl("CCT", files, ignore.case=TRUE)]
  cat(sprintf("\n=== %s | %d dynamic context files ===\n", cell, length(dynf)))
  for (f in dynf){
    ctx <- sub("_egene_genes\\.txt$", "", f)
    r <- esd_snps(read_genes(file.path(egdir, f)), file.path(esdbase, ctx, "esd"))
    cat(sprintf("  %-8s %-15s | %4d eGenes (%4d esd) | %7d sig SNPs\n", cell, ctx, r$n, r$nf, nrow(r$snps)))
    dyn_all[[paste(cell,ctx)]] <- r$snps
  }
  mf <- file.path(egdir, "pval_main_egene_genes.txt")
  if (file.exists(mf)){
    rm_ <- esd_snps(read_genes(mf), file.path(esdbase, "main", "esd"))
    cat(sprintf("  %-8s %-15s | %4d eGenes (%4d esd) | %7d sig SNPs\n", cell, "MAIN", rm_$n, rm_$nf, nrow(rm_$snps)))
    main_all[[cell]] <- rm_$snps
  } else warning("no main eGene file for ", cell)
}

all_dynamic <- unique(rbindlist(dyn_all));  setnames(all_dynamic, c("Chr","Bp"), c("CHR","BP"))
all_main    <- unique(rbindlist(main_all)); setnames(all_main,    c("Chr","Bp"), c("CHR","BP"))
cat(sprintf("\nPOOLED: all_dynamic = %d SNPs | all_main = %d SNPs\n", nrow(all_dynamic), nrow(all_main)))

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
