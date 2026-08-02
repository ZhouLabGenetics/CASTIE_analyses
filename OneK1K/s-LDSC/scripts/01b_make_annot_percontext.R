#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# Per-context S-LDSC annotations (one per T-cell context), WHOLE cis-window.
# Each context's eGenes -> all their cis-SNP positions -> one 0/1 annotation.
# (Whole window, NOT p-filtered: per-context needs the window SNPs for power;
#  marginal enrichment vs baseline, each context run separately.)
CELL       <- "t_all"
EGENE_DIR  <- sprintf("/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results/%s/step3", CELL)
ESD_BASE   <- sprintf("/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/finngen_ukb_meta_results/%s/besd", CELL)
BIM_PREFIX <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/GRCh38/plink_files/1000G.EUR.hg38"
ANNOT_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/annot_percontext"
# exclude non-cell-state contexts? keep all interaction contexts; drop main + CCT
EXCLUDE    <- c("CCT")
dir.create(ANNOT_DIR, showWarnings=FALSE, recursive=TRUE)

read_genes <- function(f){ x<-trimws(readLines(f)); x<-x[x!=""]
  if(length(x) && tolower(x[1]) %in% c("gene","genes","x","v1")) x<-x[-1]; unique(x) }
esd_snps <- function(genes, esd_dir){           # WHOLE cis-window (no p filter)
  lst<-list()
  for(g in genes){ f<-file.path(esd_dir,paste0(g,".esd")); if(!file.exists(f))next
    lst[[length(lst)+1]]<-fread(f,select=c("Chr","Bp")) }
  if(!length(lst)) return(data.table(CHR=integer(),BP=integer()))
  s<-unique(rbindlist(lst)); setnames(s,c("Chr","Bp"),c("CHR","BP")); s
}

files <- list.files(EGENE_DIR, pattern="_egene_genes\\.txt$")
ctx_files <- files[!grepl("^pval_", files) & !grepl(paste(EXCLUDE,collapse="|"), files, ignore.case=TRUE)]
contexts <- sub("_egene_genes\\.txt$", "", ctx_files)
cat("Contexts:", length(contexts), "->", paste(contexts, collapse=", "), "\n")

snp_sets <- list()
for(ctx in contexts){
  s <- esd_snps(read_genes(file.path(EGENE_DIR, paste0(ctx,"_egene_genes.txt"))), file.path(ESD_BASE, ctx, "esd"))
  cat(sprintf("  %-15s | %8d cis-window SNPs\n", ctx, nrow(s)))
  snp_sets[[ctx]] <- s
}

for(chr in 1:22){
  bim <- fread(paste0(BIM_PREFIX,".",chr,".bim"), col.names=c("CHR","SNP","CM","BP","A1","A2"))
  bim_out <- bim[,.(CHR,BP,SNP,CM)]
  for(ctx in names(snp_sets)){
    s <- snp_sets[[ctx]][CHR==chr]
    out <- copy(bim_out); out[[ctx]] <- as.integer(bim$BP %in% s$BP)
    od <- file.path(ANNOT_DIR, ctx); dir.create(od, showWarnings=FALSE, recursive=TRUE)
    fwrite(out, file.path(od, paste0(ctx,".",chr,".annot.gz")), sep="\t", compress="gzip")
  }
  cat(sprintf("Chr %d done\n", chr))
}
# write context list for downstream scripts
writeLines(contexts, "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/inputs/percontext_list.txt")
cat("\nDone. Per-context annotations ->", ANNOT_DIR, "\n")
