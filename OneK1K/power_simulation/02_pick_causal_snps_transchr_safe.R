#!/usr/bin/env Rscript
# 02_pick_causal_snps_transchr_safe.R
#
# CellRegMap-style causal SNP–gene pairing:
#  - For each gene, pick ONE SNP from a DIFFERENT chromosome (trans-by-chromosome),
#    to avoid confounding with real cis-eQTL already present in y_base.
#  - Prefer MAF in [maf_pick_min, maf_pick_max]; otherwise fall back to any SNP with maf >= maf_min.
#
# Writes:
#   <out_dir>/causal_snp_per_gene.tsv.gz        (one SNP per successful gene)
#   <out_dir>/causal_snps.list                  (unique causal SNPs)
#   <out_dir>/failed_genes_no_location.txt
#   <out_dir>/failed_genes_no_snp_candidates.txt
#
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
getArg <- function(k, default=NULL) {
  hit <- grep(paste0("^--", k, "="), args, value=TRUE)
  if (length(hit)) sub(paste0("^--", k, "="), "", hit[1]) else default
}

gene_location_path <- getArg("gene_location")
genes_path         <- getArg("genes")
bim_path           <- getArg("bim")
freq_path          <- getArg("freq")
out_dir            <- getArg("out_dir", "1_prepared")

maf_min      <- as.numeric(getArg("maf_min", "0.05"))
maf_pick_min <- as.numeric(getArg("maf_pick_min", "0.10"))
maf_pick_max <- as.numeric(getArg("maf_pick_max", "0.40"))
seed         <- as.integer(getArg("seed", "42"))

# Optional: avoid reusing SNPs across genes (default TRUE)
avoid_reuse  <- tolower(getArg("avoid_reuse", "true")) %in% c("true","t","1","yes","y")

# Optional: limit SNP pool to autosomes 1-22 (default TRUE)
autosomes_only <- tolower(getArg("autosomes_only", "true")) %in% c("true","t","1","yes","y")

set.seed(seed)
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

if (any(is.null(c(gene_location_path, genes_path, bim_path, freq_path)))) {
  stop("Missing required args. Need --gene_location --genes --bim --freq (and optionally --out_dir)")
}

genes <- fread(genes_path, header=FALSE)[[1]]

# Gene locations
gl <- fread(gene_location_path)
need_cols <- c("gene_name","seqid","start","end","strand")
if (!all(need_cols %in% names(gl))) {
  stop("gene_location must contain columns: gene_name, seqid, start, end, strand")
}
gl[, chr := sub("^chr", "", as.character(seqid))]
setkey(gl, gene_name)

# BIM
bim <- fread(bim_path, header=FALSE)
setnames(bim, c("chr","snp","cm","bp","a1","a2"))
bim[, chr := sub("^chr", "", as.character(chr))]

if (autosomes_only) {
  bim <- bim[chr %in% as.character(1:22)]
}

# FREQ (PLINK --freq)
fq <- fread(freq_path)
if (!("MAF" %in% names(fq))) stop("freq file must contain MAF column (PLINK1.9 --freq).")
if ("SNP" %in% names(fq)) setnames(fq, "SNP", "snp")
fq <- fq[, .(snp, maf=as.numeric(MAF))]

# Merge MAF into BIM
bim <- merge(bim, fq, by="snp", all.x=TRUE)
bim_c <- bim[!is.na(maf) & maf >= maf_min]

if (nrow(bim_c) == 0L) stop("No SNPs left after maf_min filtering. Check --maf_min / freq file.")

failed_no_loc <- character()
failed_no_snp <- character()
causal_list <- list()

used_snps <- new.env(hash=TRUE, parent=emptyenv())

for (g in genes) {
  row <- gl[.(g)]
  if (nrow(row) == 0L) {
    failed_no_loc <- c(failed_no_loc, g)
    next
  }

  chr_g <- as.character(row$chr[1])
  if (!nzchar(chr_g) || is.na(chr_g)) {
    failed_no_loc <- c(failed_no_loc, g)
    next
  }

  # Candidate SNPs are from DIFFERENT chromosome than gene
  cand <- bim_c[chr != chr_g]

  # Optional: avoid reusing the same SNP across genes
  if (avoid_reuse) {
    # For speed, only filter if we have used something
    if (length(ls(used_snps)) > 0) {
      cand <- cand[!(snp %in% ls(used_snps))]
    }
  }

  # Prefer MAF window
  cand_pick <- cand[maf >= maf_pick_min & maf <= maf_pick_max]
  if (nrow(cand_pick) == 0L) cand_pick <- cand

  if (nrow(cand_pick) == 0L) {
    failed_no_snp <- c(failed_no_snp, g)
    next
  }

  pick <- cand_pick[sample.int(nrow(cand_pick), 1)]

  if (avoid_reuse) assign(pick$snp, TRUE, envir=used_snps)

  causal_list[[length(causal_list) + 1]] <- data.table(
    gene     = g,
    gene_chr = chr_g,
    snp      = pick$snp,
    chr      = pick$chr,
    bp       = pick$bp,
    a1       = pick$a1,
    a2       = pick$a2,
    maf      = pick$maf
  )
}

# Write failures
if (length(failed_no_loc)) {
  fwrite(data.table(gene=failed_no_loc),
         file.path(out_dir, "failed_genes_no_location.txt"),
         col.names=FALSE, sep="\t")
} else {
  fwrite(data.table(gene=character()),
         file.path(out_dir, "failed_genes_no_location.txt"),
         col.names=FALSE, sep="\t")
}

if (length(failed_no_snp)) {
  fwrite(data.table(gene=failed_no_snp),
         file.path(out_dir, "failed_genes_no_snp_candidates.txt"),
         col.names=FALSE, sep="\t")
} else {
  fwrite(data.table(gene=character()),
         file.path(out_dir, "failed_genes_no_snp_candidates.txt"),
         col.names=FALSE, sep="\t")
}

# Write successful outputs
if (length(causal_list)) {
  causal_dt <- rbindlist(causal_list)

  # One row per gene by construction, but enforce just in case
  causal_dt <- causal_dt[, .SD[1], by=gene]

  fwrite(causal_dt, file.path(out_dir, "causal_snp_per_gene.tsv.gz"), sep="\t")

  fwrite(unique(causal_dt[, .(snp)]),
         file.path(out_dir, "causal_snps.list"),
         sep="\t", col.names=FALSE)
} else {
  fwrite(data.table(gene=character(), gene_chr=character(), snp=character(), chr=character(),
                    bp=integer(), a1=character(), a2=character(), maf=numeric()),
         file.path(out_dir, "causal_snp_per_gene.tsv.gz"), sep="\t")
  fwrite(data.table(snp=character()),
         file.path(out_dir, "causal_snps.list"), col.names=FALSE, sep="\t")
}

cat("Done.\n",
    "Genes total: ", length(genes), "\n",
    "No location: ", length(failed_no_loc), "\n",
    "No SNP candidates: ", length(failed_no_snp), "\n",
    "Successful: ", length(causal_list), "\n",
    "avoid_reuse: ", avoid_reuse, "\n",
    "autosomes_only: ", autosomes_only, "\n",
    "MAF min: ", maf_min, " ; pick window: [", maf_pick_min, ", ", maf_pick_max, "]\n",
    sep="")
