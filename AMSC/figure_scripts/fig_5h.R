#!/usr/bin/env Rscript
# =============================================================================
# plot_locus_grid_amsc.R -- same rendering style as the T-cell manuscript's
# plot_locus_grid.R (LD-colored points, purple diamond lead, closed boxed
# frame, shared eQTL y-axis, per-panel PP.H4 label), adapted for the AMSC
# project's own file formats instead of .ma/.esd:
#   - gwas_amsc: comma-delimited CSV with quoted fields (SNP,A1,A2,BETA,P,
#     chrbpa1a2_hg38) -- chr/pos parsed out of chrbpa1a2_hg38.
#   - eqtl_amsc: tab-delimited SAIGE-QTL singleVar file (CHR,POS given
#     directly; p either the single p.value column for a static/"main"
#     context, or picked out of the comma-packed pval_ge column at the
#     position matching `context` in that cell type's fixed order).
#
# LD is matched by POSITION, not SNP string -- the AMSC GWAS uses rsIDs
# while the eQTL file uses chr:pos:a1:a2 IDs, so position is the only join
# key common to both. LD file = plink --r2 standard output
# (CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2), from make_ld_amsc.sh.
#
#   Rscript plot_locus_grid_amsc.R  tracks.tsv  GENE  CHR  LEAD  START  END  LD_FILE  OUT
#
# tracks.tsv (tab-separated), one row per panel:
#   label type path h4 cell context
#   T2D          gwas_amsc  /.../t2d_....txt.modified                    NA   NA          NA
#   G x Hypoxia  eqtl_amsc  /.../MARK3_adipogenic_...singleVar...        0.88 adipogenic  condition1_LongTermHypoxia
# =============================================================================
.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 8) stop("Usage: tracks.tsv GENE CHR LEAD START END LD_FILE OUT")
TRACKS <- a[1]; GENE <- a[2]; CHR <- as.character(a[3]); LEAD <- a[4]
START <- as.integer(a[5]); END <- as.integer(a[6]); LDF <- a[7]; OUT <- a[8]
lead_pos <- as.integer(sub(".*:", "", LEAD))

# ---- LD r2 palette (LocusZoom bins) -- identical to plot_locus_grid.R ----
ld_levels <- c("0.8-1.0","0.6-0.8","0.4-0.6","0.2-0.4","0-0.2")
ld_cols   <- c("0.8-1.0"="#E22F26","0.6-0.8"="#F6A800","0.4-0.6"="#5AAE61",
               "0.2-0.4"="#5BC0EB","0-0.2"="#4358A8")
ld_bin <- function(r2) cut(r2, c(-Inf,.2,.4,.6,.8,Inf),
                           labels=rev(ld_levels), right=FALSE)

# ---- context order per cell type (comma-packed pval_ge column order) ----
CTX_ORDER <- list(
  AMSC       = c("age","sex","PC_1","PC_2"),
  SWAT       = c("age","sex","PC_1","PC_2","condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose"),
  adipogenic = c("age","sex","PC_1","PC_2","condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose")
)

# ---- LD map, keyed by BP (position), not SNP string ----
read_ld <- function(f){
  if (is.na(f) || !file.exists(f) || file.info(f)$size==0) return(setNames(numeric(0), character(0)))
  d <- tryCatch(fread(f), error=function(e) NULL)
  if (is.null(d) || !nrow(d)) return(setNames(numeric(0), character(0)))
  bpc <- intersect(c("BP_B","BP","POS"), names(d))[1]
  rc  <- intersect(c("R2","r2","UNPHASED_R2"), names(d))[1]
  if (is.na(bpc) || is.na(rc)) return(setNames(numeric(0), character(0)))
  r <- suppressWarnings(as.numeric(d[[rc]])); names(r) <- as.character(d[[bpc]]); r[is.na(r)] <- 0; r
}
ld <- read_ld(LDF)

attach_ld <- function(d){
  d[, r2 := suppressWarnings(as.numeric(ld[as.character(pos)]))]
  d[is.na(r2), r2 := 0]; d[pos==lead_pos, r2 := 1]
  d[, ldbin := factor(ld_bin(r2), levels=ld_levels)]; d
}

read_track_gwas_amsc <- function(path){
  d <- fread(path)  # comma-delimited, quoted fields -- fread auto-detects both
  d <- d[!is.na(SNP) & SNP != ""]
  d[, c("chr","pos") := tstrsplit(chrbpa1a2_hg38, ":", fixed=TRUE, keep=1:2)]
  d[, pos := as.integer(pos)]
  d <- d[chr==CHR & is.finite(pos) & pos>=START & pos<=END]
  d <- d[, .(snp=SNP, pos, p=as.numeric(P))]
  d <- d[is.finite(p) & p>0]
  if (!nrow(d)) return(NULL)
  d[, logp := -log10(p)]; attach_ld(d)
}

read_track_eqtl_amsc <- function(path, cell, context){
  d <- fread(path)
  d <- d[CHR==as.integer(CHR) & POS>=START & POS<=END]
  if (!nrow(d)) return(NULL)
  is_main <- is.na(context) || context=="" || tolower(context)=="main"
  if (is_main) {
    pv <- d$p.value
  } else {
    idx <- match(context, CTX_ORDER[[cell]])
    if (is.na(idx)) stop("context '", context, "' not in CTX_ORDER[['", cell, "']]")
    pv <- vapply(strsplit(d$pval_ge, ",", fixed=TRUE), function(x) as.numeric(x[idx]), numeric(1))
  }
  d <- d[, .(snp=MarkerID, pos=POS, p=pv)]
  d <- d[is.finite(p) & p>0]
  if (!nrow(d)) return(NULL)
  d[, logp := -log10(p)]; attach_ld(d)
}

tr <- fread(TRACKS)
dat <- lapply(seq_len(nrow(tr)), function(i){
  if (tr$type[i] == "gwas_amsc") read_track_gwas_amsc(tr$path[i])
  else if (tr$type[i] == "eqtl_amsc") read_track_eqtl_amsc(tr$path[i], tr$cell[i], tr$context[i])
  else stop("unknown track type: ", tr$type[i])
})

# GWAS keeps its own (tall) y-axis; all eQTL panels share ONE uniform y-axis
tmax <- function(types) max(vapply(seq_along(dat), function(i)
  if (is.null(dat[[i]]) || !(tr$type[i] %in% types)) 0 else max(dat[[i]]$logp), numeric(1)), na.rm=TRUE) * 1.08
gwas_max <- tmax("gwas_amsc"); eqtl_max <- tmax("eqtl_amsc")
cat(sprintf("y-axis: GWAS 0-%.1f | eQTL (uniform) 0-%.1f\n", gwas_max, eqtl_max))

panels <- list()
for (i in seq_len(nrow(tr))){
  d <- dat[[i]]
  if (is.null(d)) { message("empty: ", tr$label[i]); next }
  ymax <- if (tr$type[i] == "gwas_amsc") gwas_max else eqtl_max
  lead_d <- d[pos==lead_pos]
  h4 <- tr$h4[i]; h4lab <- if (!is.na(h4) && h4!="NA") sprintf("PP.H4 = %.2f", as.numeric(h4)) else NULL
  p <- ggplot(d, aes(pos/1e6, logp)) +
    geom_point(aes(fill=ldbin), shape=21, color="black", size=1.6, stroke=0.18) +
    scale_fill_manual(values=ld_cols, drop=FALSE, name=expression(LD~r^2)) +
    { if (nrow(lead_d)) geom_point(data=lead_d, aes(pos/1e6, logp), shape=23,
            fill="#7D26CD", color="black", size=2.6, stroke=0.3) } +
    annotate("text", x=START/1e6, y=ymax, label=tr$label[i], hjust=0, vjust=1,
             size=3.1, fontface="bold", color="grey20") +
    { if (!is.null(h4lab)) annotate("text", x=START/1e6, y=ymax*0.88, label=h4lab,
             hjust=0, vjust=1, size=2.8, color="#A8527E") } +
    coord_cartesian(ylim=c(0, ymax), xlim=c(START/1e6, END/1e6)) +
    labs(x=NULL, y=expression(-log[10]*P)) +
    theme_classic(base_size=9) +
    theme(axis.text=element_text(color="black"), legend.position="none",
          panel.border=element_rect(color="black", fill=NA, linewidth=0.7),
          axis.line=element_blank(),
          plot.margin=margin(3,5,3,3))
  panels[[length(panels)+1]] <- p
}
panels[[length(panels)]] <- panels[[length(panels)]] + labs(x=sprintf("chr%s position (Mb)", CHR))

leg <- (ggplot(data.frame(x=ld_levels, y=1), aes(x,y,fill=factor(x,levels=ld_levels))) +
  geom_tile() + scale_fill_manual(values=ld_cols, name=expression(LD~r^2)) +
  theme_void() + theme(legend.position="right"))

design <- (wrap_plots(panels, ncol=2) | leg) + plot_layout(widths=c(1, 0.12)) +
  plot_annotation(title=sprintf("%s  chr%s:%d", GENE, CHR, lead_pos),
                  theme=theme(plot.title=element_text(size=11, face="bold")))

ncol <- 2; nrow <- ceiling(length(panels)/ncol)
dir.create(dirname(OUT), recursive=TRUE, showWarnings=FALSE)
ggsave(paste0(OUT,".pdf"), design, width=6.2, height=1.7*nrow+0.4, bg="white")
ggsave(paste0(OUT,".png"), design, width=6.2, height=1.7*nrow+0.4, dpi=300, bg="white")
cat(sprintf("Saved %s.pdf/.png  (%d panels)\n", OUT, length(panels)))
