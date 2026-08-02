#!/usr/bin/env Rscript
# =============================================================================
# plot_locus_grid.R  — compact multi-panel locus-zoom grid (reference-style).
#
#   Rscript plot_locus_grid.R  tracks.tsv  GENE  CHR  LEAD  START  END  LD_FILE  OUT
#
# tracks.tsv (one row per panel, in display order):
#   label              type  path                       h4
#   logTG GWAS         gwas  /.../logTG....ma            NA
#   CD8.EM             eqtl  /.../CD8.EM/esd/GCHFR.esd   0.98
#   ...
#
# Small panels in 2 columns, points colored by LD r^2 (LocusZoom palette),
# lead variant = purple diamond, per-panel "H4 = .." label, one shared legend.
# =============================================================================
.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 8) stop("Usage: tracks.tsv GENE CHR LEAD START END LD_FILE OUT")
TRACKS <- a[1]; GENE <- a[2]; CHR <- as.character(a[3]); LEAD <- a[4]
START <- as.integer(a[5]); END <- as.integer(a[6]); LDF <- a[7]; OUT <- a[8]
lead_pos <- as.integer(sub(".*:", "", LEAD))

# ---- LD r2 palette (LocusZoom bins) ----
ld_levels <- c("0.8-1.0","0.6-0.8","0.4-0.6","0.2-0.4","0-0.2")
ld_cols   <- c("0.8-1.0"="#E22F26","0.6-0.8"="#F6A800","0.4-0.6"="#5AAE61",
               "0.2-0.4"="#5BC0EB","0-0.2"="#4358A8")
ld_bin <- function(r2) cut(r2, c(-Inf,.2,.4,.6,.8,Inf),
                           labels=rev(ld_levels), right=FALSE)

# ---- LD map ----
read_ld <- function(f){
  if (is.na(f) || !file.exists(f) || file.info(f)$size==0) return(setNames(numeric(0),character(0)))
  d <- tryCatch(fread(f), error=function(e) NULL); if (is.null(d)||!nrow(d)) return(setNames(numeric(0),character(0)))
  sc <- intersect(c("SNP_B","ID_B","SNP"),names(d))[1]; rc <- intersect(c("R2","r2","UNPHASED_R2"),names(d))[1]
  if (is.na(sc)||is.na(rc)) return(setNames(numeric(0),character(0)))
  r <- suppressWarnings(as.numeric(d[[rc]])); names(r) <- as.character(d[[sc]]); r[is.na(r)] <- 0; r
}
ld <- read_ld(LDF)

attach_ld <- function(d){
  d[, r2 := suppressWarnings(as.numeric(ld[as.character(snp)]))]
  d[is.na(r2), r2 := 0]; d[as.character(snp)==LEAD, r2 := 1]
  d[, ldbin := factor(ld_bin(r2), levels=ld_levels)]; d
}

read_track <- function(path, type){
  if (is.na(path) || !file.exists(path)) return(NULL)
  d <- fread(path); setnames(d, names(d), tolower(names(d)))
  if (type=="gwas"){
    sc <- intersect(c("snp"),names(d))[1]; d <- d[, .(snp=as.character(get(sc)), p=as.numeric(p))]
    d[, c("chr","pos") := tstrsplit(snp, ":", fixed=TRUE, keep=1:2)]
    d[, pos := as.integer(pos)]
    d <- d[chr==CHR]
  } else {
    d <- d[, .(snp=as.character(snp), pos=as.integer(bp), p=as.numeric(p))]
  }
  d <- d[is.finite(pos) & pos>=START & pos<=END & is.finite(p) & p>0]
  if (!nrow(d)) return(NULL)
  d[, logp := -log10(p)]; attach_ld(d)
}

tr <- fread(TRACKS)
# pass 1: read all tracks, then set ONE shared y-axis = global max -log10P
dat <- lapply(seq_len(nrow(tr)), function(i) read_track(tr$path[i], tr$type[i]))
# GWAS keeps its own (tall) y-axis; all eQTL panels share ONE uniform y-axis
tmax <- function(types) max(vapply(seq_along(dat), function(i)
  if (is.null(dat[[i]]) || !(tr$type[i] %in% types)) 0 else max(dat[[i]]$logp), numeric(1)), na.rm=TRUE) * 1.08
gwas_max <- tmax("gwas"); eqtl_max <- tmax("eqtl")
cat(sprintf("y-axis: GWAS 0-%.1f | eQTL (uniform) 0-%.1f\n", gwas_max, eqtl_max))

panels <- list()
for (i in seq_len(nrow(tr))){
  d <- dat[[i]]
  if (is.null(d)) { message("empty: ", tr$label[i]); next }
  ymax <- if (tr$type[i] == "gwas") gwas_max else eqtl_max
  lead_d <- d[as.character(snp)==LEAD]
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
# x-axis label on the last panel(s)
panels[[length(panels)]] <- panels[[length(panels)]] + labs(x=sprintf("chr%s position (Mb)", CHR))

leg <- (ggplot(data.frame(x=ld_levels, y=1), aes(x,y,fill=factor(x,levels=ld_levels))) +
  geom_tile() + scale_fill_manual(values=ld_cols, name=expression(LD~r^2)) +
  theme_void() + theme(legend.position="right"))

design <- (wrap_plots(panels, ncol=2) | leg) + plot_layout(widths=c(1, 0.12)) +
  plot_annotation(title=sprintf("%s  %s:%d", GENE, CHR, lead_pos),
                  theme=theme(plot.title=element_text(size=11, face="bold")))

ncol <- 2; nrow <- ceiling(length(panels)/ncol)
dir.create(dirname(OUT), recursive=TRUE, showWarnings=FALSE)
ggsave(paste0(OUT,".pdf"), design, width=6.2, height=1.7*nrow+0.4, bg="white")
ggsave(paste0(OUT,".png"), design, width=6.2, height=1.7*nrow+0.4, dpi=300, bg="white")
cat(sprintf("Saved %s.pdf/.png  (%d panels)\n", OUT, length(panels)))
