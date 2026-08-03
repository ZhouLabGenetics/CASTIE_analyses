#!/usr/bin/env Rscript
# =============================================================================
# amsc_allelic_effect.R  <GENE> <CHR:POS> [CONTEXT]
#
# Cell-level allelic effect of a variant on the AMSC adipocyte UMAP, coloured by
#   beta_cell = beta_G + (beta_GxC / sd(context)) * context
# The /sd(context) is the z-score back-transform: CAST z-scored the continuous
# context (ePC1/ePC2/age), so Beta_ge is per-SD; dividing by sd(context) puts it
# back on the raw context scale before multiplying by each cell's raw value.
# (Only valid for continuous z-scored contexts, i.e. PC_1/PC_2/age — NOT the
#  0/1 condition dummies, which are not standardised.)
#
# Adapted from the OneK1K t_all_allelic_effect.R. Two UMAP dims = umaprpca_1/2.
#
# Example:
#   Rscript amsc_allelic_effect.R DBI 2:119361188 PC_1
# =============================================================================
.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))
Sys.setenv(TMPDIR = "/humgen/atgu1/fin/cliu/tmp", XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp")
if (!dir.exists(Sys.getenv("TMPDIR"))) dir.create(Sys.getenv("TMPDIR"), recursive = TRUE)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scales) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript amsc_allelic_effect.R <GENE> <CHR:POS> [CONTEXT=PC_1]")
gene       <- args[1]
snp_chrpos <- args[2]
context    <- if (length(args) >= 3) args[3] else "PC_1"

# ---- tunables ----
color_anchor <- "spread"            # "spread" | "betaG"
clip_q <- 0.99; sig_q <- 0.90; bg_keep <- 100000
bg_size <- 0.35; bg_alpha <- 0.45; fg_size <- 0.70; fg_alpha <- 0.95; side_min <- 0.05

# ---- paths (AMSC adipogenic) ----
# small coords file (barcode, umaprpca_1/2, PC_1, PC_2) — this plot only needs
# UMAP + context, so avoid the 249MB 27k-column merged file (fread parses ALL of it).
pheno_tsv  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/plots/adipocytes/ePC/amsc_adipogenic_umap_ePC_coords.tsv.gz"
step2_path <- sprintf("/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step2_output/%s_adipogenic_count_saigeqtl_cis_window_1000000.singleVar.txt_ge_SAIGEQTL_0.2.5", gene)
out_base_dir <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/plots/adipocytes/ePC/allelic_effect"

# ---- Beta_ge interaction order (AMSC dynamicCovarColList) ----
context_order <- c("age","sex","PC_1","PC_2",
                   "condition1_FFA","condition1_LongTermHypoxia","condition1_LowGlucose")
if (!context %in% context_order)
  stop("Context '", context, "' not in Beta_ge order:\n  ", paste(context_order, collapse=", "))
context_idx <- match(context, context_order)

# ---- read phenotype/coords (resolve UMAP + context col names) ----
if (!file.exists(pheno_tsv)) stop("pheno file not found: ", pheno_tsv)
hdr <- names(fread(pheno_tsv, nrows = 0))
resolve <- function(nm) { for (c in c(nm, paste0(nm,".x"), paste0(nm,".y"))) if (c %in% hdr) return(c); NA_character_ }
uxa <- resolve("umaprpca_1"); uya <- resolve("umaprpca_2"); cxa <- resolve(context)
if (any(is.na(c(uxa, uya, cxa))))
  stop("missing column(s): ", paste(c("umaprpca_1","umaprpca_2",context)[is.na(c(uxa,uya,cxa))], collapse=", "),
       "\navailable umap/PC cols: ", paste(grep("umaprpca|PC_", hdr, value=TRUE), collapse=", "))
pheno <- fread(pheno_tsv, select = c(uxa, uya, cxa))
setnames(pheno, c(uxa, uya, cxa), c("UMAP1","UMAP2","ctx"))
pheno[, `:=`(UMAP1=as.numeric(UMAP1), UMAP2=as.numeric(UMAP2), ctx=as.numeric(ctx))]
pheno <- pheno[is.finite(UMAP1) & is.finite(UMAP2) & is.finite(ctx)]
if (!nrow(pheno)) stop("no cells with finite UMAP/context.")

# ---- read eQTL, extract beta_G and beta_GxC for this variant ----
if (!file.exists(step2_path)) stop("eQTL file not found: ", step2_path)
s2 <- fread(step2_path)
s2[, MarkerID_chrpos := sub("^([^:]+:[0-9]+):.*$", "\\1", MarkerID)]
fd <- s2[MarkerID_chrpos == snp_chrpos]
if (!nrow(fd)) stop("SNP ", snp_chrpos, " not found for ", gene)
if (nrow(fd) > 1) { message("multiple markers matched; using first: ", fd$MarkerID[1]); fd <- fd[1] }
matched_marker <- fd$MarkerID[1]
beta_G   <- as.numeric(fd$BETA[1])
beta_ge  <- as.numeric(strsplit(fd$Beta_ge[1], ",")[[1]])
if (length(beta_ge) < length(context_order)) stop("Beta_ge has ", length(beta_ge), " values; expected ", length(context_order))
beta_GxC <- beta_ge[context_idx]
if (is.na(beta_G) || is.na(beta_GxC)) stop("beta_G or beta_GxC is NA.")

# ---- z-score back-transform + cell-level effect ----
sd_ctx <- sd(pheno$ctx, na.rm = TRUE)
if (is.na(sd_ctx) || sd_ctx == 0) stop("sd(context) is NA/0.")
pheno[, cell_level_beta := beta_G + (beta_GxC / sd_ctx) * ctx]
pheno[, dev := cell_level_beta - beta_G][, abs_dev := abs(dev)]
direction <- sign(beta_GxC)

# ---- palette: same as the OneK1K T-cell allelic-effect plot ----
full_cols    <- c("#B8C9DE","#b7dce8","#d8e6d2","beige","#d9b3c9","#b76aa5","darkmagenta")
blue_cols    <- full_cols[1:3]; center_col <- full_cols[4]; magenta_cols <- full_cols[5:7]

if (color_anchor == "spread") {
  min_val <- as.numeric(quantile(pheno$cell_level_beta, 1-clip_q, na.rm=TRUE))
  max_val <- as.numeric(quantile(pheno$cell_level_beta, clip_q,   na.rm=TRUE))
  if (!is.finite(min_val) || !is.finite(max_val) || min_val>=max_val) { rng<-range(pheno$cell_level_beta,na.rm=TRUE); min_val<-rng[1]; max_val<-rng[2] }
  if (min_val==max_val) { min_val<-min_val-1e-6; max_val<-max_val+1e-6 }
  pal_cols <- full_cols; scale_mode <- "spread"
} else {
  lo<-as.numeric(quantile(pheno$dev,1-clip_q,na.rm=TRUE)); hi<-as.numeric(quantile(pheno$dev,clip_q,na.rm=TRUE))
  pos<-max(hi,0); neg<-max(-lo,0); if (pos==0&&neg==0){pos<-1e-6;neg<-1e-6}
  ratio<-min(pos,neg)/max(pos,neg); two<-is.finite(ratio)&&ratio>=side_min
  if (two){hw<-max(pos,neg);min_val<-beta_G-hw;max_val<-beta_G+hw;pal_cols<-full_cols;scale_mode<-"betaG-two-sided"}
  else if (pos>=neg){min_val<-beta_G;max_val<-beta_G+pos;pal_cols<-c(center_col,magenta_cols);scale_mode<-"betaG-positive-only"}
  else {min_val<-beta_G-neg;max_val<-beta_G;pal_cols<-c(blue_cols,center_col);scale_mode<-"betaG-negative-only"}
}
pheno[, cell_level_beta_disp := pmin(pmax(cell_level_beta, min_val), max_val)]
brks <- sort(unique(c(min_val, beta_G, max_val))); brks <- brks[brks>=min_val & brks<=max_val]

# ---- significant (large |deviation|) vs background ----
sig_cut <- as.numeric(quantile(pheno$abs_dev, sig_q, na.rm=TRUE))
pheno[, is_sig := abs_dev >= sig_cut]
fg <- pheno[is_sig==TRUE]; bg <- pheno[is_sig==FALSE]
set.seed(1); if (nrow(bg) > bg_keep) bg <- bg[sample(.N, bg_keep)]
setorder(bg, abs_dev); setorder(fg, abs_dev)

# ---- plot ----
p <- ggplot(mapping = aes(UMAP1, UMAP2, color = cell_level_beta_disp)) +
  geom_point(data = bg, size = bg_size, alpha = bg_alpha) +
  geom_point(data = fg, size = fg_size, alpha = fg_alpha) +
  scale_color_gradientn(colors = pal_cols, limits = c(min_val, max_val), oob = scales::squish,
    breaks = brks, labels = sprintf("%.3f", brks),
    guide = guide_colorbar(direction="horizontal", barwidth=10, barheight=1, title.position="top",
      title.hjust=0.5, label.position="bottom", frame.colour="black", ticks.colour="black", nbin=300)) +
  labs(title = paste0(gene, ", ", matched_marker, "  G x ", context, " cell-level allelic effect"),
       color = bquote("Allelic effect, " ~ beta[G] == .(sprintf("%.3f", beta_G))),
       x = "UMAP1", y = "UMAP2") +
  theme_classic() +
  theme(legend.position="top", legend.direction="horizontal",
        legend.title=element_text(size=10, face="bold"), legend.text=element_text(size=10),
        plot.title=element_text(size=14, face="bold"), axis.text=element_text(size=12, face="bold"),
        axis.title=element_text(size=13, face="bold"),
        panel.border=element_rect(color="black", fill=NA, linewidth=1))

out_dir <- file.path(out_base_dir, context); dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
outp <- file.path(out_dir, sprintf("allelic_effect_%s_%s_%s", gene, gsub(":","_",snp_chrpos), gsub("[^A-Za-z0-9_.-]","_",context)))
ggsave(paste0(outp,".pdf"), p, width=8, height=8, dpi=300, bg="white")
ggsave(paste0(outp,".png"), p, width=8, height=8, dpi=300, bg="white")

message("saved: ", outp, ".pdf/.png")
message("gene=", gene, " marker=", matched_marker, " context=", context, " (idx ", context_idx, ")")
message("beta_G=", signif(beta_G,4), " beta_GxC=", signif(beta_GxC,4), " sd(ctx)=", signif(sd_ctx,4),
        " direction=", direction)
message("scale_mode=", scale_mode, " limits=", signif(min_val,4), "/", signif(max_val,4),
        " | n=", nrow(pheno), " sig=", nrow(fg))
