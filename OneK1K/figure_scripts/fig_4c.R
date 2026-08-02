#!/usr/bin/env Rscript

# ============================================================
# Personal R library and temp/cache directory
# ============================================================

.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))

Sys.setenv(
  TMPDIR = "/humgen/atgu1/fin/cliu/tmp",
  XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp"
)

if (!dir.exists(Sys.getenv("TMPDIR"))) {
  dir.create(Sys.getenv("TMPDIR"), recursive = TRUE)
}

# ============================================================
# Libraries
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ============================================================
# Usage:
#   Rscript t_all_allelic_effect.R <GENE> <CHR:POS> <CONTEXT>
#
# Example:
#   Rscript t_all_allelic_effect.R CCDC109B 17:12345678 CD4.Naive
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript t_all_allelic_effect.R <GENE> <CHR:POS> <CONTEXT>")
}

gene <- args[1]
snp_chrpos <- args[2]
context <- args[3]

# ============================================================
# Tunable knobs
# ============================================================

# Color anchoring:
#   "spread" = full blue..beige..magenta palette stretched across the
#              observed effect range.
#   "betaG"  = beige fixed on beta_G.
color_anchor <- "spread"

clip_q     <- 0.99
sig_q      <- 0.90
bg_keep    <- 100000
pt_size    <- 0.50   # uniform point size (FeaturePlot style)
pt_alpha   <- 0.85
side_min   <- 0.05

# ============================================================
# Paths
# ============================================================

pheno_tsv <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/phenofile/0430/t_all.tsv"

step2_path <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results/t_all/step2/",
  gene,
  "_t_all_count_cis_window_1000000_0.2.5.7.txt"
)

out_base_dir <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results/manuscript/plot"

# ============================================================
# Interaction beta order in Beta_ge
# ============================================================

context_order <- c(
  "age",
  "sex",
  "CD4.Naive",
  "CD4.CM",
  "Th1.Like",
  "Th2.Resting",
  "Th2.Activated",
  "Th17.Activated",
  "Th22",
  "Tfh.1",
  "Tfh.2",
  "Tph",
  "CD8.EM",
  "CD8.Trm",
  "TEMRA",
  "MAIT",
  "Cytotoxic",
  "Exhaustion",
  "CellCycle.S",
  "CellCycle.G2M"
)

if (!context %in% context_order) {
  stop(
    paste0(
      "Context '", context, "' is not in Beta_ge interaction order.\n",
      "Allowed contexts are:\n",
      paste(context_order, collapse = ", ")
    )
  )
}

context_idx <- match(context, context_order)

# ============================================================
# R-only helper: read selected columns from a wide TSV
# ============================================================

read_tsv_pheno <- function(tsv_file, cols_needed) {
  if (!file.exists(tsv_file)) {
    stop("tsv file does not exist: ", tsv_file)
  }
  
  header <- names(fread(tsv_file, sep = "\t", nrows = 0))
  
  missing_cols <- setdiff(cols_needed, header)
  
  if (length(missing_cols) > 0) {
    message("Missing columns in tsv:")
    message(paste(missing_cols, collapse = ", "))
    message("")
    message("Available column names include:")
    message(paste(head(sort(header), 300), collapse = ", "))
    stop("Some requested columns were not found in the tsv file.")
  }
  
  pheno <- fread(tsv_file, sep = "\t", select = cols_needed)
  
  return(pheno)
}

# ============================================================
# Load phenotype TSV
# ============================================================

cols_needed <- c(
  "barcode",
  "individual",
  "UMAP1",
  "UMAP2",
  context,
  gene
)

message("Reading phenotype tsv: ", pheno_tsv)
message("Columns needed: ", paste(cols_needed, collapse = ", "))

pheno <- read_tsv_pheno(pheno_tsv, cols_needed)
setDT(pheno)

numeric_cols <- c("UMAP1", "UMAP2", context, gene)

for (cc in numeric_cols) {
  pheno[[cc]] <- as.numeric(pheno[[cc]])
}

# Native data.table NA filter
pheno <- pheno[
  !is.na(UMAP1) &
    !is.na(UMAP2) &
    !is.na(pheno[[context]])
]

if (nrow(pheno) == 0) {
  stop("No cells left after removing missing UMAP/context values.")
}

# ============================================================
# Load Step2 result
# ============================================================

if (!file.exists(step2_path)) {
  stop("Step2 file does not exist: ", step2_path)
}

message("Reading Step2 result: ", step2_path)

step2_output <- fread(step2_path)
setDT(step2_output)

# ============================================================
# Filter to SNP of interest using chr:pos only
# ============================================================

step2_output[, MarkerID_chrpos := sub("^([^:]+:[0-9]+):.*$", "\\1", MarkerID)]

filtered_data <- step2_output[MarkerID_chrpos == snp_chrpos]

if (nrow(filtered_data) == 0) {
  stop(paste("SNP", snp_chrpos, "not found in file for gene", gene))
}

if (nrow(filtered_data) > 1) {
  message("Multiple MarkerID entries matched ", snp_chrpos, ":")
  print(filtered_data$MarkerID)
  message("Using the first matched row.")
  filtered_data <- filtered_data[1, ]
}

matched_marker <- filtered_data$MarkerID[1]

# ============================================================
# Extract beta_G and beta_GxContext
# ============================================================

beta_G <- as.numeric(filtered_data$BETA[1])

beta_ge_vec <- strsplit(filtered_data$Beta_ge[1], ",")[[1]]
beta_ge_vec <- as.numeric(beta_ge_vec)

if (is.na(beta_G)) {
  stop("beta_G is NA. Please check BETA column.")
}

if (length(beta_ge_vec) < length(context_order)) {
  stop(
    paste0(
      "Beta_ge has only ", length(beta_ge_vec),
      " values, but context_order has ", length(context_order),
      " contexts.\n",
      "Check Step2 output or interaction order."
    )
  )
}

beta_GxC <- beta_ge_vec[context_idx]

if (is.na(beta_GxC)) {
  stop("beta_GxC is NA. Please check Beta_ge column and context order.")
}

# ============================================================
# Direction of the G x context effect
# ============================================================

direction <- sign(beta_GxC)

dir_word <- if (direction > 0) {
  "amplified (magenta) in high-context cells"
} else if (direction < 0) {
  "attenuated / reversed (blue) in high-context cells"
} else {
  "flat (no G x context effect)"
}

# ============================================================
# Compute scaled cell-level allelic effect
#
# beta_cell = beta_G + (beta_GxC / sd(context)) * context
# ============================================================

sd_context <- sd(pheno[[context]], na.rm = TRUE)

if (is.na(sd_context) || sd_context == 0) {
  stop(paste0("sd(", context, ") is NA or 0. Cannot scale beta_GxC."))
}

ctx_vals <- pheno[[context]]

pheno[, cell_level_beta := beta_G + (beta_GxC / sd_context) * ctx_vals]

# Signed and absolute deviation from baseline
pheno[, dev := cell_level_beta - beta_G]
pheno[, abs_dev := abs(dev)]

# ============================================================
# Color range and palette
# ============================================================

full_cols <- c(
  "#B8C9DE",
  "#b7dce8",
  "#d8e6d2",
  "beige",
  "#d9b3c9",
  "#b76aa5",
  "darkmagenta"
)

blue_cols    <- full_cols[1:3]
center_col   <- full_cols[4]
magenta_cols <- full_cols[5:7]

if (color_anchor == "spread") {
  
  # Full palette stretched across the observed robust effect range.
  min_val <- as.numeric(quantile(pheno$cell_level_beta, 1 - clip_q, na.rm = TRUE))
  max_val <- as.numeric(quantile(pheno$cell_level_beta, clip_q, na.rm = TRUE))
  
  if (!is.finite(min_val) || !is.finite(max_val) || min_val >= max_val) {
    rng <- range(pheno$cell_level_beta, na.rm = TRUE)
    min_val <- rng[1]
    max_val <- rng[2]
  }
  
  if (min_val == max_val) {
    min_val <- min_val - 1e-6
    max_val <- max_val + 1e-6
  }
  
  pal_cols <- full_cols
  scale_mode <- "spread"
  
} else {
  
  # Beige fixed on beta_G; drop the unpopulated side.
  lo_dev <- as.numeric(quantile(pheno$dev, 1 - clip_q, na.rm = TRUE))
  hi_dev <- as.numeric(quantile(pheno$dev, clip_q, na.rm = TRUE))
  
  pos_span <- max(hi_dev, 0)
  neg_span <- max(-lo_dev, 0)
  
  if (pos_span == 0 && neg_span == 0) {
    pos_span <- 1e-6
    neg_span <- 1e-6
  }
  
  side_ratio <- min(pos_span, neg_span) / max(pos_span, neg_span)
  two_sided <- is.finite(side_ratio) && side_ratio >= side_min
  
  if (two_sided) {
    hw <- max(pos_span, neg_span)
    min_val <- beta_G - hw
    max_val <- beta_G + hw
    pal_cols <- full_cols
    scale_mode <- "betaG-two-sided"
  } else if (pos_span >= neg_span) {
    min_val <- beta_G
    max_val <- beta_G + pos_span
    pal_cols <- c(center_col, magenta_cols)
    scale_mode <- "betaG-positive-only"
  } else {
    min_val <- beta_G - neg_span
    max_val <- beta_G
    pal_cols <- c(blue_cols, center_col)
    scale_mode <- "betaG-negative-only"
  }
}

# Clamp display values into the chosen range
pheno[, cell_level_beta_disp := pmin(pmax(cell_level_beta, min_val), max_val)]

# Breaks: include beta_G when it falls inside the range
brks <- sort(unique(c(min_val, beta_G, max_val)))
brks <- brks[brks >= min_val & brks <= max_val]

# ============================================================
# Build the plotting set (FeaturePlot style)
#
# Keep ALL high-|deviation| cells; downsample only the low-|deviation|
# background, then merge into ONE layer ordered weakest->strongest so the
# strongest allelic effects (either direction) are drawn on top.
#
# "Strong" = large |cell_level_beta - beta_G|. For a diverging colour scale we
# order by abs_dev (distance from beta_G), not the raw signed value, so that
# both extremes (blue and magenta) surface rather than only one side.
# ============================================================

sig_cut <- as.numeric(quantile(pheno$abs_dev, sig_q, na.rm = TRUE))

fg <- pheno[abs_dev >= sig_cut]   # strong cells: keep all
bg <- pheno[abs_dev <  sig_cut]   # background: downsample

set.seed(1)
if (nrow(bg) > bg_keep) {
  bg <- bg[sample(.N, bg_keep)]
}

pdat <- rbind(fg, bg)
setorder(pdat, abs_dev)           # weakest first -> strongest last (on top)

# ============================================================
# Plot UMAP: single uniform layer, strongest-effect cells on top
# ============================================================

p <- ggplot(pdat, aes(x = UMAP1, y = UMAP2, color = cell_level_beta_disp)) +
  geom_point(size = pt_size, alpha = pt_alpha, stroke = 0) +
  scale_color_gradientn(
    colors = pal_cols,
    limits = c(min_val, max_val),
    oob = scales::squish,
    breaks = brks,
    labels = sprintf("%.3f", brks),
    guide = guide_colorbar(
      direction = "horizontal",
      barwidth = 10,
      barheight = 1,
      title.position = "top",
      title.hjust = 0.5,
      label.position = "bottom",
      frame.colour = "black",
      ticks.colour = "black",
      nbin = 300
    )
  ) +
  labs(
    title = paste0(
      gene, ", ", matched_marker,
      " G x ", context,
      " cell-level allelic effect"
    ),
    color = bquote("Allelic effect, " ~ beta[G] == .(sprintf("%.3f", beta_G))),
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme_classic() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    axis.text = element_text(size = 13, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

# ============================================================
# Save PDF into absolute manuscript plot directory / context
# ============================================================

out_dir <- file.path(out_base_dir, context)

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

if (!dir.exists(out_dir)) {
  stop("Cannot create output directory: ", out_dir)
}

pdf_filename <- file.path(
  out_dir,
  paste0(
    "allelic_effect_",
    gene,
    "_",
    gsub(":", "_", snp_chrpos),
    "_",
    gsub("[^A-Za-z0-9_.-]", "_", context),
    ".pdf"
  )
)

ggsave(
  filename = pdf_filename,
  plot = p,
  width = 8,
  height = 8,
  dpi = 300
)

# ============================================================
# Messages
# ============================================================

message("Saved plot to: ", pdf_filename)
message("gene = ", gene)
message("input snp_chrpos = ", snp_chrpos)
message("matched MarkerID = ", matched_marker)
message("context = ", context)
message("context index in Beta_ge = ", context_idx)
message("beta_G = ", beta_G)
message("beta_GxC = ", beta_GxC)
message("direction (sign beta_GxC) = ", direction, "  (", dir_word, ")")
message("sd(", context, ") = ", sd_context)
message("color_anchor = ", color_anchor, "  scale_mode = ", scale_mode)
message("color limits = ", min_val, " / ", max_val)
message("sig quantile = ", sig_q, "  sig cutoff |dev| = ", sig_cut)
message("n total cells        = ", nrow(pheno))
message("n strong (all kept)  = ", nrow(fg))
message("n background plotted = ", nrow(bg), " (of ", nrow(pheno) - nrow(fg), ")")
message("n points plotted     = ", nrow(pdat))
