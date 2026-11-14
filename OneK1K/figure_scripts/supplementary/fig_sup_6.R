#!/usr/bin/env Rscript

# ============================================================
# Genotype effect across pseudotime quantiles
#
# Left panel:
#   x-axis = pseudotime quantile
#   inside each quantile = 3 genotype boxes
#
# Right panel:
#   beta from lm(mean_expr ~ dosage) within each pseudotime quantile
#
# Logic follows original box_plot_beta_pseudotime.R.
# Visual style follows shared example script.
# Single fixed color: #C6A5C0
# ============================================================

.libPaths(c("/humgen/atgu1/fin/cliu/Rlibs", .libPaths()))

Sys.setenv(
  TMPDIR = "/humgen/atgu1/fin/cliu/tmp",
  XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp"
)

if (!dir.exists(Sys.getenv("TMPDIR"))) {
  dir.create(Sys.getenv("TMPDIR"), recursive = TRUE)
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# Usage:
#   Rscript box_plot_beta_pseudotime.R CD96
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript box_plot_beta_pseudotime.R <GENE>")
}

gene <- args[1]

# ============================================================
# Tunable knobs
# ============================================================

n_bins <- 3
min_cells_per_donor_bin <- 10

context_color <- "#C6A5C0"

# Match example script box position/distance
box_width <- 0.26
group_spread <- 0.30
jitter_width <- 0.06

point_size <- 0.75
point_alpha <- 0.55
box_alpha <- 0.82

# ============================================================
# Paths
# ============================================================

pheno_file <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/phenofile/0430/b_all_0417.tsv"

dosage_prefix <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results/manuscript/plots/pseudotime/markers/dosage_"

gene_loc_file <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/genelocationfile/GeneLocations.renamegene2.tsv"

geno_prefix_base <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.3/plink_files/full_genome_chr"

out_dir <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.5.7_results/manuscript/plots/pseudotime/pseudotime_quantile_genotype_boxes"

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

if (!dir.exists(out_dir)) {
  stop("Cannot create output directory: ", out_dir)
}

# ============================================================
# Compact theme
# ============================================================

compact_theme <- theme_classic() +
  theme(
    text = element_text(color = "black"),
    plot.title = element_text(size = 20, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 11, margin = margin(b = 2)),
    axis.text.x = element_text(size = 11, face = "bold", angle = 0, hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    plot.margin = margin(t = 3, r = 4, b = 2, l = 4)
  )

# ============================================================
# Load phenotype
# ============================================================

if (!file.exists(pheno_file)) {
  stop("Phenotype file not found: ", pheno_file)
}

message("Reading phenotype file: ", pheno_file)

pheno <- fread(
  pheno_file,
  select = c("barcode", "individual", "pseudotime", gene)
)

setDT(pheno)

pheno[, individual := as.character(individual)]
pheno[, pseudotime := as.numeric(pseudotime)]
pheno[, gene_expr := as.numeric(get(gene))]

pheno <- pheno[
  !is.na(individual) &
    !is.na(pseudotime) &
    !is.na(gene_expr)
]

if (nrow(pheno) == 0) {
  stop("No phenotype rows left after removing NA pseudotime/expression.")
}

# ============================================================
# Load dosage
# ============================================================

dosage_file <- paste0(dosage_prefix, gene, ".raw")

if (!file.exists(dosage_file)) {
  stop("Dosage file not found: ", dosage_file)
}

message("Reading dosage file: ", dosage_file)

geno <- fread(dosage_file)
setDT(geno)

meta_cols <- c("FID", "PAT", "MAT", "SEX", "PHENOTYPE", "IID")
marker_cols <- setdiff(colnames(geno), meta_cols)

if (length(marker_cols) < 1) {
  stop("Could not identify marker column in dosage file: ", dosage_file)
}

marker_col <- tail(marker_cols, 1)

counted_allele <- sub("^.*_([^_]+)$", "\\1", marker_col)
snp_id <- sub("_[^_]+$", "", marker_col)
snp_chrpos <- sub("^([^:]+:[0-9]+):.*$", "\\1", snp_id)

geno <- geno[, .(
  individual = as.character(IID),
  dosage = as.integer(round(get(marker_col)))
)]

geno <- geno[dosage %in% c(0L, 1L, 2L)]

if (nrow(geno) == 0) {
  stop("No valid genotype dosage rows left after keeping dosage 0/1/2.")
}

# ============================================================
# Allele labels from BIM
# dosage 0 = other/other
# dosage 1 = counted/other
# dosage 2 = counted/counted
# ============================================================

if (!file.exists(gene_loc_file)) {
  stop("Gene location file not found: ", gene_loc_file)
}

gene_loc <- fread(gene_loc_file)
setDT(gene_loc)

if (!all(c("gene_name", "seqid") %in% names(gene_loc))) {
  stop("Gene location file must contain columns: gene_name, seqid")
}

chr <- gene_loc[gene_name == gene, seqid][1]

if (is.na(chr) || length(chr) == 0) {
  stop("Could not find chromosome for gene: ", gene)
}

bim_file <- paste0(geno_prefix_base, chr, ".bim")

if (!file.exists(bim_file)) {
  stop("BIM file not found: ", bim_file)
}

bim <- fread(bim_file, header = FALSE)
setDT(bim)

colnames(bim) <- c("CHR", "SNP", "CM", "BP", "A1", "A2")

hit <- bim[SNP == snp_id]

if (nrow(hit) == 0) {
  hit <- bim[SNP == snp_chrpos]
}

if (nrow(hit) == 0) {
  stop("SNP not found in BIM: ", snp_id, " or ", snp_chrpos)
}

a1 <- as.character(hit$A1[1])
a2 <- as.character(hit$A2[1])

other_allele <- if (counted_allele == a1) {
  a2
} else {
  a1
}

geno_labels <- c(
  paste0(other_allele, other_allele),
  paste0(counted_allele, other_allele),
  paste0(counted_allele, counted_allele)
)

geno[, genotype := factor(
  dosage,
  levels = c(0L, 1L, 2L),
  labels = geno_labels
)]

# ============================================================
# Merge phenotype and genotype
# ============================================================

plot_dat <- merge(
  pheno,
  geno,
  by = "individual",
  allow.cartesian = TRUE
)

plot_dat <- plot_dat[
  !is.na(pseudotime) &
    !is.na(gene_expr) &
    dosage %in% c(0L, 1L, 2L)
]

if (nrow(plot_dat) == 0) {
  stop("No rows left after merging phenotype and genotype.")
}

# ============================================================
# Make pseudotime quantile bins
# ============================================================

breaks <- quantile(
  plot_dat$pseudotime,
  probs = seq(0, 1, length.out = n_bins + 1),
  na.rm = TRUE
)

breaks <- unique(as.numeric(breaks))

if (length(breaks) < 3) {
  stop("Not enough unique pseudotime values to create pseudotime bins.")
}

plot_dat[, pt_bin_num := cut(
  pseudotime,
  breaks = breaks,
  include.lowest = TRUE,
  labels = FALSE
)]

bin_labels <- data.table(
  pt_bin_num = seq_len(length(breaks) - 1),
  pt_bin_label = paste0("Q", seq_len(length(breaks) - 1)),
  pt_range = paste0(
    sprintf("%.3f", breaks[-length(breaks)]),
    "-",
    sprintf("%.3f", breaks[-1])
  )
)

plot_dat <- merge(
  plot_dat,
  bin_labels,
  by = "pt_bin_num",
  all.x = TRUE
)

plot_dat[, pt_bin_label := factor(
  pt_bin_label,
  levels = bin_labels$pt_bin_label
)]

# ============================================================
# Donor-level summary:
# one row per donor x pseudotime quantile x genotype
# ============================================================

donor_bin_dat <- plot_dat[, .(
  mean_expr = mean(gene_expr, na.rm = TRUE),
  mean_pseudotime = mean(pseudotime, na.rm = TRUE),
  n_cells = as.integer(.N)
), by = .(
  individual,
  genotype,
  dosage,
  pt_bin_num,
  pt_bin_label
)]

donor_bin_dat <- donor_bin_dat[n_cells >= min_cells_per_donor_bin]

if (nrow(donor_bin_dat) == 0) {
  stop(
    "No donor-bin rows left after requiring min_cells_per_donor_bin = ",
    min_cells_per_donor_bin
  )
}

donor_bin_dat[, pt_bin_label := factor(
  pt_bin_label,
  levels = bin_labels$pt_bin_label
)]

# ============================================================
# Manual x-axis layout:
# pseudotime quantile main groups,
# 3 genotype boxes inside each quantile.
# ============================================================

donor_bin_dat[, pt_num := as.numeric(factor(
  pt_bin_label,
  levels = bin_labels$pt_bin_label
))]

donor_bin_dat[, geno_num := as.numeric(factor(
  genotype,
  levels = geno_labels
))]

geno_center <- mean(sort(unique(donor_bin_dat$geno_num)))

donor_bin_dat[, geno_centered := geno_num - geno_center]
donor_bin_dat[, x_pos := pt_num + geno_centered * group_spread]

# ============================================================
# Donor counts by genotype for messages
# ============================================================

n_donors <- unique(donor_bin_dat[, .(individual, genotype)])
n_donors <- n_donors[, .(
  n_donors = as.integer(uniqueN(individual))
), by = genotype]

subtitle_parts <- sapply(geno_labels, function(g) {
  n <- n_donors[genotype == g, n_donors]
  if (length(n) == 0 || is.na(n)) {
    n <- 0
  }
  paste0(g, " (n=", n, ")")
})

subtitle_text <- paste(subtitle_parts, collapse = "   ")

# ============================================================
# Per-quantile genotype counts and bottom labels
# ============================================================

geno_n_by_bin <- donor_bin_dat[, .(
  n = as.integer(.N),
  x_pos = mean(x_pos)
), by = .(pt_bin_label, genotype)]

geno_n_by_bin[, y_top := Inf]
geno_n_by_bin[, y_bottom := -Inf]

# ============================================================
# Beta per pseudotime quantile:
# lm(mean_expr ~ dosage) within each quantile
# ============================================================

beta_list <- list()

for (q in levels(donor_bin_dat$pt_bin_label)) {
  d <- donor_bin_dat[pt_bin_label == q]
  
  if (nrow(d) < 5 || length(unique(d$dosage)) < 2) {
    beta_list[[q]] <- data.table(
      pt_bin_label = q,
      beta = NA_real_,
      se = NA_real_,
      p = NA_real_,
      n_donors = as.integer(uniqueN(d$individual))
    )
    next
  }
  
  fit <- lm(mean_expr ~ dosage, data = d)
  fit_sum <- summary(fit)
  
  beta_list[[q]] <- data.table(
    pt_bin_label = q,
    beta = as.numeric(coef(fit)["dosage"]),
    se = as.numeric(fit_sum$coefficients["dosage", "Std. Error"]),
    p = as.numeric(fit_sum$coefficients["dosage", "Pr(>|t|)"]),
    n_donors = as.integer(uniqueN(d$individual))
  )
}

beta_dat <- rbindlist(beta_list, use.names = TRUE, fill = TRUE)

beta_dat[, pt_bin_label := factor(
  pt_bin_label,
  levels = bin_labels$pt_bin_label
)]

beta_dat[, ci_low := beta - 1.96 * se]
beta_dat[, ci_high := beta + 1.96 * se]

# ============================================================
# Left panel:
# x-axis = pseudotime quantile
# inside each quantile = genotype boxes
# ============================================================

p_left <- ggplot(
  donor_bin_dat,
  aes(
    x = x_pos,
    y = mean_expr,
    group = interaction(pt_bin_label, genotype)
  )
) +
  geom_boxplot(
    width = box_width,
    outlier.shape = NA,
    alpha = box_alpha,
    color = "black",
    linewidth = 0.45,
    fill = context_color
  ) +
  geom_point(
    position = position_jitter(width = jitter_width, height = 0),
    shape = 21,
    size = point_size,
    alpha = point_alpha,
    fill = context_color,
    color = "black",
    stroke = 0.15
  ) +
  geom_text(
    data = geno_n_by_bin,
    aes(
      x = x_pos,
      y = y_top,
      label = paste0("n=", n)
    ),
    inherit.aes = FALSE,
    vjust = 1.55,
    size = 3.0,
    color = "gray30"
  ) +
  geom_text(
    data = geno_n_by_bin,
    aes(
      x = x_pos,
      y = y_bottom,
      label = genotype
    ),
    inherit.aes = FALSE,
    vjust = -0.55,
    size = 3.0,
    color = "gray20"
  ) +
  scale_x_continuous(
    breaks = seq_along(bin_labels$pt_bin_label),
    labels = bin_labels$pt_bin_label,
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.12, 0.065))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = paste0(gene, ", ", snp_chrpos, " donor-level expression across pseudotime quantile"),
    x = "Pseudotime quantile",
    y = paste0("Donor-level mean ", gene, " expression")
  ) +
  compact_theme +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 12, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_blank(),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 12, face = "bold", angle = 0, hjust = 0.5, vjust = 0.5),
    plot.margin = margin(t = 3, r = 4, b = 18, l = 4)
  )

# ============================================================
# Right panel:
# beta from mean_expr ~ dosage within each pseudotime quantile
# ============================================================

p_right <- ggplot(
  beta_dat,
  aes(x = pt_bin_label, y = beta, group = 1)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray45"
  ) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    width = 0.08,
    linewidth = 0.6,
    color = "gray35"
  ) +
  geom_line(
    linewidth = 1.0,
    color = "gray25"
  ) +
  geom_point(
    shape = 21,
    size = 3.2,
    fill = context_color,
    color = "gray25",
    stroke = 0.7
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.08, 0.14))) +
  scale_y_continuous(expand = expansion(mult = c(0.055, 0.055))) +
  labs(
    title = paste0(gene, ", ", snp_chrpos, " dosage beta"),
    subtitle = "Beta: donor mean expression ~ genotype dosage",
    x = "Pseudotime quantile",
    y = "Dosage beta for donor-level mean expression"
  ) +
  compact_theme +
  theme(
    legend.position = "none",
    aspect.ratio = 1,
    plot.title = element_text(size = 12, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 10, margin = margin(b = 2)),
    axis.text.x = element_text(size = 12, face = "bold", angle = 0, hjust = 0.5, vjust = 0.5),
    axis.title = element_text(size = 12, face = "bold"),
    plot.margin = margin(t = 3, r = 10, b = 2, l = 4)
  )

# ============================================================
# Combine panels
# Match example script layout
# ============================================================

combined_plot <- p_left + p_right +
  plot_layout(widths = c(1.6, 0.85))

# ============================================================
# Save
# ============================================================

safe_gene <- gsub("[^A-Za-z0-9_.-]", "_", gene)
safe_snp <- gsub("[^A-Za-z0-9_.-]", "_", snp_chrpos)

out_pdf <- file.path(
  out_dir,
  paste0("expr_by_pseudotime_quantile_genotype_boxes_", safe_gene, "_", safe_snp, ".pdf")
)

out_png <- file.path(
  out_dir,
  paste0("expr_by_pseudotime_quantile_genotype_boxes_", safe_gene, "_", safe_snp, ".png")
)

ggsave(
  filename = out_pdf,
  plot = combined_plot,
  width = 12.5,
  height = 5.6,
  units = "in",
  device = pdf
)

ggsave(
  filename = out_png,
  plot = combined_plot,
  width = 12.5,
  height = 5.6,
  units = "in",
  dpi = 600,
  bg = "white"
)

out_beta_table <- file.path(
  out_dir,
  paste0("expr_by_pseudotime_quantile_genotype_boxes_", safe_gene, "_", safe_snp, ".beta.tsv")
)

out_donor_table <- file.path(
  out_dir,
  paste0("expr_by_pseudotime_quantile_genotype_boxes_", safe_gene, "_", safe_snp, ".donor_bin.tsv")
)

fwrite(beta_dat, out_beta_table, sep = "\t")
fwrite(donor_bin_dat, out_donor_table, sep = "\t")

# ============================================================
# Messages
# ============================================================

message("Saved PDF: ", out_pdf)
message("Saved PNG: ", out_png)
message("Saved beta data: ", out_beta_table)
message("Saved donor-bin data: ", out_donor_table)
message("Gene: ", gene)
message("SNP from dosage: ", snp_id)
message("SNP chr:pos: ", snp_chrpos)
message("Counted allele: ", counted_allele)
message("Other allele: ", other_allele)
message("Genotype labels: ", paste(geno_labels, collapse = ", "))
message("Genotype counts: ", subtitle_text)
message("Number of pseudotime bins: ", n_bins)
message("Pseudotime bin ranges:")
print(bin_labels)
message("Min cells per donor-bin: ", min_cells_per_donor_bin)
message("Number of donor-bin rows used: ", nrow(donor_bin_dat))
message("Beta table:")
print(beta_dat)
message("Output directory: ", out_dir)