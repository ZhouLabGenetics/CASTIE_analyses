#!/usr/bin/env Rscript

# =============================================================================
# fig_adipo_binary.R
#
# Genotype-by-condition interaction plot in adipocytes (AMSC data), collapsed
# to a BINARY contrast: one focal condition vs everything else pooled.
#
#   e.g. "Low Glucose" vs "Non-LG"   (Non-LG = basal + FFA + Long-Term Hypoxia)
#
# This is the two-group version of fig_adipo_lg.R. Instead of showing all four
# stimulations on the x-axis, the four one-hot condition columns collapse to a
# single 2-level factor (focal vs pooled rest). The interaction P is then a
# single dosage x condition term (1 numerator df).
#
# Panel 1:
#   Donor-level expression by genotype in the two condition groups
#   Violin + internal boxplot + donor points
#
# Panel 2:
#   Per-allele dosage effect within each group, effect estimate +/- 95% CI
#
# Interaction model:
#   donor-level mean expression ~ dosage * condition2
#   (Non-focal is the reference group; interaction P from omnibus F-test of
#    dosage + condition2 vs dosage * condition2 -> "does the dosage effect
#    differ between the focal condition and the rest?")
#
# Usage:
#   Rscript fig_adipo_binary.R                       # CEBPG, LG lead, focal=Low Glucose
#   Rscript fig_adipo_binary.R GENE SNP              # focal defaults to Low Glucose
#   Rscript fig_adipo_binary.R GENE SNP "FFA"        # pick a different focal condition
#
# focal condition must be one of:
#   Basal | Low Glucose | FFA | Long-Term Hypoxia
# =============================================================================


# =============================================================================
# Library paths and temporary directory
# =============================================================================

.libPaths(c(
  "/humgen/atgu1/fin/cliu/Rlibs",
  .libPaths()
))

Sys.setenv(
  TMPDIR = "/humgen/atgu1/fin/cliu/tmp",
  XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp"
)

if (!dir.exists(Sys.getenv("TMPDIR"))) {
  dir.create(
    Sys.getenv("TMPDIR"),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# Arguments
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

gene <- if (length(args) >= 1) {
  args[1]
} else {
  "CEBPG"
}

lead_snp <- if (length(args) >= 2) {
  args[2]
} else {
  "19:33795046:C:T"
}

# Join any 3rd+ args so an unquoted multi-word condition (e.g. Low Glucose)
# still works: "Rscript ... Low Glucose" -> args[3]="Low", args[4]="Glucose".
focal_condition <- if (length(args) >= 3) {
  paste(args[3:length(args)], collapse = " ")
} else {
  "Low Glucose"
}


# =============================================================================
# Parse lead SNP
# =============================================================================

snp_parts <- strsplit(
  lead_snp,
  ":",
  fixed = TRUE
)[[1]]

if (length(snp_parts) < 2) {
  stop(
    "Lead SNP must be provided as chromosome:position[:ref:alt], for ",
    "example 19:33795046:C:T."
  )
}

chr <- sub(
  "^chr",
  "",
  snp_parts[1],
  ignore.case = TRUE
)

bp <- suppressWarnings(
  as.integer(
    snp_parts[2]
  )
)

if (!is.finite(bp)) {
  stop(
    "Could not parse SNP position from: ",
    lead_snp
  )
}


# =============================================================================
# Packages
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(scales)
})


# =============================================================================
# Input paths
# =============================================================================

pheno_file <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/phenotype/adipogenic_pheno_clean.tsv"
)

marker_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/plots/adipocytes/dosage"
)

dosage_file <- file.path(
  marker_dir,
  paste0(
    "dosage_",
    gene,
    ".raw"
  )
)

geno_prefix_base <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/genotype/raw/",
  "merged_plink_UUID_chr_filtered_donors_subset"
)


# =============================================================================
# Output directory
# =============================================================================

out_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/plots/adipocytes/condition"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Analysis settings
# =============================================================================

min_cells_per_donor <- 10

ci_multiplier <- 1.96


# =============================================================================
# Plot settings
# =============================================================================

violin_width <- 0.27
group_spread <- 0.28
jitter_width <- 0.045

point_size  <- 0.50
point_alpha <- 0.25

violin_alpha  <- 0.30
boxplot_alpha <- 0.68

panel_border_width <- 0.55

left_panel_border_width <- 0.24

violin_linewidth  <- 0.24
boxplot_linewidth <- 0.26

png_dpi <- 600


# =============================================================================
# Plot dimensions
#
# Only two condition groups now, so the expression panel is narrower than the
# four-condition version.
# =============================================================================

panel_height <- 3.80

panel_expression_width <- 4.20
panel_beta_width       <- 2.40

combined_width <- (
  panel_expression_width +
    panel_beta_width
)

combined_height <- panel_height


# =============================================================================
# Condition one-hot mapping and short codes
# =============================================================================

condition_col_map <- c(
  "Basal"             = "condition1_basal",
  "Low Glucose"       = "condition1_LowGlucose",
  "FFA"               = "condition1_FFA",
  "Long-Term Hypoxia" = "condition1_LongTermHypoxia"
)

condition_levels_full <- names(
  condition_col_map
)

condition_short <- c(
  "Basal"             = "Basal",
  "Low Glucose"       = "LG",
  "FFA"               = "FFA",
  "Long-Term Hypoxia" = "Hypoxia"
)

if (!focal_condition %in% condition_levels_full) {
  stop(
    "focal condition must be one of: ",
    paste(condition_levels_full, collapse = " | "),
    "\nGot: ",
    focal_condition
  )
}

focal_short <- unname(
  condition_short[focal_condition]
)

nonfocal_label <- paste0(
  "Non-",
  focal_short
)

# Reference (pooled rest) first, focal group second.
condition2_levels <- c(
  nonfocal_label,
  focal_condition
)


# =============================================================================
# Binary group colors
#
# Non-focal = lightest Adipocytes rose shade; focal = deep rose.
# =============================================================================

condition_colors <- setNames(
  c("#CCA7AF", "#C24A7A"),
  condition2_levels
)


# =============================================================================
# Genotype colors (light -> dark rose)
# =============================================================================

base_genotype_colors <- c(
  "#CCA7AF",
  "#C24A7A",
  "#8E2F58"
)


# =============================================================================
# Shared compact theme
# =============================================================================

fig4_theme <- theme_classic(
  base_size = 9
) +
  theme(
    text = element_text(color = "black"),
    plot.title = element_text(size = 10.5, face = "bold", color = "black", hjust = 0, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 8.2, color = "grey25", hjust = 0, margin = margin(b = 3)),
    axis.title.x = element_text(size = 9.5, color = "black", margin = margin(t = 4)),
    axis.title.y = element_text(size = 9.5, color = "black", margin = margin(r = 4)),
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 8.5, color = "black"),
    axis.ticks = element_line(color = "black", linewidth = 0.45),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 8.5, face = "bold", color = "black"),
    legend.text = element_text(size = 8, color = "black"),
    legend.key.height = unit(0.34, "cm"),
    legend.key.width = unit(0.44, "cm"),
    plot.margin = margin(t = 3, r = 5, b = 3, l = 3)
  )

standard_frame_theme <- theme(
  panel.border = element_rect(color = "black", fill = NA, linewidth = panel_border_width),
  axis.line = element_blank()
)

left_frame_theme <- theme(
  panel.border = element_rect(color = "black", fill = NA, linewidth = left_panel_border_width),
  axis.line = element_blank()
)


# =============================================================================
# Check phenotype file and columns
# =============================================================================

if (!file.exists(pheno_file)) {
  stop("Phenotype file not found:\n", pheno_file)
}

pheno_header <- names(
  fread(pheno_file, nrows = 0)
)

required_cols <- c(
  "individual",
  unname(condition_col_map),
  gene
)

missing_cols <- setdiff(required_cols, pheno_header)

if (length(missing_cols) > 0) {
  stop(
    "Missing required phenotype column(s): ",
    paste(missing_cols, collapse = ", "),
    "\n\nFirst available columns:\n",
    paste(head(pheno_header, 60), collapse = ", ")
  )
}


# =============================================================================
# Load phenotype
# =============================================================================

pheno <- fread(pheno_file, select = required_cols)

pheno$individual <- as.character(pheno$individual)

pheno[[gene]] <- suppressWarnings(as.numeric(pheno[[gene]]))

cond_cols <- unname(condition_col_map)

for (current_col in cond_cols) {
  pheno[[current_col]] <- suppressWarnings(as.numeric(pheno[[current_col]]))
}


# =============================================================================
# Collapse one-hot condition columns to the full 4-level factor first
# =============================================================================

flag_matrix <- as.matrix(pheno[, ..cond_cols]) == 1
flag_matrix[is.na(flag_matrix)] <- FALSE

n_flags <- rowSums(flag_matrix, na.rm = TRUE)
best_idx <- max.col(flag_matrix, ties.method = "first")

condition_label_chr <- rep(NA_character_, nrow(pheno))
single_flag_rows <- which(n_flags == 1)
condition_label_chr[single_flag_rows] <- condition_levels_full[best_idx[single_flag_rows]]

pheno$condition_full <- condition_label_chr

n_ambiguous <- sum(n_flags > 1, na.rm = TRUE)
n_unassigned <- sum(n_flags == 0, na.rm = TRUE)

if (n_ambiguous > 0 || n_unassigned > 0) {
  message(
    "Note: dropping ", n_ambiguous,
    " row(s) with more than one condition flag set and ",
    n_unassigned, " row(s) with no condition flag set."
  )
}


# =============================================================================
# Collapse to the BINARY factor: focal vs pooled rest
# =============================================================================

pheno$condition_label <- factor(
  ifelse(
    is.na(pheno$condition_full),
    NA_character_,
    ifelse(pheno$condition_full == focal_condition, focal_condition, nonfocal_label)
  ),
  levels = condition2_levels
)


# =============================================================================
# Filter to valid rows
# =============================================================================

pheno <- pheno %>%
  filter(
    !is.na(individual),
    individual != "",
    !is.na(condition_label),
    is.finite(.data[[gene]])
  )

if (nrow(pheno) == 0) {
  stop("No valid phenotype rows remain after filtering.")
}

message("")
message("Focal condition: ", focal_condition, "  (vs ", nonfocal_label, ")")
message("")
message("Cell counts by group:")
print(pheno %>% count(condition_label, name = "n_cells"))


# =============================================================================
# Load dosage
# =============================================================================

if (!file.exists(dosage_file)) {
  stop(
    "Dosage file not found:\n", dosage_file,
    "\n\nRun PLINK --recode A for this gene's lead SNP first."
  )
}

geno_raw <- fread(dosage_file)

meta_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
marker_cols <- setdiff(names(geno_raw), meta_cols)

if (length(marker_cols) != 1) {
  stop(
    "Expected exactly one SNP dosage column in:\n", dosage_file,
    "\n\nDetected marker columns:\n",
    paste(marker_cols, collapse = ", ")
  )
}

marker_col <- marker_cols[1]


# =============================================================================
# Parse counted allele and SNP ID
# =============================================================================

counted_allele <- sub("^.*_([^_]+)$", "\\1", marker_col)
plink_snp_id <- sub("_[^_]+$", "", marker_col)


# =============================================================================
# Prepare genotype data
# =============================================================================

geno <- geno_raw %>%
  rename(individual = IID) %>%
  select(individual, all_of(marker_col)) %>%
  rename(dosage = all_of(marker_col))

geno$individual <- as.character(geno$individual)
geno$dosage <- suppressWarnings(as.numeric(geno$dosage))
geno$dosage <- as.integer(round(geno$dosage))

geno <- geno %>% filter(dosage %in% c(0, 1, 2))

if (nrow(geno) == 0) {
  stop("No valid genotype dosage values remain.")
}


# =============================================================================
# Read SNP alleles from BIM
# =============================================================================

bim_file <- paste0(geno_prefix_base, ".bim")

if (!file.exists(bim_file)) {
  stop("BIM file not found:\n", bim_file)
}

bim <- fread(bim_file, header = FALSE)
setnames(bim, c("CHR", "SNP", "CM", "BP", "A1", "A2"))

hit <- bim[SNP == plink_snp_id]
if (nrow(hit) == 0) hit <- bim[SNP == lead_snp]
if (nrow(hit) == 0) hit <- bim[BP == bp]

if (nrow(hit) == 0) {
  stop(
    "Could not locate the SNP in the BIM file.\n",
    "PLINK SNP ID: ", plink_snp_id,
    "\nLead SNP: ", lead_snp,
    "\nBIM file: ", bim_file
  )
}

if (nrow(hit) > 1) {
  warning("Multiple BIM rows were found at ", lead_snp, ". Using the first row.")
}

a1 <- as.character(hit$A1[1])
a2 <- as.character(hit$A2[1])

if (counted_allele == a1) {
  other_allele <- a2
} else if (counted_allele == a2) {
  other_allele <- a1
} else {
  warning(
    "Counted allele ", counted_allele,
    " did not match BIM alleles ", a1, "/", a2,
    ". Using BIM A1 as the other allele."
  )
  other_allele <- a1
}

geno_labels <- c(
  paste0(other_allele, other_allele),
  paste0(counted_allele, other_allele),
  paste0(counted_allele, counted_allele)
)

genotype_colors <- setNames(base_genotype_colors, geno_labels)


# =============================================================================
# Merge phenotype and genotype
# =============================================================================

plot_dat <- pheno %>%
  inner_join(geno, by = "individual") %>%
  filter(
    !is.na(condition_label),
    is.finite(.data[[gene]]),
    dosage %in% c(0, 1, 2)
  )

if (nrow(plot_dat) == 0) {
  stop("No phenotype-genotype rows remain after merging.")
}

plot_dat$genotype <- factor(
  plot_dat$dosage,
  levels = c(0, 1, 2),
  labels = geno_labels
)

plot_dat$condition_label <- factor(plot_dat$condition_label, levels = condition2_levels)


# =============================================================================
# Donor-level expression
# =============================================================================

donor_cond_dat <- plot_dat %>%
  group_by(individual, condition_label, genotype, dosage) %>%
  summarise(
    mean_expr = mean(.data[[gene]], na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  ) %>%
  filter(n_cells >= min_cells_per_donor, is.finite(mean_expr))

if (nrow(donor_cond_dat) == 0) {
  stop(
    "No donors remain after requiring at least ",
    min_cells_per_donor, " adipocytes per donor."
  )
}

donor_cond_dat$condition_label <- factor(donor_cond_dat$condition_label, levels = condition2_levels)
donor_cond_dat$genotype <- factor(donor_cond_dat$genotype, levels = geno_labels)


# =============================================================================
# Donor counts
# =============================================================================

condition_counts <- donor_cond_dat %>%
  distinct(individual, condition_label) %>%
  count(condition_label, name = "n_donors")

message("")
message("Donor counts after filtering:")
print(condition_counts)


# =============================================================================
# Interaction model (binary)
#
# Reference group = non-focal (pooled rest). Interaction P is the omnibus
# F-test of dosage + condition2 vs dosage * condition2 (here identical to the
# single dosage:condition2 term since condition2 has 2 levels).
# =============================================================================

main_fit <- lm(mean_expr ~ dosage + condition_label, data = donor_cond_dat)
interaction_fit <- lm(mean_expr ~ dosage * condition_label, data = donor_cond_dat)

interaction_anova <- anova(main_fit, interaction_fit)

interaction_p <- interaction_anova[["Pr(>F)"]][2]
interaction_f <- interaction_anova[["F"]][2]
interaction_df1 <- interaction_anova[["Df"]][2]
interaction_df2 <- interaction_anova[["Res.Df"]][2]

interaction_coef <- summary(interaction_fit)$coefficients


# =============================================================================
# P-value formatter
# =============================================================================

format_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) return(format(p, scientific = TRUE, digits = 2))
  formatC(p, format = "f", digits = 3)
}


# =============================================================================
# Axis labels with donor counts (single-line, tilted)
# =============================================================================

condition_axis_labels_tilted <- setNames(condition2_levels, condition2_levels)

for (current_condition in condition2_levels) {
  current_n <- condition_counts$n_donors[
    match(current_condition, condition_counts$condition_label)
  ]
  if (length(current_n) == 0 || is.na(current_n)) current_n <- 0
  condition_axis_labels_tilted[current_condition] <- paste0(
    current_condition, " (n=", current_n, ")"
  )
}


# =============================================================================
# Genotype legend labels
# =============================================================================

genotype_counts <- donor_cond_dat %>%
  distinct(individual, genotype) %>%
  count(genotype, name = "n_donors")

genotype_legend_labels <- setNames(rep("", length(geno_labels)), geno_labels)

for (current_genotype in geno_labels) {
  current_n <- genotype_counts$n_donors[
    match(current_genotype, genotype_counts$genotype)
  ]
  if (length(current_n) == 0 || is.na(current_n)) current_n <- 0
  genotype_legend_labels[current_genotype] <- paste0(current_genotype, " (n=", current_n, ")")
}


# =============================================================================
# Manual genotype positions within each group
# =============================================================================

donor_cond_dat <- donor_cond_dat %>%
  mutate(
    condition_num = as.numeric(factor(condition_label, levels = condition2_levels)),
    genotype_num = as.numeric(factor(genotype, levels = geno_labels))
  )

genotype_center <- mean(seq_along(geno_labels))

donor_cond_dat <- donor_cond_dat %>%
  mutate(
    genotype_centered = genotype_num - genotype_center,
    x_pos = condition_num + genotype_centered * group_spread
  )


# =============================================================================
# Estimate dosage effect within each group
# =============================================================================

get_beta_by_condition <- function(dat) {
  dat %>%
    group_by(condition_label) %>%
    group_modify(~{
      current_dat <- .x
      if (length(unique(current_dat$dosage)) < 2 || nrow(current_dat) < 5) {
        return(data.frame(
          beta = NA_real_, se = NA_real_, p = NA_real_,
          n_donors = n_distinct(current_dat$individual)
        ))
      }
      fit <- lm(mean_expr ~ dosage, data = current_dat)
      coefficient_table <- summary(fit)$coefficients
      data.frame(
        beta = coefficient_table["dosage", "Estimate"],
        se = coefficient_table["dosage", "Std. Error"],
        p = coefficient_table["dosage", "Pr(>|t|)"],
        n_donors = n_distinct(current_dat$individual)
      )
    }) %>%
    ungroup() %>%
    mutate(
      ci_low = beta - ci_multiplier * se,
      ci_high = beta + ci_multiplier * se
    )
}

beta_dat <- get_beta_by_condition(donor_cond_dat)
beta_dat$condition_label <- factor(beta_dat$condition_label, levels = condition2_levels)


# =============================================================================
# Plot 1: expression by genotype and group  (LEFT panel)
# =============================================================================

interaction_subtitle <- paste0(
  "Expression ~ dosage x condition; interaction P = ",
  format_p(interaction_p)
)

p_expression <- ggplot(
  donor_cond_dat,
  aes(
    x = x_pos, y = mean_expr,
    group = interaction(condition_label, genotype),
    fill = genotype, color = genotype
  )
) +
  geom_violin(
    width = violin_width * 1.50, trim = TRUE, scale = "width",
    alpha = violin_alpha, linewidth = violin_linewidth
  ) +
  geom_boxplot(
    width = violin_width * 0.70, outlier.shape = NA,
    alpha = boxplot_alpha, color = "grey30", linewidth = boxplot_linewidth
  ) +
  geom_point(
    position = position_jitter(width = jitter_width, height = 0),
    size = point_size, alpha = point_alpha, stroke = 0
  ) +
  scale_fill_manual(
    values = genotype_colors, breaks = geno_labels,
    labels = genotype_legend_labels[geno_labels], drop = FALSE, name = "Genotype"
  ) +
  scale_color_manual(
    values = genotype_colors, breaks = geno_labels,
    labels = genotype_legend_labels[geno_labels], drop = FALSE, name = "Genotype"
  ) +
  scale_x_continuous(
    breaks = seq_along(condition2_levels),
    labels = condition_axis_labels_tilted[condition2_levels],
    expand = expansion(mult = c(0.10, 0.10))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.08))) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Genotype x condition interaction",
    subtitle = interaction_subtitle,
    x = "Condition",
    y = paste0("Donor-level mean ", gene, " expression")
  ) +
  fig4_theme +
  left_frame_theme +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(t = -2, r = 0, b = -2, l = 0),
    axis.text.x = element_text(size = 8, color = "black"),
    plot.margin = margin(t = 3, r = 22, b = 3, l = 12)
  ) +
  guides(
    color = "none",
    fill = guide_legend(nrow = 1, byrow = TRUE, override.aes = list(alpha = 0.78))
  )


# =============================================================================
# Plot 2: dosage effect by group  (RIGHT panel)
# =============================================================================

p_beta <- ggplot(
  beta_dat,
  aes(x = condition_label, y = beta, group = 1)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.45) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    width = 0.08, linewidth = 0.60, color = "grey30", na.rm = TRUE
  ) +
  geom_line(linewidth = 0.75, color = "grey25", na.rm = TRUE) +
  geom_point(
    aes(fill = condition_label),
    shape = 21, size = 2.70, color = "black", stroke = 0.45, na.rm = TRUE
  ) +
  scale_fill_manual(values = condition_colors, drop = FALSE) +
  scale_x_discrete(
    labels = condition2_levels,
    drop = FALSE, expand = expansion(mult = c(0.25, 0.25))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.12))) +
  labs(
    title = "Estimated genotype effect",
    subtitle = "Per-allele dosage effect with 95% CI",
    x = "Condition",
    y = "Effect on expression"
  ) +
  fig4_theme +
  standard_frame_theme +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 9.5, face = "bold", color = "black", hjust = 0),
    plot.subtitle = element_text(size = 7.8, color = "grey25", hjust = 0),
    axis.title.x = element_text(size = 8.5, color = "black"),
    axis.title.y = element_text(size = 8.5, color = "black"),
    axis.text.x = element_text(size = 7.6, color = "black"),
    axis.text.y = element_text(size = 8.2, color = "black"),
    plot.margin = margin(t = 3, r = 26, b = 3, l = 3)
  )


# =============================================================================
# Combine panels
# =============================================================================

combined_plot <- p_expression + p_beta +
  plot_layout(widths = c(panel_expression_width, panel_beta_width))


# =============================================================================
# Safe output names (include focal short code)
# =============================================================================

safe_gene <- gsub("[^A-Za-z0-9_.-]", "_", gene)
safe_snp  <- gsub("[^A-Za-z0-9_.-]", "_", lead_snp)
safe_foc  <- gsub("[^A-Za-z0-9_.-]", "_", focal_short)


# =============================================================================
# Output paths
# =============================================================================

out_expression_pdf <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_expression_", safe_gene, "_", safe_snp, ".pdf"))
out_expression_png <- sub("\\.pdf$", ".png", out_expression_pdf)
out_beta_pdf <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_beta_", safe_gene, "_", safe_snp, ".pdf"))
out_beta_png <- sub("\\.pdf$", ".png", out_beta_pdf)
out_combined_pdf <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_combined_", safe_gene, "_", safe_snp, ".pdf"))
out_combined_png <- sub("\\.pdf$", ".png", out_combined_pdf)


# =============================================================================
# Save plots
# =============================================================================

ggsave(out_expression_pdf, p_expression, width = panel_expression_width, height = panel_height, units = "in", bg = "white")
ggsave(out_expression_png, p_expression, width = panel_expression_width, height = panel_height, units = "in", dpi = png_dpi, bg = "white")

ggsave(out_beta_pdf, p_beta, width = panel_beta_width, height = panel_height, units = "in", bg = "white")
ggsave(out_beta_png, p_beta, width = panel_beta_width, height = panel_height, units = "in", dpi = png_dpi, bg = "white")

ggsave(out_combined_pdf, combined_plot, width = combined_width, height = combined_height, units = "in", bg = "white")
ggsave(out_combined_png, combined_plot, width = combined_width, height = combined_height, units = "in", dpi = png_dpi, bg = "white")


# =============================================================================
# Save analysis tables
# =============================================================================

out_donor_table <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_donor_expression_", safe_gene, "_", safe_snp, ".tsv"))
out_beta_table  <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_dosage_beta_", safe_gene, "_", safe_snp, ".tsv"))
out_model_table <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_interaction_model_", safe_gene, "_", safe_snp, ".tsv"))
out_coefficient_table <- file.path(out_dir, paste0("adipo_bin_", safe_foc, "_full_model_coefficients_", safe_gene, "_", safe_snp, ".tsv"))

fwrite(donor_cond_dat, out_donor_table, sep = "\t")
fwrite(beta_dat, out_beta_table, sep = "\t")

interaction_model_table <- data.table(
  gene = gene,
  context = "condition1_binary",
  snp = lead_snp,
  focal_condition = focal_condition,
  reference_group = nonfocal_label,
  interaction_test = paste0(
    "Omnibus F-test: dosage + condition2 vs dosage * condition2 ",
    "(does the dosage effect differ between ", focal_condition, " and the rest?)"
  ),
  interaction_df1 = interaction_df1,
  interaction_df2 = interaction_df2,
  interaction_f = interaction_f,
  interaction_p = interaction_p,
  min_cells_per_donor = min_cells_per_donor,
  n_unique_donors = n_distinct(donor_cond_dat$individual),
  n_donor_rows = nrow(donor_cond_dat)
)

fwrite(interaction_model_table, out_model_table, sep = "\t")

full_model_coefficients <- as.data.table(interaction_coef, keep.rownames = "term")
setnames(
  full_model_coefficients,
  old = c("Estimate", "Std. Error", "t value", "Pr(>|t|)"),
  new = c("estimate", "standard_error", "t_value", "p_value")
)
fwrite(full_model_coefficients, out_coefficient_table, sep = "\t")


# =============================================================================
# Display + completion report
# =============================================================================

print(combined_plot)

message("")
message("============================================================")
message("Adipocyte binary genotype-by-condition plots complete")
message("============================================================")
message("Gene: ", gene)
message("SNP: ", lead_snp)
message("Focal condition: ", focal_condition, "  (vs ", nonfocal_label, ")")
message("")
message("Interaction model: mean expression ~ dosage * condition2")
message("  Reference group: ", nonfocal_label)
message(
  "  Omnibus interaction F(", interaction_df1, ",", interaction_df2, ") = ",
  signif(interaction_f, 4)
)
message("  Omnibus interaction P: ", format_p(interaction_p))
message("")
message("Unique donors: ", n_distinct(donor_cond_dat$individual))
message("")
message("Saved combined plot:")
message("  ", out_combined_pdf)
message("  ", out_combined_png)
message("============================================================")
