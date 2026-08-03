#!/usr/bin/env Rscript

# =============================================================================
# fig_adipo_pc1.R
#
# Adipocyte genotype-by-continuous-context example panels (AMSC data)
#
# Plot 1:
#   Continuous donor-level genotype × context interaction
#
# Plot 2:
#   Donor-level expression by genotype across context quintiles
#   Violin + internal boxplot + donor points
#
# Plot 3:
#   Per-allele dosage effect within each context quintile
#   Effect estimate ± 95% CI
#
# The three plots are:
#   1. saved separately
#   2. combined directly in one row without nested patchwork
#
# Default example:
#   Gene: DBI
#   Lead SNP: 2:119361188
#   Context: PC_1 (continuous)
#
# Usage:
#   Rscript fig_adipo_pc1.R
#
# Optional:
#   Rscript fig_adipo_pc1.R DBI 2:119361188 PC_1
#
# PNG resolution:
#   600 dpi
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
  "DBI"
}

lead_snp <- if (length(args) >= 2) {
  args[2]
} else {
  "2:119361188"
}

context <- if (length(args) >= 3) {
  args[3]
} else {
  "PC_1"
}


# =============================================================================
# Parse lead SNP
#
# Accepts either chr:pos or chr:pos:ref:alt
# =============================================================================

snp_parts <- strsplit(
  lead_snp,
  ":",
  fixed = TRUE
)[[1]]

if (length(snp_parts) < 2) {
  stop(
    "Lead SNP must be provided as chromosome:position[:ref:alt], for ",
    "example 2:119361188."
  )
}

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

# Single merged PLINK fileset (not split by chromosome)
geno_prefix_base <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/genotype/raw/",
  "merged_plink_UUID_chr_filtered_donors_subset"
)


# =============================================================================
# Output directory
# =============================================================================

out_dir <- file.path(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/",
  "melina_lab/Yi/plots/adipocytes",
  context
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Analysis settings
# =============================================================================

n_bins <- 5

min_cells_per_donor_bin        <- 10
min_cells_per_donor_continuous <- 10

ci_multiplier <- 1.96


# =============================================================================
# Plot settings
# =============================================================================

violin_width <- 0.27
group_spread <- 0.27
jitter_width <- 0.045

point_size            <- 0.45
point_alpha           <- 0.23
continuous_point_size <- 0.75
continuous_alpha      <- 0.30

violin_alpha  <- 0.30
boxplot_alpha <- 0.68

# Left and right frames
panel_border_width <- 0.55

# Middle frame is numerically thinner so it appears visually equal after export
middle_panel_border_width <- 0.30

# Softer internal outlines for the middle panel
violin_linewidth  <- 0.24
boxplot_linewidth <- 0.26

png_dpi <- 600


# =============================================================================
# Standalone and combined dimensions
#
# Preserves the same approximate width ratio as fig_4b.R:
#   continuous : expression : beta
#      3.00    :    3.75    : 1.55
# =============================================================================

panel_height <- 3.80

panel_continuous_width <- 3.00
panel_expression_width <- 3.75
panel_beta_width       <- 1.55

combined_width <- (
  panel_continuous_width +
    panel_expression_width +
    panel_beta_width
)

combined_height <- panel_height


# =============================================================================
# Context accent color (Plot 3 point fill)
#
# AMSC data has no categorical context grouping (unlike the T-cell context
# families in fig_4b.R), so this is a single fixed accent rather than a
# lookup table. Uses the mid-tone of the genotype gold ramp below, rather
# than an unrelated purple, so the beta-panel dots read as part of the same
# color story as the rest of the figure.
# =============================================================================

context_color <- "#E9A45F"


# =============================================================================
# Genotype colors
#
# Single-hue tint/shade ramp built off the one genuinely gold swatch from
# the AMSC UMAP color sheet (#D2AD50), rather than combining unrelated
# swatches (an earlier version mixed in a lime-green tone that read as a
# different hue entirely, and a near-white cream that vanished against the
# plot background). This keeps a consistent mustard-gold hue at every
# dosage level. Distinct from the rose condition colors and the
# purple/green/blue hues used elsewhere in the AMSC figures.
# =============================================================================

genotype_colors_base <- c(
  "#F3E3A1",
  "#E9A45F",
  "#C87832"
)


# =============================================================================
# Shared Figure 4 compact theme
# =============================================================================

fig4_theme <- theme_classic(
  base_size = 9
) +
  theme(
    text = element_text(
      color = "black"
    ),
    
    plot.title = element_text(
      size = 10.5,
      face = "bold",
      color = "black",
      hjust = 0,
      margin = margin(b = 2)
    ),
    
    plot.subtitle = element_text(
      size = 8.2,
      color = "grey25",
      hjust = 0,
      margin = margin(b = 3)
    ),
    
    axis.title.x = element_text(
      size = 9.5,
      face = "plain",
      color = "black",
      margin = margin(t = 4)
    ),
    
    axis.title.y = element_text(
      size = 9.5,
      face = "plain",
      color = "black",
      margin = margin(r = 4)
    ),
    
    axis.text.x = element_text(
      size = 8.5,
      face = "plain",
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 8.5,
      face = "plain",
      color = "black"
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.45
    ),
    
    axis.line = element_blank(),
    
    panel.grid = element_blank(),
    
    legend.title = element_text(
      size = 8.5,
      face = "bold",
      color = "black"
    ),
    
    legend.text = element_text(
      size = 8,
      color = "black"
    ),
    
    legend.key.height = unit(
      0.34,
      "cm"
    ),
    
    legend.key.width = unit(
      0.44,
      "cm"
    ),
    
    plot.margin = margin(
      t = 3,
      r = 5,
      b = 3,
      l = 3
    )
  )


# =============================================================================
# Panel-specific frame themes
# =============================================================================

standard_frame_theme <- theme(
  panel.border = element_rect(
    color = "black",
    fill = NA,
    linewidth = panel_border_width
  ),
  axis.line = element_blank()
)

middle_frame_theme <- theme(
  panel.border = element_rect(
    color = "black",
    fill = NA,
    linewidth = middle_panel_border_width
  ),
  axis.line = element_blank()
)


# =============================================================================
# Check phenotype columns
# =============================================================================

if (!file.exists(pheno_file)) {
  stop(
    "Phenotype file not found:\n",
    pheno_file
  )
}

pheno_header <- names(
  fread(
    pheno_file,
    nrows = 0
  )
)

required_cols <- c(
  "individual",
  context,
  gene
)

missing_cols <- setdiff(
  required_cols,
  pheno_header
)

if (length(missing_cols) > 0) {
  stop(
    "Missing required phenotype column(s): ",
    paste(
      missing_cols,
      collapse = ", "
    ),
    "\n\nFirst available columns:\n",
    paste(
      head(
        pheno_header,
        60
      ),
      collapse = ", "
    )
  )
}


# =============================================================================
# Load phenotype
# =============================================================================

pheno <- fread(
  pheno_file,
  select = required_cols
)

pheno <- pheno[
  !is.na(individual) &
    individual != "" &
    is.finite(get(context)) &
    is.finite(get(gene))
]

pheno$individual <- as.character(
  pheno$individual
)


# =============================================================================
# Load dosage
# =============================================================================

if (!file.exists(dosage_file)) {
  stop(
    "Dosage file not found:\n",
    dosage_file,
    "\n\nRun PLINK --recode A for this gene's lead SNP first ",
    "(see get_", gene, "_dosage.sh)."
  )
}

geno_raw <- fread(
  dosage_file
)

meta_cols <- c(
  "FID",
  "IID",
  "PAT",
  "MAT",
  "SEX",
  "PHENOTYPE"
)

marker_cols <- setdiff(
  names(geno_raw),
  meta_cols
)

if (length(marker_cols) != 1) {
  stop(
    "Expected exactly one SNP dosage column in:\n",
    dosage_file,
    "\n\nDetected marker columns:\n",
    paste(
      marker_cols,
      collapse = ", "
    )
  )
}

marker_col <- marker_cols[1]

counted_allele <- sub(
  "^.*_([^_]+)$",
  "\\1",
  marker_col
)

plink_snp_id <- sub(
  "_[^_]+$",
  "",
  marker_col
)

geno <- geno_raw %>%
  rename(
    individual = IID
  ) %>%
  select(
    individual,
    all_of(marker_col)
  ) %>%
  rename(
    dosage = all_of(marker_col)
  )

geno$individual <- as.character(
  geno$individual
)

geno$dosage <- suppressWarnings(
  as.numeric(
    geno$dosage
  )
)

geno$dosage <- as.integer(
  round(
    geno$dosage
  )
)

geno <- geno %>%
  filter(
    dosage %in% c(
      0,
      1,
      2
    )
  )

if (nrow(geno) == 0) {
  stop(
    "No valid genotype dosage values remain."
  )
}


# =============================================================================
# Read SNP alleles from BIM
#
# Single merged PLINK fileset — no per-chromosome BIM lookup needed.
# =============================================================================

bim_file <- paste0(
  geno_prefix_base,
  ".bim"
)

if (!file.exists(bim_file)) {
  stop(
    "BIM file not found:\n",
    bim_file
  )
}

bim <- fread(
  bim_file,
  header = FALSE
)

setnames(
  bim,
  c(
    "CHR",
    "SNP",
    "CM",
    "BP",
    "A1",
    "A2"
  )
)

hit <- bim[
  SNP == plink_snp_id
]

if (nrow(hit) == 0) {
  hit <- bim[
    SNP == lead_snp
  ]
}

if (nrow(hit) == 0) {
  hit <- bim[
    BP == bp
  ]
}

if (nrow(hit) == 0) {
  stop(
    "Could not locate the SNP in the BIM file.\n",
    "PLINK SNP ID: ",
    plink_snp_id,
    "\nLead SNP: ",
    lead_snp,
    "\nBIM file: ",
    bim_file
  )
}

if (nrow(hit) > 1) {
  warning(
    "Multiple BIM rows were found at ",
    lead_snp,
    ". Using the first row."
  )
}

a1 <- as.character(
  hit$A1[1]
)

a2 <- as.character(
  hit$A2[1]
)

if (counted_allele == a1) {
  
  other_allele <- a2
  
} else if (counted_allele == a2) {
  
  other_allele <- a1
  
} else {
  
  warning(
    "Counted allele ",
    counted_allele,
    " did not match BIM alleles ",
    a1,
    "/",
    a2,
    ". Using BIM A1 as the other allele."
  )
  
  other_allele <- a1
}

geno_labels <- c(
  paste0(
    other_allele,
    other_allele
  ),
  
  paste0(
    counted_allele,
    other_allele
  ),
  
  paste0(
    counted_allele,
    counted_allele
  )
)

genotype_colors <- setNames(
  genotype_colors_base,
  geno_labels
)


# =============================================================================
# Merge phenotype and genotype
# =============================================================================

plot_dat <- pheno %>%
  inner_join(
    geno,
    by = "individual"
  ) %>%
  filter(
    !is.na(.data[[context]]),
    !is.na(.data[[gene]]),
    is.finite(.data[[context]]),
    is.finite(.data[[gene]])
  )

if (nrow(plot_dat) == 0) {
  stop(
    "No phenotype-genotype rows remain after merging."
  )
}

plot_dat$genotype <- factor(
  plot_dat$dosage,
  levels = c(
    0,
    1,
    2
  ),
  labels = geno_labels
)


# =============================================================================
# Continuous donor-level dataset
# =============================================================================

donor_cont_dat <- plot_dat %>%
  group_by(
    individual,
    genotype,
    dosage
  ) %>%
  summarise(
    mean_expr = mean(
      .data[[gene]],
      na.rm = TRUE
    ),
    
    mean_context = mean(
      .data[[context]],
      na.rm = TRUE
    ),
    
    n_cells = n(),
    
    .groups = "drop"
  ) %>%
  filter(
    n_cells >= min_cells_per_donor_continuous,
    is.finite(mean_expr),
    is.finite(mean_context)
  )

if (nrow(donor_cont_dat) == 0) {
  stop(
    "No donors remain for the continuous interaction panel."
  )
}

context_sd <- sd(
  donor_cont_dat$mean_context,
  na.rm = TRUE
)

if (
  !is.finite(context_sd) ||
  context_sd == 0
) {
  stop(
    "The donor-level context score has zero variance."
  )
}

donor_cont_dat <- donor_cont_dat %>%
  mutate(
    context_z = as.numeric(
      scale(
        mean_context
      )
    )
  )

donor_cont_dat$genotype <- factor(
  donor_cont_dat$genotype,
  levels = geno_labels
)


# =============================================================================
# Continuous interaction model
# =============================================================================

continuous_fit <- lm(
  mean_expr ~ dosage * context_z,
  data = donor_cont_dat
)

continuous_coef <- summary(
  continuous_fit
)$coefficients

interaction_term <- "dosage:context_z"

if (interaction_term %in% rownames(continuous_coef)) {
  
  continuous_interaction_beta <- continuous_coef[
    interaction_term,
    "Estimate"
  ]
  
  continuous_interaction_se <- continuous_coef[
    interaction_term,
    "Std. Error"
  ]
  
  continuous_interaction_p <- continuous_coef[
    interaction_term,
    "Pr(>|t|)"
  ]
  
} else {
  
  continuous_interaction_beta <- NA_real_
  continuous_interaction_se   <- NA_real_
  continuous_interaction_p    <- NA_real_
}


# =============================================================================
# P-value formatting
# =============================================================================

format_p <- function(p) {
  
  if (!is.finite(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return(
      format(
        p,
        scientific = TRUE,
        digits = 2
      )
    )
  }
  
  formatC(
    p,
    format = "f",
    digits = 3
  )
}

# display label for the context: PC_1 -> ePC1, PC_2 -> ePC2 (others unchanged)
ctx_lab <- sub("^PC_", "ePC", context)

interaction_subtitle <- paste0(
  "Expression ~ dosage × ",
  ctx_lab,
  "; interaction P = ",
  format_p(
    continuous_interaction_p
  )
)


# =============================================================================
# Genotype counts for the left-panel legend
# =============================================================================

continuous_genotype_counts <- donor_cont_dat %>%
  distinct(
    individual,
    genotype
  ) %>%
  count(
    genotype,
    name = "n_donors"
  )

continuous_legend_labels <- setNames(
  rep(
    "",
    length(geno_labels)
  ),
  geno_labels
)

for (g in geno_labels) {
  
  n_g <- continuous_genotype_counts$n_donors[
    match(
      g,
      continuous_genotype_counts$genotype
    )
  ]
  
  if (
    length(n_g) == 0 ||
    is.na(n_g)
  ) {
    n_g <- 0
  }
  
  continuous_legend_labels[g] <- paste0(
    g,
    " (n=",
    n_g,
    ")"
  )
}


# =============================================================================
# Create context quintiles
# =============================================================================

breaks <- quantile(
  plot_dat[[context]],
  probs = seq(
    0,
    1,
    length.out = n_bins + 1
  ),
  na.rm = TRUE,
  type = 7
)

breaks <- unique(
  as.numeric(
    breaks
  )
)

if (length(breaks) < 3) {
  stop(
    "Not enough unique ",
    context,
    " values to create quintiles."
  )
}

actual_n_bins <- length(
  breaks
) - 1

if (actual_n_bins < n_bins) {
  warning(
    "Requested ",
    n_bins,
    " bins but only ",
    actual_n_bins,
    " unique bins could be created."
  )
}

plot_dat$pt_bin_num <- cut(
  plot_dat[[context]],
  breaks = breaks,
  include.lowest = TRUE,
  labels = FALSE
)

bin_labels <- data.frame(
  pt_bin_num = seq_len(
    actual_n_bins
  ),
  
  pt_bin_label = paste0(
    "Q",
    seq_len(
      actual_n_bins
    )
  ),
  
  pt_range = paste0(
    sprintf(
      "%.3f",
      breaks[-length(breaks)]
    ),
    "–",
    sprintf(
      "%.3f",
      breaks[-1]
    )
  )
)

plot_dat <- plot_dat %>%
  left_join(
    bin_labels,
    by = "pt_bin_num"
  )

plot_dat$pt_bin_label <- factor(
  plot_dat$pt_bin_label,
  levels = bin_labels$pt_bin_label
)


# =============================================================================
# Donor-level data within each quintile
# =============================================================================

donor_bin_dat <- plot_dat %>%
  group_by(
    individual,
    genotype,
    dosage,
    pt_bin_num,
    pt_bin_label
  ) %>%
  summarise(
    mean_expr = mean(
      .data[[gene]],
      na.rm = TRUE
    ),
    
    mean_context = mean(
      .data[[context]],
      na.rm = TRUE
    ),
    
    n_cells = n(),
    
    .groups = "drop"
  ) %>%
  filter(
    n_cells >= min_cells_per_donor_bin,
    is.finite(mean_expr),
    is.finite(mean_context)
  )

if (nrow(donor_bin_dat) == 0) {
  stop(
    "No donor-bin rows remain after filtering."
  )
}

donor_bin_dat$pt_bin_label <- factor(
  donor_bin_dat$pt_bin_label,
  levels = bin_labels$pt_bin_label
)

donor_bin_dat$genotype <- factor(
  donor_bin_dat$genotype,
  levels = geno_labels
)


# =============================================================================
# Manual x positions for genotype groups within each quintile
# =============================================================================

donor_bin_dat <- donor_bin_dat %>%
  mutate(
    pt_num = as.numeric(
      factor(
        pt_bin_label,
        levels = bin_labels$pt_bin_label
      )
    ),
    
    geno_num = as.numeric(
      factor(
        genotype,
        levels = geno_labels
      )
    )
  )

geno_center <- mean(
  seq_along(
    geno_labels
  )
)

donor_bin_dat <- donor_bin_dat %>%
  mutate(
    geno_centered = geno_num - geno_center,
    
    x_pos = pt_num +
      geno_centered * group_spread
  )


# =============================================================================
# Estimate dosage beta within each quintile
# =============================================================================

get_beta_by_bin <- function(dat) {
  
  dat %>%
    group_by(
      pt_bin_num,
      pt_bin_label
    ) %>%
    group_modify(
      ~{
        
        current_dat <- .x
        
        if (
          length(
            unique(
              current_dat$dosage
            )
          ) < 2 ||
          nrow(current_dat) < 5
        ) {
          
          return(
            data.frame(
              beta = NA_real_,
              se = NA_real_,
              p = NA_real_,
              n_donors = n_distinct(
                current_dat$individual
              )
            )
          )
        }
        
        fit <- lm(
          mean_expr ~ dosage,
          data = current_dat
        )
        
        sm <- summary(
          fit
        )$coefficients
        
        data.frame(
          beta = sm[
            "dosage",
            "Estimate"
          ],
          
          se = sm[
            "dosage",
            "Std. Error"
          ],
          
          p = sm[
            "dosage",
            "Pr(>|t|)"
          ],
          
          n_donors = n_distinct(
            current_dat$individual
          )
        )
      }
    ) %>%
    ungroup() %>%
    mutate(
      ci_low = beta -
        ci_multiplier * se,
      
      ci_high = beta +
        ci_multiplier * se
    )
}

beta_dat <- get_beta_by_bin(
  donor_bin_dat
)

beta_dat$pt_bin_label <- factor(
  beta_dat$pt_bin_label,
  levels = bin_labels$pt_bin_label
)


# =============================================================================
# Shared expression y-axis for plots 1 and 2
# =============================================================================

expression_range <- range(
  c(
    donor_cont_dat$mean_expr,
    donor_bin_dat$mean_expr
  ),
  finite = TRUE
)

expression_padding <- diff(
  expression_range
) * 0.06

if (
  !is.finite(expression_padding) ||
  expression_padding == 0
) {
  expression_padding <- 0.05
}

expression_limits <- c(
  expression_range[1] -
    expression_padding,
  
  expression_range[2] +
    expression_padding
)


# =============================================================================
# Plot 1: continuous genotype × context interaction
# =============================================================================

p_continuous <- ggplot(
  donor_cont_dat,
  aes(
    x = context_z,
    y = mean_expr,
    color = genotype,
    fill = genotype
  )
) +
  
  geom_point(
    size = continuous_point_size,
    alpha = continuous_alpha,
    stroke = 0
  ) +
  
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.90,
    alpha = 0.14
  ) +
  
  scale_color_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = continuous_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_fill_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = continuous_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_y_continuous(
    limits = expression_limits,
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  labs(
    title = "Genotype × context interaction",
    
    subtitle = interaction_subtitle,
    
    x = paste0(
      ctx_lab,
      " score (z)"
    ),
    
    y = paste0(
      "Donor-level mean ",
      gene,
      " expression"
    )
  ) +
  
  fig4_theme +
  
  standard_frame_theme +
  
  theme(
    legend.position = c(
      0.04,
      0.96
    ),
    
    legend.justification = c(
      0,
      1
    ),
    
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.86
      ),
      color = NA
    ),
    
    legend.key = element_blank()
  )


# =============================================================================
# Plot 2: expression across context quintiles
# =============================================================================

p_quantile_expression <- ggplot(
  donor_bin_dat,
  aes(
    x = x_pos,
    y = mean_expr,
    group = interaction(
      pt_bin_label,
      genotype
    ),
    fill = genotype,
    color = genotype
  )
) +
  
  geom_violin(
    width = violin_width * 1.50,
    trim = TRUE,
    scale = "width",
    alpha = violin_alpha,
    linewidth = violin_linewidth
  ) +
  
  geom_boxplot(
    width = violin_width * 0.70,
    outlier.shape = NA,
    alpha = boxplot_alpha,
    color = "grey30",
    linewidth = boxplot_linewidth
  ) +
  
  geom_point(
    position = position_jitter(
      width = jitter_width,
      height = 0
    ),
    size = point_size,
    alpha = point_alpha,
    stroke = 0
  ) +
  
  scale_fill_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = continuous_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_color_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = continuous_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_x_continuous(
    breaks = seq_along(
      bin_labels$pt_bin_label
    ),
    
    labels = bin_labels$pt_bin_label,
    
    expand = expansion(
      mult = c(
        0.04,
        0.04
      )
    )
  ) +
  
  scale_y_continuous(
    limits = expression_limits,
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  coord_cartesian(
    clip = "off"
  ) +
  
  labs(
    title = "Expression by dosage across context quintiles",
    
    subtitle = paste0(
      ctx_lab,
      " score: low → high"
    ),
    
    x = paste0(
      ctx_lab,
      " quintile"
    ),
    
    y = paste0(
      "Donor-level mean ",
      gene,
      " expression"
    )
  ) +
  
  fig4_theme +
  
  middle_frame_theme +
  
  theme(
    legend.position = "bottom",
    
    legend.direction = "horizontal",
    
    legend.box.margin = margin(
      t = -2,
      r = 0,
      b = -2,
      l = 0
    ),
    
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 3
    )
  ) +
  
  guides(
    color = "none",
    
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE,
      
      override.aes = list(
        alpha = 0.78
      )
    )
  )


# =============================================================================
# Plot 3: dosage beta across quintiles
# =============================================================================

p_quantile_beta <- ggplot(
  beta_dat,
  aes(
    x = pt_bin_label,
    y = beta,
    group = 1
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.45
  ) +
  
  geom_errorbar(
    aes(
      ymin = ci_low,
      ymax = ci_high
    ),
    width = 0.08,
    linewidth = 0.60,
    color = "grey30",
    na.rm = TRUE
  ) +
  
  geom_line(
    linewidth = 0.75,
    color = "grey25",
    na.rm = TRUE
  ) +
  
  geom_point(
    shape = 21,
    size = 2.70,
    fill = context_color,
    color = "black",
    stroke = 0.45,
    na.rm = TRUE
  ) +
  
  scale_x_discrete(
    drop = FALSE,
    
    expand = expansion(
      mult = c(
        0.10,
        0.10
      )
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.10,
        0.12
      )
    )
  ) +
  
  labs(
    title = "Estimated genotype effect",
    
    subtitle = "Per-allele dosage effect with 95% CI",
    
    x = paste0(
      ctx_lab,
      " quintile"
    ),
    
    y = "Effect on expression"
  ) +
  
  fig4_theme +
  
  standard_frame_theme +
  
  theme(
    legend.position = "none",
    
    plot.title = element_text(
      size = 9.5,
      face = "bold",
      color = "black",
      hjust = 0
    ),
    
    plot.subtitle = element_text(
      size = 7.8,
      color = "grey25",
      hjust = 0
    ),
    
    axis.title.x = element_text(
      size = 8.5,
      color = "black"
    ),
    
    axis.title.y = element_text(
      size = 8.5,
      color = "black"
    ),
    
    axis.text.x = element_text(
      size = 8.2,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 8.2,
      color = "black"
    )
  )


# =============================================================================
# Directly combine all three plots
#
# No nested patchwork objects.
# =============================================================================

p_continuous_combined <- p_continuous +
  theme(
    legend.position = "none"
  )

combined_three <- p_continuous_combined +
  p_quantile_expression +
  p_quantile_beta +
  plot_layout(
    widths = c(
      panel_continuous_width,
      panel_expression_width,
      panel_beta_width
    )
  )


# =============================================================================
# Safe output names
# =============================================================================

safe_gene <- gsub(
  "[^A-Za-z0-9_.-]",
  "_",
  gene
)

safe_context <- gsub(
  "[^A-Za-z0-9_.-]",
  "_",
  context
)

safe_snp <- gsub(
  "[^A-Za-z0-9_.-]",
  "_",
  lead_snp
)


# =============================================================================
# Output paths
# =============================================================================

out_continuous_pdf <- file.path(
  out_dir,
  paste0(
    "adipo_continuous_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".pdf"
  )
)

out_continuous_png <- sub(
  "\\.pdf$",
  ".png",
  out_continuous_pdf
)

out_expression_pdf <- file.path(
  out_dir,
  paste0(
    "adipo_expression_quintiles_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".pdf"
  )
)

out_expression_png <- sub(
  "\\.pdf$",
  ".png",
  out_expression_pdf
)

out_beta_pdf <- file.path(
  out_dir,
  paste0(
    "adipo_dosage_beta_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".pdf"
  )
)

out_beta_png <- sub(
  "\\.pdf$",
  ".png",
  out_beta_pdf
)

out_combined_pdf <- file.path(
  out_dir,
  paste0(
    "adipo_three_panels_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".pdf"
  )
)

out_combined_png <- sub(
  "\\.pdf$",
  ".png",
  out_combined_pdf
)


# =============================================================================
# Save standalone continuous plot
# =============================================================================

ggsave(
  filename = out_continuous_pdf,
  plot = p_continuous,
  width = panel_continuous_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_continuous_png,
  plot = p_continuous,
  width = panel_continuous_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save standalone expression plot
# =============================================================================

ggsave(
  filename = out_expression_pdf,
  plot = p_quantile_expression,
  width = panel_expression_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_expression_png,
  plot = p_quantile_expression,
  width = panel_expression_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save standalone beta plot
# =============================================================================

ggsave(
  filename = out_beta_pdf,
  plot = p_quantile_beta,
  width = panel_beta_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_beta_png,
  plot = p_quantile_beta,
  width = panel_beta_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save combined three-panel figure
# =============================================================================

ggsave(
  filename = out_combined_pdf,
  plot = combined_three,
  width = combined_width,
  height = combined_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_combined_png,
  plot = combined_three,
  width = combined_width,
  height = combined_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save analysis tables
# =============================================================================

out_continuous_table <- file.path(
  out_dir,
  paste0(
    "adipo_continuous_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_donor_bin_table <- file.path(
  out_dir,
  paste0(
    "adipo_donor_bins_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_beta_table <- file.path(
  out_dir,
  paste0(
    "adipo_dosage_beta_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_model_table <- file.path(
  out_dir,
  paste0(
    "adipo_interaction_model_",
    safe_gene,
    "_",
    safe_context,
    "_",
    safe_snp,
    ".tsv"
  )
)

fwrite(
  donor_cont_dat,
  out_continuous_table,
  sep = "\t"
)

fwrite(
  donor_bin_dat,
  out_donor_bin_table,
  sep = "\t"
)

fwrite(
  beta_dat,
  out_beta_table,
  sep = "\t"
)

continuous_model_table <- data.table(
  gene = gene,
  context = context,
  snp = lead_snp,
  
  interaction_beta = continuous_interaction_beta,
  interaction_se = continuous_interaction_se,
  interaction_p = continuous_interaction_p,
  
  n_donors = n_distinct(
    donor_cont_dat$individual
  ),
  
  n_rows = nrow(
    donor_cont_dat
  )
)

fwrite(
  continuous_model_table,
  out_model_table,
  sep = "\t"
)


# =============================================================================
# Display
# =============================================================================

print(
  combined_three
)


# =============================================================================
# Completion report
# =============================================================================

message("")
message("============================================================")
message("Adipocyte continuous-context plots complete")
message("============================================================")

message("Gene: ", gene)
message("Context: ", context)
message("SNP: ", lead_snp)

message("")
message("Frame widths:")
message("  Left panel: ", panel_border_width)
message("  Middle panel: ", middle_panel_border_width)
message("  Right panel: ", panel_border_width)

message("")
message("Internal middle-panel outlines:")
message("  Violin: ", violin_linewidth)
message("  Boxplot: ", boxplot_linewidth)

message("")
message("Dimensions:")
message(
  "  Continuous: ",
  panel_continuous_width,
  " × ",
  panel_height,
  " in"
)
message(
  "  Expression: ",
  panel_expression_width,
  " × ",
  panel_height,
  " in"
)
message(
  "  Beta: ",
  panel_beta_width,
  " × ",
  panel_height,
  " in"
)
message(
  "  Combined: ",
  combined_width,
  " × ",
  combined_height,
  " in"
)

message("")
message("PNG resolution: ", png_dpi, " dpi")

message("")
message("Saved standalone plots:")
message("  ", out_continuous_pdf)
message("  ", out_continuous_png)
message("  ", out_expression_pdf)
message("  ", out_expression_png)
message("  ", out_beta_pdf)
message("  ", out_beta_png)

message("")
message("Saved combined plot:")
message("  ", out_combined_pdf)
message("  ", out_combined_png)

message("")
message("Saved tables:")
message("  ", out_continuous_table)
message("  ", out_donor_bin_table)
message("  ", out_beta_table)
message("  ", out_model_table)
