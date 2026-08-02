#!/usr/bin/env Rscript

# =============================================================================
# fig_nk_sex.R
#
# Genotype-by-sex interaction plot in NK cells
#
# Sex coding:
#   1 = Male
#   2 = Female
#
# Default example:
#   Gene: ATP1A3
#   Lead SNP: 19:41810644
#
# Panel 1:
#   Donor-level ATP1A3 expression by genotype in males and females
#   Violin + internal boxplot + donor points
#
# Panel 2:
#   Per-allele dosage effect in males and females
#   Effect estimate ± 95% CI
#
# Interaction model:
#   donor-level mean expression ~ dosage * sex
#
# Usage:
#   Rscript fig_nk_sex.R
#
# Optional:
#   Rscript fig_nk_sex.R ATP1A3 19:41810644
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
  "ATP1A3"
}

lead_snp <- if (length(args) >= 2) {
  args[2]
} else {
  "19:41810644"
}

context <- "sex"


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
    "Lead SNP must be provided as chromosome:position, for example ",
    "19:41810644."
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
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/phenofile/0430/nk_0521.tsv"
)

marker_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.5.7_results/manuscript/plots/",
  "nk/markers"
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
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.3/plink_files/",
  "full_genome_chr"
)


# =============================================================================
# Output directory
# =============================================================================

out_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.5.7_results/manuscript/plots/",
  "nk/sex"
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

# Right (beta) panel border
panel_border_width <- 0.55

# Left (expression) panel is the WIDEST panel. In the combined patchwork export
# a wider panel's border renders visibly thicker at the same linewidth, so give
# the widest panel a thinner number to make the frames look equal — the same
# technique fig_4b uses (its widest panel = 0.30). The left panel here (4.60 in)
# is wider than fig_4b's widest (3.75 in), so it needs to be a touch thinner.
left_panel_border_width <- 0.26

violin_linewidth  <- 0.24
boxplot_linewidth <- 0.26

png_dpi <- 600


# =============================================================================
# Plot dimensions
# =============================================================================

panel_height <- 3.80

panel_expression_width <- 4.60
panel_beta_width       <- 2.00

combined_width <- (
  panel_expression_width +
    panel_beta_width
)

combined_height <- panel_height


# =============================================================================
# Sex levels and colors
# =============================================================================

sex_levels <- c(
  "Male",
  "Female"
)

sex_colors <- c(
  "Male"   = "#9AB7D3",
  "Female" = "#D9A6C4"
)


# =============================================================================
# Genotype colors
# =============================================================================

base_genotype_colors <- c(
  "#D7C8EA",
  "#8FA4D8",
  "#6F5FA8"
)


# =============================================================================
# Shared compact theme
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
# Panel frame themes
#
# The left (expression) panel is wider than the right (beta) panel, so an
# identical numeric linewidth renders thicker on the left in the combined
# export. Give the wider (left) panel a thinner border so the two frames look
# equal — same technique as fig_4b (widest panel gets the thinner border).
# =============================================================================

# Standard frame (right / beta panel)
standard_frame_theme <- theme(
  panel.border = element_rect(
    color = "black",
    fill = NA,
    linewidth = panel_border_width
  ),
  
  axis.line = element_blank()
)

# Thinner frame (left / expression panel)
left_frame_theme <- theme(
  panel.border = element_rect(
    color = "black",
    fill = NA,
    linewidth = left_panel_border_width
  ),
  
  axis.line = element_blank()
)


# =============================================================================
# Check phenotype file and columns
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

setnames(
  pheno,
  old = context,
  new = "sex_raw"
)

pheno$individual <- as.character(
  pheno$individual
)

pheno$sex_raw <- as.character(
  pheno$sex_raw
)

pheno[[gene]] <- suppressWarnings(
  as.numeric(
    pheno[[gene]]
  )
)


# =============================================================================
# Convert sex coding
#
# 1 = Male
# 2 = Female
# =============================================================================

pheno <- pheno %>%
  mutate(
    sex_numeric = suppressWarnings(
      as.numeric(
        sex_raw
      )
    ),
    
    sex_label = case_when(
      sex_numeric == 1 ~ "Male",
      sex_numeric == 2 ~ "Female",
      
      tolower(trimws(sex_raw)) %in% c(
        "male",
        "m"
      ) ~ "Male",
      
      tolower(trimws(sex_raw)) %in% c(
        "female",
        "f"
      ) ~ "Female",
      
      TRUE ~ NA_character_
    ),
    
    sex_label = factor(
      sex_label,
      levels = sex_levels
    )
  ) %>%
  filter(
    !is.na(individual),
    individual != "",
    !is.na(sex_label),
    is.finite(.data[[gene]])
  )

if (nrow(pheno) == 0) {
  stop(
    "No valid phenotype rows remain after filtering."
  )
}

message("")
message("Cell counts by sex:")

print(
  pheno %>%
    count(
      sex_label,
      name = "n_cells"
    )
)


# =============================================================================
# Load dosage
# =============================================================================

if (!file.exists(dosage_file)) {
  stop(
    "Dosage file not found:\n",
    dosage_file,
    "\n\nRun get_ATP1A3_dosage.sh first."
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


# =============================================================================
# Parse counted allele and SNP ID
# =============================================================================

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


# =============================================================================
# Prepare genotype data
# =============================================================================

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
# =============================================================================

bim_file <- paste0(
  geno_prefix_base,
  chr,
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
  base_genotype_colors,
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
    !is.na(sex_label),
    is.finite(.data[[gene]]),
    dosage %in% c(
      0,
      1,
      2
    )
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

plot_dat$sex_label <- factor(
  plot_dat$sex_label,
  levels = sex_levels
)


# =============================================================================
# Donor-level expression
# =============================================================================

donor_sex_dat <- plot_dat %>%
  group_by(
    individual,
    sex_label,
    genotype,
    dosage
  ) %>%
  summarise(
    mean_expr = mean(
      .data[[gene]],
      na.rm = TRUE
    ),
    
    n_cells = n(),
    
    .groups = "drop"
  ) %>%
  filter(
    n_cells >= min_cells_per_donor,
    is.finite(mean_expr)
  )

if (nrow(donor_sex_dat) == 0) {
  stop(
    "No donors remain after requiring at least ",
    min_cells_per_donor,
    " NK cells per donor."
  )
}

donor_sex_dat$sex_label <- factor(
  donor_sex_dat$sex_label,
  levels = sex_levels
)

donor_sex_dat$genotype <- factor(
  donor_sex_dat$genotype,
  levels = geno_labels
)


# =============================================================================
# Donor counts
# =============================================================================

sex_counts <- donor_sex_dat %>%
  distinct(
    individual,
    sex_label
  ) %>%
  count(
    sex_label,
    name = "n_donors"
  )

message("")
message("Donor counts after filtering:")

print(
  sex_counts
)


# =============================================================================
# Interaction model
#
# Male is the reference group.
#
# Interaction coefficient:
#   Female dosage effect minus Male dosage effect
# =============================================================================

interaction_fit <- lm(
  mean_expr ~ dosage * sex_label,
  data = donor_sex_dat
)

interaction_coef <- summary(
  interaction_fit
)$coefficients

interaction_terms <- grep(
  "dosage.*sex_label|sex_label.*dosage",
  rownames(interaction_coef),
  value = TRUE
)

if (length(interaction_terms) >= 1) {
  
  interaction_term <- interaction_terms[1]
  
  interaction_beta <- interaction_coef[
    interaction_term,
    "Estimate"
  ]
  
  interaction_se <- interaction_coef[
    interaction_term,
    "Std. Error"
  ]
  
  interaction_p <- interaction_coef[
    interaction_term,
    "Pr(>|t|)"
  ]
  
} else {
  
  interaction_term <- NA_character_
  interaction_beta <- NA_real_
  interaction_se   <- NA_real_
  interaction_p    <- NA_real_
}


# =============================================================================
# P-value formatter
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


# =============================================================================
# Sex axis labels with donor counts
# =============================================================================

sex_axis_labels <- setNames(
  sex_levels,
  sex_levels
)

for (current_sex in sex_levels) {
  
  current_n <- sex_counts$n_donors[
    match(
      current_sex,
      sex_counts$sex_label
    )
  ]
  
  if (
    length(current_n) == 0 ||
    is.na(current_n)
  ) {
    current_n <- 0
  }
  
  sex_axis_labels[current_sex] <- paste0(
    current_sex,
    "\n(n=",
    current_n,
    ")"
  )
}


# =============================================================================
# Genotype legend labels
# =============================================================================

genotype_counts <- donor_sex_dat %>%
  distinct(
    individual,
    genotype
  ) %>%
  count(
    genotype,
    name = "n_donors"
  )

genotype_legend_labels <- setNames(
  rep(
    "",
    length(geno_labels)
  ),
  geno_labels
)

for (current_genotype in geno_labels) {
  
  current_n <- genotype_counts$n_donors[
    match(
      current_genotype,
      genotype_counts$genotype
    )
  ]
  
  if (
    length(current_n) == 0 ||
    is.na(current_n)
  ) {
    current_n <- 0
  }
  
  genotype_legend_labels[current_genotype] <- paste0(
    current_genotype,
    " (n=",
    current_n,
    ")"
  )
}


# =============================================================================
# Manual genotype positions within each sex
# =============================================================================

donor_sex_dat <- donor_sex_dat %>%
  mutate(
    sex_num = as.numeric(
      factor(
        sex_label,
        levels = sex_levels
      )
    ),
    
    genotype_num = as.numeric(
      factor(
        genotype,
        levels = geno_labels
      )
    )
  )

genotype_center <- mean(
  seq_along(
    geno_labels
  )
)

donor_sex_dat <- donor_sex_dat %>%
  mutate(
    genotype_centered = genotype_num -
      genotype_center,
    
    x_pos = sex_num +
      genotype_centered * group_spread
  )


# =============================================================================
# Estimate dosage effect within each sex
# =============================================================================

get_beta_by_sex <- function(dat) {
  
  dat %>%
    group_by(
      sex_label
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
        
        coefficient_table <- summary(
          fit
        )$coefficients
        
        data.frame(
          beta = coefficient_table[
            "dosage",
            "Estimate"
          ],
          
          se = coefficient_table[
            "dosage",
            "Std. Error"
          ],
          
          p = coefficient_table[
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

beta_dat <- get_beta_by_sex(
  donor_sex_dat
)

beta_dat$sex_label <- factor(
  beta_dat$sex_label,
  levels = sex_levels
)


# =============================================================================
# Plot 1: expression by genotype and sex  (LEFT panel — thin frame)
# =============================================================================

interaction_subtitle <- paste0(
  "Expression ~ dosage × sex; interaction P = ",
  format_p(
    interaction_p
  )
)

p_expression <- ggplot(
  donor_sex_dat,
  aes(
    x = x_pos,
    y = mean_expr,
    
    group = interaction(
      sex_label,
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
    labels = genotype_legend_labels[
      geno_labels
    ],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_color_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = genotype_legend_labels[
      geno_labels
    ],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_x_continuous(
    breaks = seq_along(
      sex_levels
    ),
    
    labels = sex_axis_labels[
      sex_levels
    ],
    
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
        0.04,
        0.08
      )
    )
  ) +
  
  coord_cartesian(
    clip = "off"
  ) +
  
  labs(
    title = "Genotype × sex interaction",
    
    subtitle = interaction_subtitle,
    
    x = "Sex",
    
    y = paste0(
      "Donor-level mean ",
      gene,
      " expression"
    )
  ) +
  
  fig4_theme +
  
  left_frame_theme +
  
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
# Plot 2: dosage effect by sex  (RIGHT panel — standard frame)
# =============================================================================

p_beta <- ggplot(
  beta_dat,
  aes(
    x = sex_label,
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
    aes(
      fill = sex_label
    ),
    shape = 21,
    size = 2.70,
    color = "black",
    stroke = 0.45,
    na.rm = TRUE
  ) +
  
  scale_fill_manual(
    values = sex_colors,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    labels = sex_axis_labels[
      sex_levels
    ],
    
    drop = FALSE,
    
    expand = expansion(
      mult = c(
        0.18,
        0.18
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
    
    x = "Sex",
    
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
# Combine panels
# =============================================================================

combined_plot <- p_expression +
  p_beta +
  plot_layout(
    widths = c(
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

safe_snp <- gsub(
  "[^A-Za-z0-9_.-]",
  "_",
  lead_snp
)


# =============================================================================
# Output paths
# =============================================================================

out_expression_pdf <- file.path(
  out_dir,
  paste0(
    "nk_sex_expression_",
    safe_gene,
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
    "nk_sex_beta_",
    safe_gene,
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
    "nk_sex_combined_",
    safe_gene,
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
# Save standalone expression plot
# =============================================================================

ggsave(
  filename = out_expression_pdf,
  plot = p_expression,
  width = panel_expression_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_expression_png,
  plot = p_expression,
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
  plot = p_beta,
  width = panel_beta_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_beta_png,
  plot = p_beta,
  width = panel_beta_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save combined plot
# =============================================================================

ggsave(
  filename = out_combined_pdf,
  plot = combined_plot,
  width = combined_width,
  height = combined_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_combined_png,
  plot = combined_plot,
  width = combined_width,
  height = combined_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save analysis tables
# =============================================================================

out_donor_table <- file.path(
  out_dir,
  paste0(
    "nk_sex_donor_expression_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_beta_table <- file.path(
  out_dir,
  paste0(
    "nk_sex_dosage_beta_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_model_table <- file.path(
  out_dir,
  paste0(
    "nk_sex_interaction_model_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_coefficient_table <- file.path(
  out_dir,
  paste0(
    "nk_sex_full_model_coefficients_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

fwrite(
  donor_sex_dat,
  out_donor_table,
  sep = "\t"
)

fwrite(
  beta_dat,
  out_beta_table,
  sep = "\t"
)

interaction_model_table <- data.table(
  gene = gene,
  context = context,
  snp = lead_snp,
  
  reference_sex = "Male",
  
  interaction_contrast = paste0(
    "Dosage effect in Female minus ",
    "dosage effect in Male"
  ),
  
  interaction_term = interaction_term,
  interaction_beta = interaction_beta,
  interaction_se = interaction_se,
  interaction_p = interaction_p,
  
  min_cells_per_donor = min_cells_per_donor,
  
  n_unique_donors = n_distinct(
    donor_sex_dat$individual
  ),
  
  n_donor_rows = nrow(
    donor_sex_dat
  )
)

fwrite(
  interaction_model_table,
  out_model_table,
  sep = "\t"
)

full_model_coefficients <- as.data.table(
  interaction_coef,
  keep.rownames = "term"
)

setnames(
  full_model_coefficients,
  old = c(
    "Estimate",
    "Std. Error",
    "t value",
    "Pr(>|t|)"
  ),
  new = c(
    "estimate",
    "standard_error",
    "t_value",
    "p_value"
  )
)

fwrite(
  full_model_coefficients,
  out_coefficient_table,
  sep = "\t"
)


# =============================================================================
# Display
# =============================================================================

print(
  combined_plot
)


# =============================================================================
# Completion report
# =============================================================================

message("")
message("============================================================")
message("NK genotype-by-sex plots complete")
message("============================================================")

message("Gene: ", gene)
message("SNP: ", lead_snp)

message("")
message("Frame widths:")
message("  Left (expression) panel: ", left_panel_border_width)
message("  Right (beta) panel: ", panel_border_width)

message("")
message("Sex coding:")
message("  1 = Male")
message("  2 = Female")

message("")
message("Interaction model:")
message("  mean expression ~ dosage * sex")
message("  Reference sex: Male")

message(
  "  Interaction beta: ",
  signif(
    interaction_beta,
    4
  )
)

message(
  "  Interaction SE: ",
  signif(
    interaction_se,
    4
  )
)

message(
  "  Interaction P: ",
  format_p(
    interaction_p
  )
)

message("")
message(
  "Minimum NK cells per donor: ",
  min_cells_per_donor
)

message(
  "Unique donors: ",
  n_distinct(
    donor_sex_dat$individual
  )
)

message("")
message("Saved standalone plots:")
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
message("  ", out_donor_table)
message("  ", out_beta_table)
message("  ", out_model_table)
message("  ", out_coefficient_table)

message("")
message("PNG resolution: ", png_dpi, " dpi")
message("============================================================")
