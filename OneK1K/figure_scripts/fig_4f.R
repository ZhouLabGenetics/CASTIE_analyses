#!/usr/bin/env Rscript

# =============================================================================
# fig_mono_celltype.R
#
# Genotype-by-dichotomous-cell-state plot for monocytes
#
# Cell-type coding:
#   0 = Classical monocytes
#   1 = Non-classical monocytes
#
# Panel 1:
#   Donor-level expression by genotype within each monocyte subtype
#   Violin + internal boxplot + donor points
#
# Panel 2:
#   Per-allele dosage effect within each monocyte subtype
#   Effect estimate ± 95% CI
#
# Interaction model:
#   donor-level mean expression ~ dosage * cell_type
#
# Default gene:
#   RNASET2
#
# Default lead SNP:
#   6:167370211
#
# Usage:
#   Rscript fig_mono_celltype.R
#
# Or for another gene with dosage_<GENE>.raw already generated:
#   Rscript fig_mono_celltype.R GENE
#
# Example:
#   Rscript fig_mono_celltype.R RNASET2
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
  "RNASET2"
}

context <- "cell_type"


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
  "saige-dynamic/phenofile/0430/",
  "Mono_all_sc_SCT_pheno_cov_readcounts_phate_cell_cycle_0203.tsv"
)

marker_dir <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/0.2.5.7_results/manuscript/plots/",
  "mono/markers"
)

dosage_file <- file.path(
  marker_dir,
  paste0(
    "dosage_",
    gene,
    ".raw"
  )
)

gene_loc_file <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/genelocationfile/",
  "GeneLocations.renamegene2.tsv"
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
  "mono/cell_type"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Analysis settings
# =============================================================================

min_cells_per_donor_celltype <- 10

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

# Left (expression) panel is the WIDEST panel; a wider panel's border renders
# visibly thicker at the same linewidth in the combined export, so give it a
# thinner number so the two frames look equal (same technique as fig_4b /
# fig_nk_sex; left panel here is 4.60 in vs right 2.00 in).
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
# Cell-type labels and colors
# =============================================================================

cell_type_levels <- c(
  "Classical",
  "Non-classical"
)

cell_type_colors <- c(
  "Classical"     = "#D9A6C4",
  "Non-classical" = "#B76AA5"
)


# =============================================================================
# Shared compact plotting theme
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
# Panel border themes
#
# The left (expression) panel is wider than the right (beta) panel, so an
# identical linewidth renders thicker on the left in the combined export.
# Give the wider (left) panel a thinner border so the two frames look equal
# (same technique as fig_4b / fig_nk_sex: the widest panel gets a thinner border).
# =============================================================================

# Standard frame (right / beta panel)
frame_theme <- theme(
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
# Check phenotype file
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
    "\n\nAvailable columns include:\n",
    paste(
      head(
        pheno_header,
        50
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
  new = "cell_type_raw"
)

pheno$individual <- as.character(
  pheno$individual
)

pheno$cell_type_raw <- as.character(
  pheno$cell_type_raw
)

pheno[[gene]] <- suppressWarnings(
  as.numeric(
    pheno[[gene]]
  )
)


# =============================================================================
# Convert binary cell-type variable
#
# 0 = Classical
# 1 = Non-classical
# =============================================================================

pheno <- pheno %>%
  mutate(
    cell_type_label = case_when(
      cell_type_raw == "0" ~ "Classical",
      cell_type_raw == "1" ~ "Non-classical",
      
      tolower(cell_type_raw) == "classical" ~ "Classical",
      
      tolower(cell_type_raw) %in% c(
        "non-classical",
        "non_classical",
        "nonclassical"
      ) ~ "Non-classical",
      
      TRUE ~ NA_character_
    ),
    
    cell_type_label = factor(
      cell_type_label,
      levels = cell_type_levels
    )
  ) %>%
  filter(
    !is.na(individual),
    individual != "",
    !is.na(cell_type_label),
    is.finite(.data[[gene]])
  )

if (nrow(pheno) == 0) {
  stop(
    "No valid phenotype rows remain after filtering."
  )
}

message("")
message("Phenotype cell counts:")

print(
  pheno %>%
    count(
      cell_type_label,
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
    "\n\nExpected file:\n",
    file.path(
      marker_dir,
      paste0(
        "dosage_",
        gene,
        ".raw"
      )
    )
  )
}

geno <- fread(
  dosage_file
)

meta_cols <- c(
  "FID",
  "PAT",
  "MAT",
  "SEX",
  "PHENOTYPE",
  "IID"
)

marker_cols <- setdiff(
  colnames(geno),
  meta_cols
)

if (length(marker_cols) != 1) {
  stop(
    "Expected exactly one marker column in:\n",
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
# Parse SNP and counted allele
# =============================================================================

counted_allele <- sub(
  "^.*_([^_]+)$",
  "\\1",
  marker_col
)

snp_id <- sub(
  "_[^_]+$",
  "",
  marker_col
)

snp_chrpos <- sub(
  "^([^:]+:[0-9]+):.*$",
  "\\1",
  snp_id
)

if (!grepl("^[^:]+:[0-9]+$", snp_chrpos)) {
  warning(
    "Could not cleanly parse chromosome:position from marker name: ",
    marker_col,
    ". Using SNP ID in output name."
  )
  
  snp_chrpos <- snp_id
}


# =============================================================================
# Prepare dosage
# =============================================================================

geno <- geno %>%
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
    "No valid genotype dosage rows remain."
  )
}


# =============================================================================
# Determine chromosome for BIM lookup
# =============================================================================

if (!file.exists(gene_loc_file)) {
  stop(
    "Gene-location file not found:\n",
    gene_loc_file
  )
}

gene_loc <- fread(
  gene_loc_file
)

if (
  !"gene_name" %in% names(gene_loc) ||
  !"seqid" %in% names(gene_loc)
) {
  stop(
    "Gene-location file must contain gene_name and seqid."
  )
}

chr <- gene_loc[
  gene_name == gene,
  seqid
][1]

if (
  length(chr) == 0 ||
  is.na(chr)
) {
  stop(
    "Could not find chromosome for gene: ",
    gene
  )
}

chr <- as.character(
  chr
)

chr <- sub(
  "^chr",
  "",
  chr,
  ignore.case = TRUE
)


# =============================================================================
# Read alleles from BIM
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

colnames(bim) <- c(
  "CHR",
  "SNP",
  "CM",
  "BP",
  "A1",
  "A2"
)

hit <- bim[
  SNP == snp_id
]

if (nrow(hit) == 0) {
  hit <- bim[
    SNP == snp_chrpos
  ]
}

if (
  nrow(hit) == 0 &&
  grepl("^[^:]+:[0-9]+$", snp_chrpos)
) {
  target_bp <- suppressWarnings(
    as.integer(
      sub(
        "^.*:",
        "",
        snp_chrpos
      )
    )
  )
  
  hit <- bim[
    BP == target_bp
  ]
}

if (nrow(hit) == 0) {
  stop(
    "SNP not found in BIM.\n",
    "SNP ID: ",
    snp_id,
    "\nChromosome-position: ",
    snp_chrpos,
    "\nBIM: ",
    bim_file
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
    " did not match BIM A1/A2: ",
    a1,
    "/",
    a2,
    ". Using A1 as the other allele."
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


# =============================================================================
# Genotype colors
# =============================================================================

genotype_colors <- setNames(
  c(
    "#D7C8EA",
    "#8FA4D8",
    "#6F5FA8"
  ),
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
    !is.na(cell_type_label),
    !is.na(.data[[gene]]),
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

plot_dat$cell_type_label <- factor(
  plot_dat$cell_type_label,
  levels = cell_type_levels
)


# =============================================================================
# Donor-level expression within each cell type
# =============================================================================

donor_cell_dat <- plot_dat %>%
  group_by(
    individual,
    cell_type_label,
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
    n_cells >= min_cells_per_donor_celltype,
    is.finite(mean_expr)
  )

if (nrow(donor_cell_dat) == 0) {
  stop(
    "No donor-cell-type rows remain after requiring at least ",
    min_cells_per_donor_celltype,
    " cells per donor and cell type."
  )
}

donor_cell_dat$cell_type_label <- factor(
  donor_cell_dat$cell_type_label,
  levels = cell_type_levels
)

donor_cell_dat$genotype <- factor(
  donor_cell_dat$genotype,
  levels = geno_labels
)


# =============================================================================
# Report donor counts
# =============================================================================

donor_counts <- donor_cell_dat %>%
  distinct(
    individual,
    cell_type_label
  ) %>%
  count(
    cell_type_label,
    name = "n_donors"
  )

message("")
message("Donor counts after filtering:")

print(
  donor_counts
)


# =============================================================================
# Interaction model
#
# Reference cell type:
#   Classical
#
# Interaction coefficient:
#   Difference in per-allele dosage effect between
#   Non-classical and Classical monocytes
# =============================================================================

interaction_fit <- lm(
  mean_expr ~ dosage * cell_type_label,
  data = donor_cell_dat
)

interaction_coef <- summary(
  interaction_fit
)$coefficients

interaction_terms <- grep(
  "dosage.*cell_type_label|cell_type_label.*dosage",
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


# =============================================================================
# Cell-type labels with donor counts
# =============================================================================

cell_type_axis_labels <- setNames(
  cell_type_levels,
  cell_type_levels
)

for (ct in cell_type_levels) {
  
  n_ct <- donor_counts$n_donors[
    match(
      ct,
      donor_counts$cell_type_label
    )
  ]
  
  if (
    length(n_ct) == 0 ||
    is.na(n_ct)
  ) {
    n_ct <- 0
  }
  
  cell_type_axis_labels[ct] <- paste0(
    ct,
    "\n(n=",
    n_ct,
    ")"
  )
}


# =============================================================================
# Genotype legend labels with unique donor counts
# =============================================================================

genotype_counts <- donor_cell_dat %>%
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

for (g in geno_labels) {
  
  n_g <- genotype_counts$n_donors[
    match(
      g,
      genotype_counts$genotype
    )
  ]
  
  if (
    length(n_g) == 0 ||
    is.na(n_g)
  ) {
    n_g <- 0
  }
  
  genotype_legend_labels[g] <- paste0(
    g,
    " (n=",
    n_g,
    ")"
  )
}


# =============================================================================
# Manual x positions
# =============================================================================

donor_cell_dat <- donor_cell_dat %>%
  mutate(
    cell_type_num = as.numeric(
      factor(
        cell_type_label,
        levels = cell_type_levels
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

donor_cell_dat <- donor_cell_dat %>%
  mutate(
    geno_centered = geno_num - geno_center,
    
    x_pos = cell_type_num +
      geno_centered * group_spread
  )


# =============================================================================
# Estimate dosage effect within each cell type
# =============================================================================

get_beta_by_celltype <- function(dat) {
  
  dat %>%
    group_by(
      cell_type_label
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

beta_dat <- get_beta_by_celltype(
  donor_cell_dat
)

beta_dat$cell_type_label <- factor(
  beta_dat$cell_type_label,
  levels = cell_type_levels
)


# =============================================================================
# Plot 1: expression by genotype and monocyte subtype  (LEFT panel — thin frame)
# =============================================================================

interaction_subtitle <- paste0(
  "Expression ~ dosage × cell type; interaction P = ",
  format_p(
    interaction_p
  )
)

p_expression <- ggplot(
  donor_cell_dat,
  aes(
    x = x_pos,
    y = mean_expr,
    group = interaction(
      cell_type_label,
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
    labels = genotype_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_color_manual(
    values = genotype_colors,
    breaks = geno_labels,
    labels = genotype_legend_labels[geno_labels],
    drop = FALSE,
    name = "Genotype"
  ) +
  
  scale_x_continuous(
    breaks = seq_along(
      cell_type_levels
    ),
    
    labels = cell_type_axis_labels[
      cell_type_levels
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
    title = "Genotype × monocyte subtype interaction",
    
    subtitle = interaction_subtitle,
    
    x = "Monocyte subtype",
    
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
# Plot 2: dosage effect within each monocyte subtype  (RIGHT panel — standard frame)
# =============================================================================

p_beta <- ggplot(
  beta_dat,
  aes(
    x = cell_type_label,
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
      fill = cell_type_label
    ),
    shape = 21,
    size = 2.70,
    color = "black",
    stroke = 0.45,
    na.rm = TRUE
  ) +
  
  scale_fill_manual(
    values = cell_type_colors,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    labels = cell_type_axis_labels[
      cell_type_levels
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
    
    x = "Monocyte subtype",
    
    y = "Effect on expression"
  ) +
  
  fig4_theme +
  
  frame_theme +
  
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
      size = 8.0,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 8.2,
      color = "black"
    )
  )


# =============================================================================
# Combine plots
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
  snp_chrpos
)


# =============================================================================
# Output paths
# =============================================================================

out_expression_pdf <- file.path(
  out_dir,
  paste0(
    "mono_celltype_expression_",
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
    "mono_celltype_beta_",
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
    "mono_celltype_combined_",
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
# Save expression plot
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
# Save beta plot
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
# Save data tables
# =============================================================================

out_donor_table <- file.path(
  out_dir,
  paste0(
    "mono_celltype_donor_expression_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_beta_table <- file.path(
  out_dir,
  paste0(
    "mono_celltype_dosage_beta_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_model_table <- file.path(
  out_dir,
  paste0(
    "mono_celltype_interaction_model_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

out_full_coefficient_table <- file.path(
  out_dir,
  paste0(
    "mono_celltype_full_model_coefficients_",
    safe_gene,
    "_",
    safe_snp,
    ".tsv"
  )
)

fwrite(
  donor_cell_dat,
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
  snp = snp_chrpos,
  
  reference_cell_type = "Classical",
  
  interaction_contrast = paste0(
    "Dosage effect in Non-classical minus ",
    "dosage effect in Classical"
  ),
  
  interaction_term = interaction_term,
  interaction_beta = interaction_beta,
  interaction_se = interaction_se,
  interaction_p = interaction_p,
  
  min_cells_per_donor_celltype = min_cells_per_donor_celltype,
  
  n_unique_donors = n_distinct(
    donor_cell_dat$individual
  ),
  
  n_donor_celltype_rows = nrow(
    donor_cell_dat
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
  out_full_coefficient_table,
  sep = "\t"
)


# =============================================================================
# Display combined plot
# =============================================================================

print(
  combined_plot
)


# =============================================================================
# Completion report
# =============================================================================

message("")
message("============================================================")
message("Monocyte genotype-by-cell-type plots complete")
message("============================================================")

message("Gene: ", gene)
message("Context: cell_type")
message("SNP: ", snp_chrpos)

message("")
message("Cell-type coding:")
message("  0 = Classical")
message("  1 = Non-classical")

message("")
message("Frame widths:")
message("  Left (expression) panel: ", left_panel_border_width)
message("  Right (beta) panel: ", panel_border_width)

message("")
message("Interaction model:")
message("  mean expression ~ dosage * cell type")
message("  Reference cell type: Classical")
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
message("Minimum cells per donor and cell type: ",
        min_cells_per_donor_celltype)

message("")
message("Unique donors: ",
        n_distinct(donor_cell_dat$individual))

message("Donor-cell-type rows: ",
        nrow(donor_cell_dat))

message("")
message("Saved plots:")
message("  ", out_expression_pdf)
message("  ", out_expression_png)
message("  ", out_beta_pdf)
message("  ", out_beta_png)
message("  ", out_combined_pdf)
message("  ", out_combined_png)

message("")
message("Saved tables:")
message("  ", out_donor_table)
message("  ", out_beta_table)
message("  ", out_model_table)
message("  ", out_full_coefficient_table)

message("")
message("PNG resolution: ", png_dpi, " dpi")
message("============================================================")
