#!/usr/bin/env Rscript

# =============================================================================
# fig_4f_v2.R
#
# Figure 4f
#
# Left:
#   Donor-level gene expression across seven major immune cell types,
#   separated by 0, 1 and 2 copies of the static-eQTL effect allele.
#
#   Visual structure matches the quintile plot:
#     - discrete x-axis categories
#     - three dodged violins per category
#     - boxplot inside each violin
#     - donor-level jittered points
#
# Right:
#   Static SAIGE-QTL BETA ± 95% CI across the same seven cell types.
#
# Usage:
#   Rscript fig_4f_v2.R GENE CHR POS CONTEXT
#
# Example:
#   Rscript fig_4f_v2.R GCHFR 15 41057507 CD4.CM
#
# CHR and POS must be hg19 coordinates.
# =============================================================================


# =============================================================================
# Personal libraries and temporary directories
# =============================================================================

.libPaths(c(
  "/humgen/atgu1/fin/cliu/Rlibs",
  .libPaths()
))

Sys.setenv(
  TMPDIR = "/humgen/atgu1/fin/cliu/tmp",
  XDG_CACHE_HOME = "/humgen/atgu1/fin/cliu/tmp"
)

dir.create(
  Sys.getenv("TMPDIR"),
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Packages
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})


# =============================================================================
# Arguments
# =============================================================================

args <- commandArgs(
  trailingOnly = TRUE
)

if (length(args) < 4) {
  stop(
    "Usage:\n",
    "  Rscript fig_4f_v2.R GENE CHR POS CONTEXT\n\n",
    "Example:\n",
    "  Rscript fig_4f_v2.R GCHFR 15 41057507 CD4.CM\n"
  )
}

gene <- args[1]

target_chr <- gsub(
  "^chr",
  "",
  args[2],
  ignore.case = TRUE
)

target_pos <- suppressWarnings(
  as.integer(args[3])
)

context <- args[4]

if (!is.finite(target_pos)) {
  stop("POS must be numeric.")
}

target_snp <- paste0(
  target_chr,
  ":",
  target_pos
)


# =============================================================================
# Project paths
# =============================================================================

project_root <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic"
)

results_root <- file.path(
  project_root,
  "0.2.5.7_results"
)

pheno_dir <- file.path(
  project_root,
  "phenofile/0430"
)

plot_root <- file.path(
  results_root,
  "manuscript/plots"
)

dosage_file <- file.path(
  plot_root,
  context,
  "markers",
  paste0(
    "dosage_",
    gene,
    ".raw"
  )
)

out_dir <- file.path(
  plot_root,
  context,
  "fig4f_cross_celltype"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Cell-type order, labels and colors
# =============================================================================

cell_type_order <- c(
  "b_all",
  "plasma",
  "mono",
  "dc",
  "t_all",
  "nk",
  "nk_r"
)

cell_type_labels <- c(
  "b_all"  = "B cells",
  "plasma" = "Plasma cells",
  "mono"   = "Monocytes",
  "dc"     = "Dendritic cells",
  "t_all"  = "T cells",
  "nk"     = "NK cells",
  "nk_r"   = "Resting NK"
)

cell_type_colors <- c(
  "b_all"  = "#7b8cc9",
  "t_all"  = "#9ab7d3",
  "plasma" = "#c7bfd9",
  "mono"   = "#d9a6c4",
  "dc"     = "#d8b2a6",
  "nk"     = "#b7dce8",
  "nk_r"   = "#b76aa5"
)


# =============================================================================
# Preferred phenotype files
# =============================================================================

preferred_pheno_files <- list(
  
  b_all = c(
    file.path(pheno_dir, "b_all.tsv"),
    file.path(pheno_dir, "b_all.cleaned.tsv")
  ),
  
  plasma = c(
    file.path(pheno_dir, "plasma.tsv"),
    file.path(pheno_dir, "plasma.cleaned.tsv")
  ),
  
  mono = c(
    file.path(pheno_dir, "mono.tsv"),
    file.path(pheno_dir, "mono.cleaned.tsv")
  ),
  
  dc = c(
    file.path(pheno_dir, "dc.tsv"),
    file.path(pheno_dir, "dc.cleaned.tsv")
  ),
  
  t_all = c(
    file.path(
      pheno_dir,
      "t_all_celltype_annotation_mofa_readcounts_0513.cleaned.tsv"
    ),
    file.path(pheno_dir, "t_all.tsv"),
    file.path(pheno_dir, "t_all.cleaned.tsv")
  ),
  
  nk = c(
    file.path(pheno_dir, "nk_0521.tsv"),
    file.path(pheno_dir, "nk.tsv"),
    file.path(pheno_dir, "nk.cleaned.tsv")
  ),
  
  nk_r = c(
    file.path(pheno_dir, "nk_r.tsv"),
    file.path(pheno_dir, "nk_r.cleaned.tsv")
  )
)

pheno_patterns <- c(
  "b_all"  = "^b_all.*\\.tsv$",
  "plasma" = "^plasma.*\\.tsv$",
  "mono"   = "^mono.*\\.tsv$",
  "dc"     = "^dc.*\\.tsv$",
  "t_all"  = "^t_all.*\\.tsv$",
  "nk"     = "^nk([^_r]|$).*\\.tsv$",
  "nk_r"   = "^nk_r.*\\.tsv$"
)


# =============================================================================
# Analysis settings
# =============================================================================

min_cells_per_donor <- 10

reference_cell_type <- "t_all"

ci_multiplier <- 1.96

show_p_values <- TRUE

# FALSE preserves the original normalized-expression scale.
global_zscore_expression <- FALSE


# =============================================================================
# Left-panel settings
#
# These match the visual grammar of the quintile violin plot.
# =============================================================================

group_dodge_width <- 0.82

violin_width     <- 0.92
violin_alpha     <- 0.52
violin_linewidth <- 0.34

box_width     <- 0.19
box_alpha     <- 0.76
box_linewidth <- 0.34

jitter_width <- 0.050
jitter_size  <- 0.38
jitter_alpha <- 0.20

dosage_alpha_values <- c(
  "0" = 0.34,
  "1" = 0.66,
  "2" = 0.98
)


# =============================================================================
# Figure dimensions
# =============================================================================

expression_width <- 5.70
forest_width     <- 3.85
panel_height     <- 4.15

combined_width <- expression_width +
  forest_width

combined_height <- panel_height

png_dpi <- 600


# =============================================================================
# Shared Figure 4 theme
# =============================================================================

fig4_theme <- theme_classic(
  base_size = 9,
  base_family = "sans"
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
      color = "black",
      margin = margin(t = 4)
    ),
    
    axis.title.y = element_text(
      size = 9.5,
      color = "black",
      margin = margin(r = 4)
    ),
    
    axis.text.x = element_text(
      size = 8.5,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 8.5,
      color = "black"
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.45
    ),
    
    axis.line = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.55
    ),
    
    panel.grid = element_blank(),
    
    legend.title = element_text(
      size = 8.5,
      face = "bold",
      color = "black"
    ),
    
    legend.text = element_text(
      size = 8.2,
      color = "black"
    ),
    
    plot.margin = margin(
      t = 3,
      r = 5,
      b = 3,
      l = 3
    )
  )


# =============================================================================
# Helper functions
# =============================================================================

safe_name <- function(x) {
  
  gsub(
    "[^A-Za-z0-9_.-]",
    "_",
    x
  )
}


format_p <- function(p) {
  
  if (!is.finite(p)) {
    return("P = NA")
  }
  
  if (p < 1e-3) {
    return(
      paste0(
        "P = ",
        format(
          p,
          scientific = TRUE,
          digits = 2
        )
      )
    )
  }
  
  paste0(
    "P = ",
    formatC(
      p,
      format = "f",
      digits = 3
    )
  )
}


normalize_chr <- function(x) {
  
  gsub(
    "^chr",
    "",
    as.character(x),
    ignore.case = TRUE
  )
}


complement_allele <- function(x) {
  
  x <- toupper(
    as.character(x)
  )
  
  complement_map <- c(
    "A" = "T",
    "T" = "A",
    "C" = "G",
    "G" = "C"
  )
  
  unname(
    complement_map[x]
  )
}


find_first_existing <- function(paths) {
  
  paths <- paths[
    file.exists(paths)
  ]
  
  if (length(paths) == 0) {
    return(NA_character_)
  }
  
  paths[1]
}


find_pheno_file <- function(cell_type) {
  
  preferred <- find_first_existing(
    preferred_pheno_files[[cell_type]]
  )
  
  if (!is.na(preferred)) {
    return(preferred)
  }
  
  matches <- list.files(
    path = pheno_dir,
    pattern = pheno_patterns[[cell_type]],
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (length(matches) == 0) {
    return(NA_character_)
  }
  
  cleaned_matches <- matches[
    grepl(
      "cleaned",
      basename(matches),
      ignore.case = TRUE
    )
  ]
  
  if (length(cleaned_matches) > 0) {
    return(cleaned_matches[1])
  }
  
  matches[1]
}


# =============================================================================
# Read donor-level expression
# =============================================================================

read_celltype_expression <- function(
    cell_type,
    pheno_file
) {
  
  if (
    is.na(pheno_file) ||
    !file.exists(pheno_file)
  ) {
    
    warning(
      "Phenotype file unavailable for ",
      cell_type
    )
    
    return(NULL)
  }
  
  header <- names(
    fread(
      pheno_file,
      nrows = 0
    )
  )
  
  required_columns <- c(
    "individual",
    gene
  )
  
  missing_columns <- setdiff(
    required_columns,
    header
  )
  
  if (length(missing_columns) > 0) {
    
    warning(
      "Skipping ",
      cell_type,
      "; missing columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
    
    return(NULL)
  }
  
  d <- fread(
    pheno_file,
    select = required_columns,
    showProgress = FALSE
  )
  
  d[
    ,
    individual := as.character(individual)
  ]
  
  d[
    ,
    expression_value := suppressWarnings(
      as.numeric(
        get(gene)
      )
    )
  ]
  
  d <- d[
    !is.na(individual) &
      individual != "" &
      is.finite(expression_value)
  ]
  
  if (nrow(d) == 0) {
    return(NULL)
  }
  
  donor_d <- d[
    ,
    .(
      mean_expr = mean(
        expression_value,
        na.rm = TRUE
      ),
      
      n_cells = .N
    ),
    by = individual
  ]
  
  donor_d <- donor_d[
    n_cells >= min_cells_per_donor &
      is.finite(mean_expr)
  ]
  
  if (nrow(donor_d) == 0) {
    return(NULL)
  }
  
  donor_d[
    ,
    cell_type := cell_type
  ]
  
  donor_d[
    ,
    phenotype_file := pheno_file
  ]
  
  donor_d
}


# =============================================================================
# Find static SAIGE-QTL Step 2 files
# =============================================================================

find_static_files <- function(cell_type) {
  
  sort(
    Sys.glob(
      file.path(
        results_root,
        cell_type,
        "step2",
        paste0(
          gene,
          "_*.txt"
        )
      )
    )
  )
}


# =============================================================================
# Read static SAIGE-QTL result for one cell type
#
# Uses:
#   BETA
#   SE
#   p.value
#
# Allele2 is treated as the effect allele.
# =============================================================================

read_static_result <- function(cell_type) {
  
  files <- find_static_files(
    cell_type
  )
  
  if (length(files) == 0) {
    
    warning(
      "No static Step 2 file found for ",
      cell_type
    )
    
    return(NULL)
  }
  
  required_columns <- c(
    "CHR",
    "POS",
    "MarkerID",
    "Allele1",
    "Allele2",
    "BETA",
    "SE",
    "p.value"
  )
  
  hits <- list()
  
  for (current_file in files) {
    
    header <- tryCatch(
      names(
        fread(
          current_file,
          nrows = 0
        )
      ),
      
      error = function(e) {
        character(0)
      }
    )
    
    if (!all(required_columns %in% header)) {
      
      warning(
        "Skipping file with missing static columns:\n",
        current_file
      )
      
      next
    }
    
    d <- fread(
      current_file,
      select = required_columns,
      showProgress = FALSE
    )
    
    d[
      ,
      CHR_norm := normalize_chr(CHR)
    ]
    
    d[
      ,
      POS_norm := suppressWarnings(
        as.integer(POS)
      )
    ]
    
    hit <- d[
      CHR_norm == target_chr &
        POS_norm == target_pos
    ]
    
    if (nrow(hit) > 0) {
      
      hit[
        ,
        source_file := current_file
      ]
      
      hits[[length(hits) + 1]] <- hit
    }
  }
  
  if (length(hits) == 0) {
    
    warning(
      target_snp,
      " was not found for ",
      cell_type
    )
    
    return(NULL)
  }
  
  hit <- rbindlist(
    hits,
    fill = TRUE
  )
  
  hit <- unique(
    hit,
    by = c(
      "CHR_norm",
      "POS_norm",
      "Allele1",
      "Allele2",
      "BETA",
      "SE",
      "p.value"
    )
  )
  
  if (nrow(hit) > 1) {
    
    warning(
      "Multiple distinct rows found for ",
      cell_type,
      ". Using the smallest static p.value."
    )
    
    setorder(
      hit,
      p.value
    )
  }
  
  hit <- hit[1]
  
  data.table(
    cell_type = cell_type,
    
    CHR = hit$CHR_norm,
    
    POS = hit$POS_norm,
    
    MarkerID = as.character(
      hit$MarkerID
    ),
    
    Allele1 = toupper(
      as.character(
        hit$Allele1
      )
    ),
    
    Allele2 = toupper(
      as.character(
        hit$Allele2
      )
    ),
    
    BETA = as.numeric(
      hit$BETA
    ),
    
    SE = as.numeric(
      hit$SE
    ),
    
    p.value = as.numeric(
      hit$p.value
    ),
    
    source_file = as.character(
      hit$source_file
    )
  )
}


# =============================================================================
# Load static SAIGE-QTL results
# =============================================================================

static_list <- lapply(
  cell_type_order,
  read_static_result
)

static_list <- static_list[
  !vapply(
    static_list,
    is.null,
    logical(1)
  )
]

if (length(static_list) == 0) {
  stop(
    "No static SAIGE-QTL results were found for ",
    target_snp
  )
}

static_dat <- rbindlist(
  static_list,
  fill = TRUE
)


# =============================================================================
# Define reference allele orientation
#
# Prefer the T-cell allele orientation.
# Static BETA is treated as the effect of Allele2.
# =============================================================================

if (
  reference_cell_type %in%
  static_dat$cell_type
) {
  
  reference_row <- static_dat[
    cell_type == reference_cell_type
  ][1]
  
} else {
  
  warning(
    reference_cell_type,
    " was unavailable; using ",
    static_dat$cell_type[1],
    " as the allele reference."
  )
  
  reference_row <- static_dat[1]
}

reference_allele1 <- reference_row$Allele1
reference_allele2 <- reference_row$Allele2


# =============================================================================
# Harmonize static effects
# =============================================================================

harmonize_static <- function(
    allele1,
    allele2,
    beta
) {
  
  allele1 <- toupper(
    as.character(allele1)
  )
  
  allele2 <- toupper(
    as.character(allele2)
  )
  
  comp1 <- complement_allele(
    allele1
  )
  
  comp2 <- complement_allele(
    allele2
  )
  
  if (
    allele1 == reference_allele1 &&
    allele2 == reference_allele2
  ) {
    
    return(
      list(
        beta = beta,
        status = "same"
      )
    )
  }
  
  if (
    allele1 == reference_allele2 &&
    allele2 == reference_allele1
  ) {
    
    return(
      list(
        beta = -beta,
        status = "swapped"
      )
    )
  }
  
  if (
    !is.na(comp1) &&
    !is.na(comp2) &&
    comp1 == reference_allele1 &&
    comp2 == reference_allele2
  ) {
    
    return(
      list(
        beta = beta,
        status = "strand_complement"
      )
    )
  }
  
  if (
    !is.na(comp1) &&
    !is.na(comp2) &&
    comp1 == reference_allele2 &&
    comp2 == reference_allele1
  ) {
    
    return(
      list(
        beta = -beta,
        status = "strand_complement_swapped"
      )
    )
  }
  
  list(
    beta = NA_real_,
    status = "incompatible"
  )
}


harmonized_static <- lapply(
  seq_len(nrow(static_dat)),
  function(i) {
    
    harmonize_static(
      allele1 = static_dat$Allele1[i],
      allele2 = static_dat$Allele2[i],
      beta = static_dat$BETA[i]
    )
  }
)

static_dat[
  ,
  beta_harmonized := vapply(
    harmonized_static,
    function(x) {
      x$beta
    },
    numeric(1)
  )
]

static_dat[
  ,
  harmonization := vapply(
    harmonized_static,
    function(x) {
      x$status
    },
    character(1)
  )
]

static_dat[
  ,
  ci_low := beta_harmonized -
    ci_multiplier * SE
]

static_dat[
  ,
  ci_high := beta_harmonized +
    ci_multiplier * SE
]

static_dat[
  ,
  p_label := vapply(
    p.value,
    format_p,
    character(1)
  )
]


# =============================================================================
# Read genotype dosage
# =============================================================================

if (!file.exists(dosage_file)) {
  stop(
    "Dosage file not found:\n",
    dosage_file
  )
}

geno_raw <- fread(
  dosage_file
)

if (!"IID" %in% names(geno_raw)) {
  stop(
    "Dosage file does not contain IID:\n",
    dosage_file
  )
}

meta_columns <- c(
  "FID",
  "IID",
  "PAT",
  "MAT",
  "SEX",
  "PHENOTYPE"
)

marker_columns <- setdiff(
  names(geno_raw),
  meta_columns
)

if (length(marker_columns) == 0) {
  stop(
    "No marker dosage column was detected."
  )
}

if (length(marker_columns) > 1) {
  
  warning(
    "Multiple dosage columns detected. Using final column: ",
    tail(marker_columns, 1)
  )
}

marker_column <- tail(
  marker_columns,
  1
)


# =============================================================================
# Identify allele counted by the PLINK .raw column
# =============================================================================

dosage_counted_allele <- toupper(
  sub(
    "^.*_([ACGT])$",
    "\\1",
    marker_column
  )
)

if (
  !dosage_counted_allele %in%
  c("A", "C", "G", "T")
) {
  
  stop(
    "Could not identify dosage-counted allele from column:\n",
    marker_column
  )
}


# =============================================================================
# Harmonize dosage to reference Allele2
# =============================================================================

geno <- geno_raw %>%
  transmute(
    individual = as.character(IID),
    
    dosage_raw = suppressWarnings(
      as.numeric(
        .data[[marker_column]]
      )
    )
  ) %>%
  filter(
    is.finite(dosage_raw)
  )


if (
  dosage_counted_allele ==
  reference_allele2
) {
  
  geno <- geno %>%
    mutate(
      dosage = dosage_raw,
      dosage_harmonization = "same"
    )
  
} else if (
  dosage_counted_allele ==
  reference_allele1
) {
  
  geno <- geno %>%
    mutate(
      dosage = 2 - dosage_raw,
      dosage_harmonization = "flipped"
    )
  
} else if (
  complement_allele(
    dosage_counted_allele
  ) == reference_allele2
) {
  
  geno <- geno %>%
    mutate(
      dosage = dosage_raw,
      dosage_harmonization = "strand_complement"
    )
  
} else if (
  complement_allele(
    dosage_counted_allele
  ) == reference_allele1
) {
  
  geno <- geno %>%
    mutate(
      dosage = 2 - dosage_raw,
      dosage_harmonization = "strand_complement_flipped"
    )
  
} else {
  
  stop(
    "Dosage-counted allele ",
    dosage_counted_allele,
    " is incompatible with static alleles ",
    reference_allele1,
    "/",
    reference_allele2
  )
}

geno <- geno %>%
  mutate(
    dosage = as.integer(
      round(dosage)
    )
  ) %>%
  filter(
    dosage %in% c(
      0,
      1,
      2
    )
  )


# =============================================================================
# Find phenotype files
# =============================================================================

pheno_files <- setNames(
  vapply(
    cell_type_order,
    find_pheno_file,
    character(1)
  ),
  cell_type_order
)

message("")
message("Phenotype files:")

for (ct in cell_type_order) {
  
  message(
    "  ",
    ct,
    ": ",
    ifelse(
      is.na(pheno_files[ct]),
      "NOT FOUND",
      pheno_files[ct]
    )
  )
}


# =============================================================================
# Load donor-level expression
# =============================================================================

expression_list <- lapply(
  cell_type_order,
  function(ct) {
    
    read_celltype_expression(
      cell_type = ct,
      pheno_file = pheno_files[ct]
    )
  }
)

names(
  expression_list
) <- cell_type_order

expression_list <- expression_list[
  !vapply(
    expression_list,
    is.null,
    logical(1)
  )
]

if (length(expression_list) == 0) {
  stop(
    "No phenotype expression data could be loaded."
  )
}

expression_dat <- rbindlist(
  expression_list,
  fill = TRUE
)


# =============================================================================
# Expression scale
# =============================================================================

if (global_zscore_expression) {
  
  expression_sd <- sd(
    expression_dat$mean_expr,
    na.rm = TRUE
  )
  
  if (
    !is.finite(expression_sd) ||
    expression_sd == 0
  ) {
    
    stop(
      "Expression has zero variance."
    )
  }
  
  expression_dat[
    ,
    expression_plot := as.numeric(
      scale(mean_expr)
    )
  ]
  
  expression_axis_label <- paste0(
    "Normalized ",
    gene,
    " expression (z)"
  )
  
} else {
  
  expression_dat[
    ,
    expression_plot := mean_expr
  ]
  
  expression_axis_label <- paste0(
    "Donor-level mean ",
    gene,
    " expression"
  )
}


# =============================================================================
# Merge expression and harmonized dosage
# =============================================================================

plot_expression_dat <- expression_dat %>%
  inner_join(
    geno,
    by = "individual"
  ) %>%
  mutate(
    cell_type = factor(
      cell_type,
      levels = cell_type_order
    ),
    
    dosage = factor(
      dosage,
      levels = c(
        0,
        1,
        2
      ),
      labels = c(
        "0",
        "1",
        "2"
      )
    )
  )

if (nrow(plot_expression_dat) == 0) {
  stop(
    "No expression/dosage observations remained after merging."
  )
}


# =============================================================================
# Counts
# =============================================================================

celltype_counts <- plot_expression_dat %>%
  group_by(
    cell_type
  ) %>%
  summarise(
    n_donors = n_distinct(individual),
    .groups = "drop"
  ) %>%
  mutate(
    count_label = paste0(
      "n=",
      comma(n_donors)
    )
  )


dosage_counts <- plot_expression_dat %>%
  group_by(
    cell_type,
    dosage
  ) %>%
  summarise(
    n_donors = n_distinct(individual),
    .groups = "drop"
  )


# =============================================================================
# Left-panel y-axis limits
# =============================================================================

expression_range <- range(
  plot_expression_dat$expression_plot,
  finite = TRUE,
  na.rm = TRUE
)

expression_span <- diff(
  expression_range
)

if (
  !is.finite(expression_span) ||
  expression_span == 0
) {
  
  expression_span <- 0.1
}

count_y <- expression_range[2] +
  expression_span * 0.045

expression_ylim <- c(
  expression_range[1] -
    expression_span * 0.025,
  
  expression_range[2] +
    expression_span * 0.095
)


# =============================================================================
# Left panel
#
# Exact visual structure of the quintile panel:
#   geom_violin
#   geom_point
#   geom_boxplot
#   position_dodge / position_jitterdodge
#
# Cell type supplies the color.
# Dosage supplies opacity:
#   0 copies = light
#   1 copy   = medium
#   2 copies = dark
# =============================================================================

p_expression <- ggplot(
  plot_expression_dat,
  aes(
    x = cell_type,
    y = expression_plot,
    group = interaction(
      cell_type,
      dosage
    ),
    fill = cell_type,
    color = cell_type,
    alpha = dosage
  )
) +
  
  geom_violin(
    position = position_dodge(
      width = group_dodge_width
    ),
    
    width = violin_width,
    trim = TRUE,
    scale = "width",
    linewidth = violin_linewidth
  ) +
  
  geom_point(
    position = position_jitterdodge(
      jitter.width = jitter_width,
      jitter.height = 0,
      dodge.width = group_dodge_width,
      seed = 1
    ),
    
    size = jitter_size,
    stroke = 0
  ) +
  
  geom_boxplot(
    position = position_dodge(
      width = group_dodge_width
    ),
    
    width = box_width,
    outlier.shape = NA,
    color = "grey25",
    linewidth = box_linewidth
  ) +
  
  geom_text(
    data = celltype_counts,
    
    aes(
      x = cell_type,
      y = count_y,
      label = count_label
    ),
    
    inherit.aes = FALSE,
    size = 2.65,
    color = "grey35"
  ) +
  
  scale_fill_manual(
    values = cell_type_colors,
    guide = "none"
  ) +
  
  scale_color_manual(
    values = cell_type_colors,
    guide = "none"
  ) +
  
  scale_alpha_manual(
    name = paste0(
      "Dosage of ",
      reference_allele2
    ),
    
    values = dosage_alpha_values,
    
    labels = c(
      "0 copies",
      "1 copy",
      "2 copies"
    )
  ) +
  
  scale_x_discrete(
    labels = unname(
      cell_type_labels[
        cell_type_order
      ]
    ),
    
    drop = FALSE,
    
    expand = expansion(
      add = c(
        0.18,
        0.18
      )
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  coord_cartesian(
    ylim = expression_ylim,
    clip = "on"
  ) +
  
  labs(
    title = paste0(
      gene,
      " expression by immune cell type and genotype"
    ),
    
    subtitle = paste0(
      target_snp,
      " (hg19); dosage of effect allele ",
      reference_allele2
    ),
    
    x = NULL,
    
    y = expression_axis_label
  ) +
  
  fig4_theme +
  
  theme(
    axis.text.x = element_text(
      size = 8.1,
      angle = 35,
      hjust = 1,
      vjust = 1,
      color = "black"
    ),
    
    legend.position = "bottom",
    
    legend.direction = "horizontal",
    
    legend.justification = "center",
    
    legend.title = element_text(
      size = 8.5,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 8.2
    ),
    
    legend.key.width = unit(
      0.72,
      "cm"
    ),
    
    legend.key.height = unit(
      0.42,
      "cm"
    ),
    
    legend.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0
    ),
    
    plot.margin = margin(
      t = 3,
      r = 5,
      b = 2,
      l = 3
    )
  ) +
  
  guides(
    alpha = guide_legend(
      title.position = "left",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE,
      
      override.aes = list(
        shape = 22,
        fill = "grey55",
        color = "grey25",
        size = 4,
        linewidth = 0.35
      )
    )
  )


# =============================================================================
# Right panel: static SAIGE-QTL forest plot
# =============================================================================

forest_dat <- static_dat[
  is.finite(beta_harmonized) &
    is.finite(SE) &
    is.finite(ci_low) &
    is.finite(ci_high)
]

if (nrow(forest_dat) == 0) {
  stop(
    "No harmonized static effects remain."
  )
}

available_order <- cell_type_order[
  cell_type_order %in%
    forest_dat$cell_type
]

forest_dat[
  ,
  cell_type := factor(
    cell_type,
    levels = rev(
      available_order
    )
  )
]

effect_range <- range(
  c(
    forest_dat$ci_low,
    forest_dat$ci_high,
    0
  ),
  finite = TRUE
)

effect_span <- diff(
  effect_range
)

if (
  !is.finite(effect_span) ||
  effect_span == 0
) {
  
  effect_span <- 0.1
}

forest_dat[
  ,
  p_label_x := max(
    ci_high,
    na.rm = TRUE
  ) + effect_span * 0.10
]

forest_x_lower <- min(
  forest_dat$ci_low,
  0,
  na.rm = TRUE
) - effect_span * 0.08

forest_x_upper <- if (show_p_values) {
  
  max(
    forest_dat$p_label_x,
    na.rm = TRUE
  ) + effect_span * 0.30
  
} else {
  
  max(
    forest_dat$ci_high,
    0,
    na.rm = TRUE
  ) + effect_span * 0.08
}


p_forest <- ggplot(
  forest_dat,
  aes(
    x = beta_harmonized,
    y = cell_type
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.48
  ) +
  
  geom_segment(
    aes(
      x = ci_low,
      xend = ci_high,
      yend = cell_type
    ),
    color = "grey30",
    linewidth = 0.78,
    lineend = "round"
  ) +
  
  geom_point(
    aes(
      fill = cell_type
    ),
    shape = 21,
    size = 3.15,
    color = "black",
    stroke = 0.42
  ) +
  
  scale_fill_manual(
    values = cell_type_colors,
    guide = "none"
  ) +
  
  scale_y_discrete(
    labels = function(x) {
      
      unname(
        cell_type_labels[x]
      )
    },
    
    drop = FALSE
  ) +
  
  scale_x_continuous(
    limits = c(
      forest_x_lower,
      forest_x_upper
    ),
    
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  labs(
    title = paste0(
      gene,
      " static eQTL effects"
    ),
    
    subtitle = paste0(
      target_snp,
      " (hg19); effect allele ",
      reference_allele2,
      "; 95% CI"
    ),
    
    x = paste0(
      "Static eQTL effect on ",
      gene,
      " expression"
    ),
    
    y = NULL
  ) +
  
  fig4_theme +
  
  theme(
    legend.position = "none",
    
    axis.text.y = element_text(
      size = 8.5,
      color = "black"
    ),
    
    plot.margin = margin(
      t = 3,
      r = 5,
      b = 3,
      l = 3
    )
  )


if (show_p_values) {
  
  p_forest <- p_forest +
    
    geom_text(
      aes(
        x = p_label_x,
        label = p_label
      ),
      hjust = 0,
      size = 2.55,
      color = "grey20"
    )
}


# =============================================================================
# Combined figure
# =============================================================================

combined_plot <- p_expression +
  p_forest +
  plot_layout(
    widths = c(
      expression_width,
      forest_width
    )
  )


# =============================================================================
# Output filenames
# =============================================================================

safe_gene <- safe_name(
  gene
)

safe_snp <- safe_name(
  target_snp
)

expression_pdf <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_expression_by_celltype_and_dosage.pdf"
  )
)

expression_png <- sub(
  "\\.pdf$",
  ".png",
  expression_pdf
)

forest_pdf <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_static_eqtl_forest.pdf"
  )
)

forest_png <- sub(
  "\\.pdf$",
  ".png",
  forest_pdf
)

combined_pdf <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_combined.pdf"
  )
)

combined_png <- sub(
  "\\.pdf$",
  ".png",
  combined_pdf
)

expression_table <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_expression_dosage_data.tsv"
  )
)

counts_table <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_dosage_counts.tsv"
  )
)

static_table <- file.path(
  out_dir,
  paste0(
    "fig4f_",
    safe_gene,
    "_",
    safe_snp,
    "_static_eqtl_harmonized.tsv"
  )
)


# =============================================================================
# Save left panel
# =============================================================================

ggsave(
  filename = expression_pdf,
  plot = p_expression,
  width = expression_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = expression_png,
  plot = p_expression,
  width = expression_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save forest panel
# =============================================================================

ggsave(
  filename = forest_pdf,
  plot = p_forest,
  width = forest_width,
  height = panel_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = forest_png,
  plot = p_forest,
  width = forest_width,
  height = panel_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save combined figure
# =============================================================================

ggsave(
  filename = combined_pdf,
  plot = combined_plot,
  width = combined_width,
  height = combined_height,
  units = "in",
  bg = "white"
)

ggsave(
  filename = combined_png,
  plot = combined_plot,
  width = combined_width,
  height = combined_height,
  units = "in",
  dpi = png_dpi,
  bg = "white"
)


# =============================================================================
# Save tables
# =============================================================================

fwrite(
  as.data.table(
    plot_expression_dat
  ),
  expression_table,
  sep = "\t"
)

fwrite(
  as.data.table(
    dosage_counts
  ),
  counts_table,
  sep = "\t"
)

static_output <- static_dat[
  ,
  .(
    gene = gene,
    
    target_snp_hg19 = target_snp,
    
    cell_type,
    
    MarkerID,
    
    Allele1_original = Allele1,
    
    Allele2_original = Allele2,
    
    original_beta = BETA,
    
    SE,
    
    p_value = p.value,
    
    reference_allele1,
    
    reference_effect_allele =
      reference_allele2,
    
    harmonization,
    
    beta_harmonized,
    
    ci_low,
    
    ci_high,
    
    source_file
  )
]

fwrite(
  static_output,
  static_table,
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
message("Figure 4f complete")
message("============================================================")

message("Gene: ", gene)
message("SNP: ", target_snp, " (hg19)")
message("Context folder: ", context)

message("")
message("Reference Allele1: ", reference_allele1)
message("Reference effect allele: ", reference_allele2)
message("Dosage-counted allele: ", dosage_counted_allele)

message("")
message("Left-panel settings:")
message("  Dodge width: ", group_dodge_width)
message("  Violin width: ", violin_width)
message("  Box width: ", box_width)
message("  Jitter width: ", jitter_width)

message("")
message("Static effects:")

print(
  static_output[
    ,
    .(
      cell_type,
      Allele1_original,
      Allele2_original,
      beta_harmonized,
      SE,
      ci_low,
      ci_high,
      p_value,
      harmonization
    )
  ]
)

message("")
message("Saved plots:")
message("  Expression PDF: ", expression_pdf)
message("  Expression PNG: ", expression_png)
message("  Forest PDF: ", forest_pdf)
message("  Forest PNG: ", forest_png)
message("  Combined PDF: ", combined_pdf)
message("  Combined PNG: ", combined_png)

message("")
message("Saved tables:")
message("  Expression data: ", expression_table)
message("  Dosage counts: ", counts_table)
message("  Static results: ", static_table)