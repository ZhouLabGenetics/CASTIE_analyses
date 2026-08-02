#!/usr/bin/env Rscript

# =============================================================================
# Figure 3a
# Context-specific S-LDSC heritability enrichment across selected traits
#
# Main-figure trait-selection rule:
#   1. Total observed-scale h2 z-score > 4
#   2. Trait belongs to a prespecified allergic/asthma, autoimmune,
#      inflammatory, hematological or lipid category
#   3. Closely related duplicate phenotype definitions are represented once
#
# Notes:
#   - BMI is excluded.
#   - Five lipid traits are included.
#   - Age and sex are donor-level contexts, not control traits.
#   - D3_ANAEMIA_IRONDEF_NAS is omitted because it overlaps with
#     D3_ANAEMIA_IRONDEF.
#
# Inputs:
#   /humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/results_pc/*.results
#   /humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc/results_pc/*.log
#
# Outputs:
#   fig3a_context_trait_heatmap.pdf
#   fig3a_context_trait_heatmap.png
#   fig3a_context_trait_heatmap_data.tsv
#   fig3a_selected_trait_table.tsv
#   summary_sldsc_percontext_all.tsv
#   available_reliable_trait_ids.txt
# =============================================================================


# =============================================================================
# R library
# =============================================================================

.libPaths(c(
  "/humgen/atgu1/fin/cliu/Rlibs",
  .libPaths()
))


# =============================================================================
# Packages
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
  library(ggnewscale)
})


# =============================================================================
# Paths
# =============================================================================

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc"

RES_DIR <- file.path(
  BASE_DIR,
  "results_pc"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "manuscript_figures"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Analysis settings
# =============================================================================

# Retain traits with reliable total heritability estimates
H2_THRESHOLD <- 4

# FALSE:
#   significance stars use raw S-LDSC enrichment P values
#
# TRUE:
#   significance stars use global BH-adjusted enrichment P values
USE_FDR_FOR_STARS <- FALSE

# Symmetric coefficient z-score limit used only for plotting
Z_LIMIT <- 2.5


# =============================================================================
# Prespecified main-figure traits
#
# GWAS identifiers must match the portion after "__" in:
#
#   <context>__<gwas>.results
# =============================================================================

trait_key <- data.table(
  
  gwas = c(
    
    # -------------------------------------------------------------------------
    # Allergy / asthma
    # -------------------------------------------------------------------------
    
    "ALLERG_RHINITIS",
    "ASTHMA_ALLERG",
    "ASTHMA_CHILD_EXMORE",
    
    # -------------------------------------------------------------------------
    # Autoimmune
    # -------------------------------------------------------------------------
    
    "K11_COELIAC",
    "L12_PSORIASIS",
    "M13_PSORIARTH",
    "RHEU_ARTHRITIS_OTH",
    "G6_MS",
    "E4_GRAVES_STRICT",
    
    # -------------------------------------------------------------------------
    # Inflammatory bowel disease
    # -------------------------------------------------------------------------
    
    "K11_UC_STRICT2",
    "K11_CD_STRICT2",
    
    # -------------------------------------------------------------------------
    # Hematological
    # -------------------------------------------------------------------------
    
    "D3_ANAEMIA_B12_DEF",
    "D3_ANAEMIA_IRONDEF",
    
    # -------------------------------------------------------------------------
    # Lipid traits
    # -------------------------------------------------------------------------
    
    "HDL_INV_EUR_HRC_1KGP3_others_ALL",
    "LDL_INV_EUR_HRC_1KGP3_others_ALL",
    "TC_INV_EUR_HRC_1KGP3_others_ALL",
    "logTG_INV_EUR_HRC_1KGP3_others_ALL",
    "nonHDL_INV_EUR_HRC_1KGP3_others_ALL"
  ),
  
  trait_label = c(
    
    # Allergy / asthma
    "Allergic\nrhinitis",
    "Allergic\nasthma",
    "Childhood\nasthma",
    
    # Autoimmune
    "Coeliac\ndisease",
    "Psoriasis",
    "Psoriatic\narthritis",
    "Rheumatoid\narthritis",
    "Multiple\nsclerosis",
    "Graves'\ndisease",
    
    # Inflammatory bowel disease
    "Ulcerative\ncolitis",
    "Crohn's\ndisease",
    
    # Hematological
    "B12-def.\nanaemia",
    "Iron-def.\nanaemia",
    
    # Lipid traits
    "HDL\ncholesterol",
    "LDL\ncholesterol",
    "Total\ncholesterol",
    "Triglycerides",
    "Non-HDL\ncholesterol"
  ),
  
  trait_group = c(
    rep("Allergy/asthma", 3),
    rep("Autoimmune", 6),
    rep("Inflammatory", 2),
    rep("Hematological", 2),
    rep("Lipid traits", 5)
  ),
  
  trait_order = seq_len(18)
)


# =============================================================================
# T-cell contexts
# =============================================================================

context_key <- data.table(
  
  context = c(
    
    # CD4 state
    "CD4.Naive",
    "CD4.CM",
    
    # CD4 helper state
    "Th1.Like",
    "Th2.Resting",
    "Th2.Activated",
    "Th17.Activated",
    "Th22",
    "Tfh.1",
    "Tfh.2",
    "Tph",
    
    # CD8 state
    "CD8.EM",
    "CD8.Trm",
    "TEMRA",
    
    # Innate-like / cytotoxic T
    "MAIT",
    "Cytotoxic",
    "Exhaustion",
    
    # Cell cycle
    "CellCycle.S",
    "CellCycle.G2M",
    
    # Demographic
    "age",
    "sex"
  ),
  
  context_label = c(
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
    "CellCycle.G2M",
    
    "age",
    "sex"
  ),
  
  context_group = c(
    rep("CD4 state", 2),
    rep("CD4 helper state", 8),
    rep("CD8 state", 3),
    rep("Innate-like/cytotoxic T", 3),
    rep("Cell cycle", 2),
    rep("Demographic", 2)
  ),
  
  context_order = seq_len(20)
)


# =============================================================================
# Annotation-strip colors
#
# GWAS trait colors use the requested palette.
# Five colors are needed for the five displayed trait groups.
# =============================================================================

gwas_group_colors <- c(
  "Allergy/asthma" = "#FBE6C8",
  "Autoimmune"     = "#FDC978",
  "Inflammatory"   = "#BCBB43",
  "Hematological"  = "#E270AD",
  "Lipid traits"   = "#9F7ACC"
)

# Remaining requested GWAS palette colors, reserved for future groups:
#
# "#D7E8D0"
# "#A8D7E7"
# "#828282"


# =============================================================================
# T-cell context colors
# =============================================================================

t_group_colors <- c(
  "Demographic"             = "#B085B8",
  "Cell cycle"              = "#D8CDEA",
  "CD4 state"               = "#8FA4D8",
  "CD4 helper state"        = "#B3A6D8",
  "CD8 state"               = "#9CC3DE",
  "Innate-like/cytotoxic T" = "#C0D5E8"
)


# =============================================================================
# Heatmap colors
#
# Negative coefficient z-score = pink
# Zero                         = near-white
# Positive coefficient z-score = green
# =============================================================================

heatmap_low  <- "#D94A9A"
heatmap_mid  <- "#FAF8F9"
heatmap_high <- "#4D9221"


# =============================================================================
# Helper: safely convert to numeric
# =============================================================================

safe_numeric <- function(x) {
  
  suppressWarnings(
    as.numeric(x)
  )
}


# =============================================================================
# Helper: read one S-LDSC result file
# =============================================================================

read_sldsc_result <- function(file_path) {
  
  base_name <- sub(
    "\\.results$",
    "",
    basename(file_path)
  )
  
  context_name <- sub(
    "__.*$",
    "",
    base_name
  )
  
  trait_name <- sub(
    "^.*?__",
    "",
    base_name
  )
  
  result_table <- tryCatch(
    fread(
      file_path,
      fill = TRUE,
      showProgress = FALSE
    ),
    error = function(e) {
      
      warning(
        "Could not read result file: ",
        file_path
      )
      
      return(NULL)
    }
  )
  
  if (
    is.null(result_table) ||
    nrow(result_table) == 0
  ) {
    return(NULL)
  }
  
  if ("Category" %in% names(result_table)) {
    
    result_row <- result_table[
      Category == "L2_0"
    ]
    
  } else {
    
    result_row <- result_table[0]
  }
  
  if (nrow(result_row) == 0) {
    
    result_row <- result_table[1]
  }
  
  required_columns <- c(
    "Enrichment",
    "Enrichment_p",
    "Coefficient_z-score"
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(result_row)
  )
  
  if (length(missing_columns) > 0) {
    
    warning(
      "Missing required columns in ",
      file_path,
      ": ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
    
    return(NULL)
  }
  
  data.table(
    context = context_name,
    gwas = trait_name,
    
    Enrichment = safe_numeric(
      result_row$Enrichment[1]
    ),
    
    Enrichment_p = safe_numeric(
      result_row$Enrichment_p[1]
    ),
    
    Coefficient_z = safe_numeric(
      result_row[["Coefficient_z-score"]][1]
    )
  )
}


# =============================================================================
# Read all per-context S-LDSC result files
# =============================================================================

result_files <- list.files(
  RES_DIR,
  pattern = "\\.results$",
  full.names = TRUE
)

if (length(result_files) == 0) {
  
  stop(
    "No .results files found in:\n",
    RES_DIR
  )
}

message(
  "Reading ",
  length(result_files),
  " S-LDSC result files..."
)

result_list <- lapply(
  result_files,
  read_sldsc_result
)

result_list <- Filter(
  Negate(is.null),
  result_list
)

if (length(result_list) == 0) {
  
  stop(
    "No valid S-LDSC result rows were recovered."
  )
}

res <- rbindlist(
  result_list,
  fill = TRUE
)


# =============================================================================
# Calculate additional statistics
# =============================================================================

res[
  ,
  Coefficient_p := 2 * pnorm(
    -abs(Coefficient_z)
  )
]

# Global FDR across all context × trait enrichment tests
res[
  ,
  Enrichment_p_fdr := p.adjust(
    Enrichment_p,
    method = "BH"
  )
]

# FDR within each context
res[
  ,
  Enrichment_p_fdr_by_context := p.adjust(
    Enrichment_p,
    method = "BH"
  ),
  by = context
]

# FDR within each trait
res[
  ,
  Enrichment_p_fdr_by_trait := p.adjust(
    Enrichment_p,
    method = "BH"
  ),
  by = gwas
]

summary_result_file <- file.path(
  OUT_DIR,
  "summary_sldsc_percontext_all.tsv"
)

fwrite(
  res,
  summary_result_file,
  sep = "\t"
)


# =============================================================================
# Helper: extract total observed-scale h2 from one log file
# =============================================================================

read_h2_log <- function(file_path) {
  
  base_name <- sub(
    "\\.log$",
    "",
    basename(file_path)
  )
  
  trait_name <- sub(
    "^.*?__",
    "",
    base_name
  )
  
  log_lines <- tryCatch(
    readLines(
      file_path,
      warn = FALSE
    ),
    error = function(e) {
      
      warning(
        "Could not read log file: ",
        file_path
      )
      
      return(character(0))
    }
  )
  
  h2_lines <- grep(
    "Total Observed scale h2:",
    log_lines,
    value = TRUE
  )
  
  if (length(h2_lines) == 0) {
    
    return(NULL)
  }
  
  # Use the final occurrence if the log contains repeated output
  h2_line <- tail(
    h2_lines,
    1
  )
  
  parsed <- regmatches(
    h2_line,
    regexec(
      "h2: ([-+0-9.eE]+) \\(([-+0-9.eE]+)\\)",
      h2_line
    )
  )[[1]]
  
  if (length(parsed) < 3) {
    
    return(NULL)
  }
  
  h2_estimate <- safe_numeric(
    parsed[2]
  )
  
  h2_se <- safe_numeric(
    parsed[3]
  )
  
  if (
    !is.finite(h2_estimate) ||
    !is.finite(h2_se) ||
    h2_se == 0
  ) {
    
    return(NULL)
  }
  
  data.table(
    gwas = trait_name,
    h2 = h2_estimate,
    h2_se = h2_se,
    h2z = h2_estimate / h2_se
  )
}


# =============================================================================
# Read all S-LDSC log files
# =============================================================================

log_files <- list.files(
  RES_DIR,
  pattern = "\\.log$",
  full.names = TRUE
)

if (length(log_files) == 0) {
  
  stop(
    "No .log files found in:\n",
    RES_DIR
  )
}

message(
  "Reading ",
  length(log_files),
  " S-LDSC log files..."
)

h2_list <- lapply(
  log_files,
  read_h2_log
)

h2_list <- Filter(
  Negate(is.null),
  h2_list
)

if (length(h2_list) == 0) {
  
  stop(
    "No total observed-scale h2 estimates were recovered."
  )
}

h2 <- rbindlist(
  h2_list,
  fill = TRUE
)


# =============================================================================
# Summarize trait heritability
#
# Each trait appears across multiple context-specific runs.
# The median is used because total trait heritability should be essentially
# identical across those runs.
# =============================================================================

h2_summary <- h2[
  ,
  .(
    h2 = median(
      h2,
      na.rm = TRUE
    ),
    
    h2_se = median(
      h2_se,
      na.rm = TRUE
    ),
    
    h2z = median(
      h2z,
      na.rm = TRUE
    ),
    
    n_logs = .N
  ),
  by = gwas
]

reliable_traits <- h2_summary[
  is.finite(h2z) &
    h2z > H2_THRESHOLD,
  gwas
]

message(
  "Traits passing total h2 z > ",
  H2_THRESHOLD,
  ": ",
  length(reliable_traits)
)


# =============================================================================
# Save complete reliable-trait list
# =============================================================================

available_reliable_traits <- sort(
  unique(
    res[
      gwas %in% reliable_traits,
      gwas
    ]
  )
)

reliable_trait_file <- file.path(
  OUT_DIR,
  "available_reliable_trait_ids.txt"
)

writeLines(
  available_reliable_traits,
  reliable_trait_file
)


# =============================================================================
# Apply prespecified main-figure trait selection
# =============================================================================

selected_trait_key <- trait_key[
  gwas %in% reliable_traits
][
  order(trait_order)
]

missing_requested_traits <- setdiff(
  trait_key$gwas,
  selected_trait_key$gwas
)

message("")
message(
  "Prespecified traits passing h2 filter: ",
  nrow(selected_trait_key),
  " / ",
  nrow(trait_key)
)

if (length(missing_requested_traits) > 0) {
  
  message("")
  message(
    "Prespecified traits absent or failing h2 filter:"
  )
  
  for (trait_id in missing_requested_traits) {
    
    message(
      "  ",
      trait_id
    )
  }
}

if (nrow(selected_trait_key) == 0) {
  
  stop(
    "None of the prespecified traits passed the h2 filter."
  )
}

# Re-index after filtering so there are no empty columns
selected_trait_key[
  ,
  x_position := seq_len(.N)
]

selected_trait_file <- file.path(
  OUT_DIR,
  "fig3a_selected_trait_table.tsv"
)

fwrite(
  selected_trait_key,
  selected_trait_file,
  sep = "\t"
)


# =============================================================================
# Context plotting positions
#
# The first context listed in context_key appears at the top.
# =============================================================================

display_context_key <- copy(
  context_key
)

display_context_key[
  ,
  y_position := .N - context_order + 1
]


# =============================================================================
# Build complete context × trait grid
# =============================================================================

plot_grid <- CJ(
  context = display_context_key$context,
  gwas = selected_trait_key$gwas,
  unique = TRUE
)

plot_res <- merge(
  plot_grid,
  
  res[
    context %in% display_context_key$context &
      gwas %in% selected_trait_key$gwas
  ],
  
  by = c(
    "context",
    "gwas"
  ),
  
  all.x = TRUE
)

plot_res <- merge(
  plot_res,
  
  selected_trait_key[
    ,
    .(
      gwas,
      trait_label,
      trait_group,
      trait_order,
      x_position
    )
  ],
  
  by = "gwas",
  all.x = TRUE
)

plot_res <- merge(
  plot_res,
  
  display_context_key[
    ,
    .(
      context,
      context_label,
      context_group,
      context_order,
      y_position
    )
  ],
  
  by = "context",
  all.x = TRUE
)

plot_res <- merge(
  plot_res,
  
  h2_summary[
    ,
    .(
      gwas,
      total_h2 = h2,
      total_h2_se = h2_se,
      total_h2_z = h2z
    )
  ],
  
  by = "gwas",
  all.x = TRUE
)


# =============================================================================
# Significance labels
# =============================================================================

if (USE_FDR_FOR_STARS) {
  
  plot_res[
    ,
    significance_p := Enrichment_p_fdr
  ]
  
} else {
  
  plot_res[
    ,
    significance_p := Enrichment_p
  ]
}

plot_res[
  ,
  sig_label := fcase(
    significance_p < 0.001, "***",
    significance_p < 0.01,  "**",
    significance_p < 0.05,  "*",
    default = ""
  )
]


# =============================================================================
# Missing values and visual clipping
# =============================================================================

plot_res[
  ,
  is_missing := !is.finite(Coefficient_z)
]

plot_res[
  ,
  Coefficient_z_plot := fifelse(
    is.finite(Coefficient_z),
    
    pmax(
      pmin(
        Coefficient_z,
        Z_LIMIT
      ),
      -Z_LIMIT
    ),
    
    NA_real_
  )
]


# =============================================================================
# Save plotted data
# =============================================================================

setorder(
  plot_res,
  context_order,
  trait_order
)

heatmap_data_file <- file.path(
  OUT_DIR,
  "fig3a_context_trait_heatmap_data.tsv"
)

fwrite(
  plot_res,
  heatmap_data_file,
  sep = "\t"
)


# =============================================================================
# Trait-group annotation coordinates
# =============================================================================

trait_annotation <- selected_trait_key[
  ,
  .(
    xmin = min(x_position) - 0.48,
    xmax = max(x_position) + 0.48,
    xmid = mean(
      range(x_position)
    )
  ),
  by = trait_group
]


# =============================================================================
# Context-group annotation coordinates
# =============================================================================

context_annotation <- display_context_key[
  ,
  .(
    ymin = min(y_position) - 0.48,
    ymax = max(y_position) + 0.48,
    ymid = mean(
      range(y_position)
    )
  ),
  by = context_group
]


# =============================================================================
# Plot geometry
# =============================================================================

n_traits <- nrow(
  selected_trait_key
)

n_contexts <- nrow(
  display_context_key
)

top_strip_ymin <- n_contexts + 0.68
top_strip_ymax <- n_contexts + 1.18
top_label_y    <- n_contexts + 0.93

left_strip_xmin <- 0.05
left_strip_xmax <- 0.32

plot_xmin <- -0.02
plot_xmax <- n_traits + 0.55

plot_ymin <- 0.50
plot_ymax <- n_contexts + 1.32


# =============================================================================
# Figure 3a
# =============================================================================

p <- ggplot() +
  
  # ---------------------------------------------------------------------------
# Top GWAS trait-category annotation strip
# ---------------------------------------------------------------------------

geom_rect(
  data = trait_annotation,
  aes(
    xmin = xmin,
    xmax = xmax,
    ymin = top_strip_ymin,
    ymax = top_strip_ymax,
    fill = trait_group
  ),
  inherit.aes = FALSE,
  color = "white",
  linewidth = 0.8
) +
  
  geom_text(
    data = trait_annotation,
    aes(
      x = xmid,
      y = top_label_y,
      label = trait_group
    ),
    inherit.aes = FALSE,
    size = 3.05,
    fontface = "bold",
    color = "#222222"
  ) +
  
  # ---------------------------------------------------------------------------
# Left T-cell context-category annotation strip
# ---------------------------------------------------------------------------

geom_rect(
  data = context_annotation,
  aes(
    xmin = left_strip_xmin,
    xmax = left_strip_xmax,
    ymin = ymin,
    ymax = ymax,
    fill = context_group
  ),
  inherit.aes = FALSE,
  color = "white",
  linewidth = 0.7
) +
  
  scale_fill_manual(
    values = c(
      gwas_group_colors,
      t_group_colors
    ),
    guide = "none"
  ) +
  
  # Begin a separate fill scale for the heatmap values
  ggnewscale::new_scale_fill() +
  
  # ---------------------------------------------------------------------------
# Heatmap cells with valid coefficient z-scores
# ---------------------------------------------------------------------------

geom_tile(
  data = plot_res[
    is_missing == FALSE
  ],
  aes(
    x = x_position,
    y = y_position,
    fill = Coefficient_z_plot
  ),
  width = 0.96,
  height = 0.96,
  color = "#D4D4D4",
  linewidth = 0.30
) +
  
  # ---------------------------------------------------------------------------
# Missing cells
# ---------------------------------------------------------------------------

geom_tile(
  data = plot_res[
    is_missing == TRUE
  ],
  aes(
    x = x_position,
    y = y_position
  ),
  inherit.aes = FALSE,
  width = 0.96,
  height = 0.96,
  fill = "#EEEEEE",
  color = "#D4D4D4",
  linewidth = 0.30
) +
  
  # ---------------------------------------------------------------------------
# Enrichment significance stars
# ---------------------------------------------------------------------------

geom_text(
  data = plot_res[
    sig_label != "" &
      is_missing == FALSE
  ],
  aes(
    x = x_position,
    y = y_position,
    label = sig_label
  ),
  inherit.aes = FALSE,
  size = 2.8,
  color = "#1F1F1F",
  fontface = "bold",
  vjust = 0.60
) +
  
  # ---------------------------------------------------------------------------
# Heatmap color scale
# ---------------------------------------------------------------------------

scale_fill_gradient2(
  low = heatmap_low,
  mid = heatmap_mid,
  high = heatmap_high,
  midpoint = 0,
  limits = c(
    -Z_LIMIT,
    Z_LIMIT
  ),
  oob = scales::squish,
  na.value = "#EEEEEE",
  name = "Coefficient\nz-score"
) +
  
  # ---------------------------------------------------------------------------
# X axis
# ---------------------------------------------------------------------------

scale_x_continuous(
  breaks = selected_trait_key$x_position,
  labels = selected_trait_key$trait_label,
  limits = c(
    plot_xmin,
    plot_xmax
  ),
  expand = c(
    0,
    0
  ),
  position = "top"
) +
  
  # ---------------------------------------------------------------------------
# Y axis
# ---------------------------------------------------------------------------

scale_y_continuous(
  breaks = display_context_key$y_position,
  labels = display_context_key$context_label,
  limits = c(
    plot_ymin,
    plot_ymax
  ),
  expand = c(
    0,
    0
  )
) +
  
  coord_cartesian(
    clip = "off"
  ) +
  
  # ---------------------------------------------------------------------------
# Titles
# ---------------------------------------------------------------------------

labs(
  title = "Context-specific heritability enrichment across selected traits",
  
  subtitle = paste0(
    "All dynamic eGenes and cis-SNPs; traits with total h2 z-score > ",
    H2_THRESHOLD
  ),
  
  x = NULL,
  y = NULL
) +
  
  # ---------------------------------------------------------------------------
# Colorbar
# ---------------------------------------------------------------------------

guides(
  fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barheight = unit(
      3.2,
      "cm"
    ),
    barwidth = unit(
      0.42,
      "cm"
    ),
    ticks = TRUE,
    frame.colour = "#B5B5B5"
  )
) +
  
  # ---------------------------------------------------------------------------
# Theme
# ---------------------------------------------------------------------------

theme_minimal(
  base_size = 10
) +
  
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      color = "#222222",
      margin = margin(
        b = 3
      )
    ),
    
    plot.subtitle = element_text(
      size = 10.5,
      face = "italic",
      color = "#555555",
      margin = margin(
        b = 12
      )
    ),
    
    axis.text.x = element_text(
      size = 7.5,
      color = "#222222",
      lineheight = 0.88,
      angle = 0,
      hjust = 0.5,
      vjust = 0
    ),
    
    axis.text.y = element_text(
      size = 9.6,
      color = "#222222",
      hjust = 1,
      margin = margin(
        r = 7
      )
    ),
    
    axis.ticks = element_blank(),
    
    panel.grid = element_blank(),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 9.5,
      face = "bold",
      color = "#222222"
    ),
    
    legend.text = element_text(
      size = 8.7,
      color = "#222222"
    ),
    
    plot.margin = margin(
      t = 12,
      r = 18,
      b = 10,
      l = 20
    )
  )


# =============================================================================
# Save Figure 3a
# =============================================================================

pdf_file <- file.path(
  OUT_DIR,
  "fig3a_context_trait_heatmap.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "fig3a_context_trait_heatmap.png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 15.5,
  height = 7.5,
  units = "in",
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = p,
  width = 15.5,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)


# =============================================================================
# Display and report
# =============================================================================

print(p)

message("")
message("Saved Figure 3a:")
message("  PDF: ", pdf_file)
message("  PNG: ", png_file)
message("  Heatmap data: ", heatmap_data_file)
message("  Selected traits: ", selected_trait_file)
message("  Reliable traits: ", reliable_trait_file)
message("  All S-LDSC summary: ", summary_result_file)

message("")
message(
  "Displayed ",
  nrow(selected_trait_key),
  " prespecified reliable traits across ",
  nrow(display_context_key),
  " contexts."
)

message("")
message(
  "Significance labels use ",
  ifelse(
    USE_FDR_FOR_STARS,
    "global BH-adjusted enrichment P values.",
    "raw enrichment P values."
  )
)