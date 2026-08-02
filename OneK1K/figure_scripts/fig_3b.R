#!/usr/bin/env Rscript

# =============================================================================
# Figure 3b
# Selected traits with higher context-dependent S-LDSC enrichment estimates
#
# Plot design:
#   - Context-dependent estimate is shown on the LEFT
#   - Static-effect estimate is shown on the RIGHT
#   - Error bars show estimate ± 1 standard error
#   - Grey lines connect paired estimates
#   - Significance stars test each annotation against enrichment = 1
#   - Disease-category labels are shown in a colored strip
#   - Traits are ranked by:
#
#         Context-dependent enrichment - Static-effect enrichment
#
# Reliability filter:
#   Total observed-scale h2 z-score > 4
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

SUMMARY_FILE <- file.path(
  BASE_DIR,
  "summary_sldsc_dynamic_vs_main.tsv"
)

RESULT_DIR <- file.path(
  BASE_DIR,
  "results"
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
# Output files
# =============================================================================

out_pdf <- file.path(
  OUT_DIR,
  "fig3b_top_context_dependent_traits_compact.pdf"
)

out_png <- file.path(
  OUT_DIR,
  "fig3b_top_context_dependent_traits_compact.png"
)

out_selected_data <- file.path(
  OUT_DIR,
  "fig3b_top_context_dependent_traits_data.tsv"
)

out_all_paired_data <- file.path(
  OUT_DIR,
  "fig3b_all_reliable_paired_traits.tsv"
)

out_reliable_traits <- file.path(
  OUT_DIR,
  "fig3b_reliable_trait_ids.txt"
)


# =============================================================================
# Settings
# =============================================================================

H2_THRESHOLD <- 4

TOP_N_TRAITS <- 10

REQUIRE_CONTEXT_GREATER_THAN_STATIC <- TRUE

MIN_ENRICHMENT_DIFFERENCE <- 0

ERRORBAR_MULTIPLIER <- 1

SHOW_SIGNIFICANCE_STARS <- TRUE

# Context-dependent on left; static effect on right
context_offset <- -0.14
static_offset    <-  0.14

point_size <- 3.6
errorbar_linewidth <- 0.78
pair_linewidth <- 0.85
star_text_size <- 3.8


# =============================================================================
# Annotation colors
# =============================================================================

static_effect_fill <- "#D7E0EA"
context_dependent_fill <- "#C989AE"

static_effect_border <- "#788695"
context_dependent_border <- "#8D4F71"

pair_line_color <- "#A9A9A9"

annotation_fills <- c(
  "Context-dependent" = context_dependent_fill,
  "Static effect"       = static_effect_fill
)

annotation_colors <- c(
  "Context-dependent" = context_dependent_border,
  "Static effect"       = static_effect_border
)


# =============================================================================
# Disease-category colors
# =============================================================================

trait_group_colors <- c(
  "Allergy/asthma" = "#FBE6C8",
  "Autoimmune"     = "#FDC978",
  "Inflammatory"   = "#BCBB43",
  "Hematological"  = "#E270AD",
  "Lipid traits"   = "#9F7ACC"
)


# =============================================================================
# Trait definitions
# =============================================================================

trait_key <- data.table(
  
  gwas = c(
    "ALLERG_RHINITIS",
    "ASTHMA_ALLERG",
    "ASTHMA_CHILD_EXMORE",
    
    "K11_COELIAC",
    "L12_PSORIASIS",
    "M13_PSORIARTH",
    "RHEU_ARTHRITIS_OTH",
    "G6_MS",
    "E4_GRAVES_STRICT",
    
    "K11_UC_STRICT2",
    "K11_CD_STRICT2",
    
    "D3_ANAEMIA_B12_DEF",
    "D3_ANAEMIA_IRONDEF",
    
    "HDL_INV_EUR_HRC_1KGP3_others_ALL",
    "LDL_INV_EUR_HRC_1KGP3_others_ALL",
    "TC_INV_EUR_HRC_1KGP3_others_ALL",
    "logTG_INV_EUR_HRC_1KGP3_others_ALL",
    "nonHDL_INV_EUR_HRC_1KGP3_others_ALL"
  ),
  
  trait_label = c(
    "Allergic rhinitis",
    "Allergic asthma",
    "Childhood asthma",
    
    "Coeliac disease",
    "Psoriasis",
    "Psoriatic arthritis",
    "Rheumatoid arthritis",
    "Multiple sclerosis",
    "Graves' disease",
    
    "Ulcerative colitis",
    "Crohn's disease",
    
    "B12-deficiency anaemia",
    "Iron-deficiency anaemia",
    
    "HDL cholesterol",
    "LDL cholesterol",
    "Total cholesterol",
    "Triglycerides",
    "Non-HDL cholesterol"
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
# Helper: identify first matching column
# =============================================================================

find_first_column <- function(column_names, candidates) {
  
  exact_match <- candidates[
    candidates %in% column_names
  ]
  
  if (length(exact_match) > 0) {
    return(exact_match[1])
  }
  
  lower_names <- tolower(column_names)
  lower_candidates <- tolower(candidates)
  
  matched_index <- match(
    lower_candidates,
    lower_names
  )
  
  matched_index <- matched_index[
    !is.na(matched_index)
  ]
  
  if (length(matched_index) > 0) {
    return(column_names[matched_index[1]])
  }
  
  NULL
}


# =============================================================================
# Helper: significance stars
#
# These test each annotation against enrichment = 1.
# They do not test the difference between context-dependent and static effects.
# =============================================================================

make_significance_label <- function(p_value) {
  
  output <- rep(
    "",
    length(p_value)
  )
  
  output[
    is.finite(p_value) &
      p_value < 0.05
  ] <- "*"
  
  output[
    is.finite(p_value) &
      p_value < 0.01
  ] <- "**"
  
  output[
    is.finite(p_value) &
      p_value < 0.001
  ] <- "***"
  
  output
}


# =============================================================================
# Helper: read total observed-scale h2 from one log
# =============================================================================

read_h2_log <- function(file_path) {
  
  base_name <- sub(
    "\\.log$",
    "",
    basename(file_path)
  )
  
  trait_name <- sub(
    "^(all_dynamic|all_main|all_static)__",
    "",
    base_name
  )
  
  annotation_name <- sub(
    "__.*$",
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
      return(character())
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
  
  h2_estimate <- suppressWarnings(
    as.numeric(parsed[2])
  )
  
  h2_se <- suppressWarnings(
    as.numeric(parsed[3])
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
    annot = annotation_name,
    h2 = h2_estimate,
    h2_se = h2_se,
    h2z = h2_estimate / h2_se
  )
}


# =============================================================================
# Input checks
# =============================================================================

if (!file.exists(SUMMARY_FILE)) {
  stop(
    "Summary file does not exist:\n",
    SUMMARY_FILE
  )
}

if (!dir.exists(RESULT_DIR)) {
  stop(
    "Results directory does not exist:\n",
    RESULT_DIR
  )
}


# =============================================================================
# Read total-h2 logs
# =============================================================================

log_files <- list.files(
  RESULT_DIR,
  pattern = "^(all_dynamic|all_main|all_static)__.*\\.log$",
  full.names = TRUE
)

if (length(log_files) == 0) {
  stop(
    "No matching all_dynamic/all_main/all_static log files found in:\n",
    RESULT_DIR
  )
}

message(
  "Reading ",
  length(log_files),
  " total-h2 log files..."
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
    "No valid total-h2 estimates were recovered."
  )
}

h2 <- rbindlist(
  h2_list,
  fill = TRUE
)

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

writeLines(
  sort(reliable_traits),
  out_reliable_traits
)


# =============================================================================
# Read matched S-LDSC summary
# =============================================================================

d <- fread(
  SUMMARY_FILE
)

message(
  "Columns detected: ",
  paste(
    names(d),
    collapse = ", "
  )
)


# =============================================================================
# Detect input columns
# =============================================================================

gwas_col <- find_first_column(
  names(d),
  c(
    "gwas",
    "trait",
    "Trait"
  )
)

annot_col <- find_first_column(
  names(d),
  c(
    "annot",
    "annotation",
    "Annotation"
  )
)

enrichment_col <- find_first_column(
  names(d),
  c(
    "Enrichment",
    "enrichment"
  )
)

enrichment_se_col <- find_first_column(
  names(d),
  c(
    "Enrichment_se",
    "enrichment_se",
    "Enrichment_SE",
    "Enrichment_std_error"
  )
)

enrichment_p_col <- find_first_column(
  names(d),
  c(
    "Enrichment_p",
    "enrichment_p",
    "Enrichment_P"
  )
)

if (is.null(gwas_col)) {
  stop("Could not identify the GWAS/trait column.")
}

if (is.null(annot_col)) {
  stop("Could not identify the annotation column.")
}

if (is.null(enrichment_col)) {
  stop("Could not identify the enrichment column.")
}

if (is.null(enrichment_se_col)) {
  stop("Could not identify the enrichment standard-error column.")
}


# =============================================================================
# Standardize column names
# =============================================================================

setnames(
  d,
  gwas_col,
  "gwas"
)

setnames(
  d,
  annot_col,
  "annot"
)

setnames(
  d,
  enrichment_col,
  "Enrichment"
)

setnames(
  d,
  enrichment_se_col,
  "Enrichment_se"
)

if (!is.null(enrichment_p_col)) {
  
  setnames(
    d,
    enrichment_p_col,
    "Enrichment_p"
  )
  
} else {
  
  d[
    ,
    Enrichment_p := NA_real_
  ]
}


# =============================================================================
# Standardize data types
# =============================================================================

d[
  ,
  gwas := as.character(gwas)
]

d[
  ,
  annot := as.character(annot)
]

d[
  ,
  Enrichment := suppressWarnings(
    as.numeric(Enrichment)
  )
]

d[
  ,
  Enrichment_se := suppressWarnings(
    as.numeric(Enrichment_se)
  )
]

d[
  ,
  Enrichment_p := suppressWarnings(
    as.numeric(Enrichment_p)
  )
]


# =============================================================================
# Standardize annotation labels
# =============================================================================

d[
  ,
  Annotation := fcase(
    
    annot %in% c(
      "all_dynamic",
      "dynamic",
      "Dynamic",
      "context",
      "context_dependent",
      "context-dependent"
    ),
    "Context-dependent",
    
    annot %in% c(
      "all_main",
      "main",
      "Main",
      "main_effect",
      "Main effect",
      "main-effect",
      "all_static",
      "static",
      "Static",
      "static_effect",
      "Static effect",
      "static-effect"
    ),
    "Static effect",
    
    default = NA_character_
  )
]

d <- d[
  !is.na(Annotation)
]


# =============================================================================
# Restrict to prespecified reliable traits
# =============================================================================

d <- d[
  gwas %in% reliable_traits &
    gwas %in% trait_key$gwas
]

if (nrow(d) == 0) {
  stop(
    "No selected reliable traits were found in the summary file."
  )
}

d <- merge(
  d,
  trait_key,
  by = "gwas",
  all.x = TRUE
)

d <- merge(
  d,
  h2_summary[
    ,
    .(
      gwas,
      total_h2_z = h2z
    )
  ],
  by = "gwas",
  all.x = TRUE
)


# =============================================================================
# Remove invalid estimates
# =============================================================================

d <- d[
  is.finite(Enrichment) &
    is.finite(Enrichment_se) &
    Enrichment_se >= 0
]


# =============================================================================
# Resolve duplicate annotation rows
# =============================================================================

setorder(
  d,
  gwas,
  Annotation,
  Enrichment_p
)

d <- d[
  ,
  .SD[1],
  by = .(
    gwas,
    Annotation
  )
]


# =============================================================================
# Retain complete matched pairs
# =============================================================================

pair_check <- d[
  ,
  .(
    has_static = any(
      Annotation == "Static effect"
    ),
    
    has_context = any(
      Annotation == "Context-dependent"
    )
  ),
  by = gwas
]

complete_traits <- pair_check[
  has_static &
    has_context,
  gwas
]

d <- d[
  gwas %in% complete_traits
]

message(
  "Complete matched reliable traits: ",
  length(complete_traits)
)


# =============================================================================
# Convert enrichment estimates to wide format
# =============================================================================

paired_enrichment <- dcast(
  d,
  gwas +
    trait_label +
    trait_group +
    trait_order +
    total_h2_z ~ Annotation,
  value.var = "Enrichment"
)

paired_se <- dcast(
  d,
  gwas ~ Annotation,
  value.var = "Enrichment_se"
)

paired_p <- dcast(
  d,
  gwas ~ Annotation,
  value.var = "Enrichment_p"
)


# =============================================================================
# Rename wide columns
# =============================================================================

setnames(
  paired_enrichment,
  old = c(
    "Static effect",
    "Context-dependent"
  ),
  new = c(
    "Static_effect",
    "Context_dependent"
  )
)

setnames(
  paired_se,
  old = c(
    "Static effect",
    "Context-dependent"
  ),
  new = c(
    "Static_effect_se",
    "Context_dependent_se"
  )
)

setnames(
  paired_p,
  old = c(
    "Static effect",
    "Context-dependent"
  ),
  new = c(
    "Static_effect_p",
    "Context_dependent_p"
  )
)


# =============================================================================
# Merge paired tables
# =============================================================================

paired <- merge(
  paired_enrichment,
  paired_se,
  by = "gwas",
  all.x = TRUE
)

paired <- merge(
  paired,
  paired_p,
  by = "gwas",
  all.x = TRUE
)


# =============================================================================
# Calculate paired differences and error-bar limits
# =============================================================================

paired[
  ,
  enrichment_difference :=
    Context_dependent - Static_effect
]

paired[
  ,
  context_greater_than_static :=
    Context_dependent > Static_effect
]

paired[
  ,
  static_lower :=
    Static_effect -
    ERRORBAR_MULTIPLIER * Static_effect_se
]

paired[
  ,
  static_upper :=
    Static_effect +
    ERRORBAR_MULTIPLIER * Static_effect_se
]

paired[
  ,
  context_lower :=
    Context_dependent -
    ERRORBAR_MULTIPLIER * Context_dependent_se
]

paired[
  ,
  context_upper :=
    Context_dependent +
    ERRORBAR_MULTIPLIER * Context_dependent_se
]


# =============================================================================
# Significance stars
# =============================================================================

paired[
  ,
  static_sig := make_significance_label(
    Static_effect_p
  )
]

paired[
  ,
  context_sig := make_significance_label(
    Context_dependent_p
  )
]


# =============================================================================
# Save all paired reliable traits
# =============================================================================

setorder(
  paired,
  -enrichment_difference
)

fwrite(
  paired,
  out_all_paired_data,
  sep = "\t"
)


# =============================================================================
# Select traits for the main panel
# =============================================================================

selected <- copy(
  paired
)

if (REQUIRE_CONTEXT_GREATER_THAN_STATIC) {
  
  selected <- selected[
    context_greater_than_static == TRUE
  ]
}

selected <- selected[
  enrichment_difference >= MIN_ENRICHMENT_DIFFERENCE
]

selected <- selected[
  order(
    -enrichment_difference,
    -Context_dependent
  )
]

if (nrow(selected) > TOP_N_TRAITS) {
  
  selected <- selected[
    seq_len(TOP_N_TRAITS)
  ]
}

if (nrow(selected) == 0) {
  
  stop(
    paste0(
      "No traits passed the selection criteria. ",
      "Try setting REQUIRE_CONTEXT_GREATER_THAN_STATIC <- FALSE."
    )
  )
}

message(
  "Traits displayed: ",
  nrow(selected)
)


# =============================================================================
# Plot order
# =============================================================================

selected[
  ,
  plot_order := seq_len(.N)
]

selected[
  ,
  x_position := plot_order
]

setorder(
  selected,
  x_position
)


# =============================================================================
# Long-format plotting table
# =============================================================================

plot_context <- selected[
  ,
  .(
    gwas,
    trait_label,
    trait_group,
    plot_order,
    Annotation = "Context-dependent",
    Enrichment = Context_dependent,
    Enrichment_se = Context_dependent_se,
    lower = context_lower,
    upper = context_upper,
    sig = context_sig
  )
]

plot_static <- selected[
  ,
  .(
    gwas,
    trait_label,
    trait_group,
    plot_order,
    Annotation = "Static effect",
    Enrichment = Static_effect,
    Enrichment_se = Static_effect_se,
    lower = static_lower,
    upper = static_upper,
    sig = static_sig
  )
]

plot_long <- rbindlist(
  list(
    plot_context,
    plot_static
  )
)

plot_long[
  ,
  Annotation := factor(
    Annotation,
    levels = c(
      "Context-dependent",
      "Static effect"
    )
  )
]

plot_long <- merge(
  plot_long,
  selected[
    ,
    .(
      gwas,
      x_position
    )
  ],
  by = "gwas",
  all.x = TRUE
)

plot_long[
  ,
  x_plot := x_position + fifelse(
    Annotation == "Context-dependent",
    context_offset,
    static_offset
  )
]


# =============================================================================
# Significance-star positions
# =============================================================================

star_range <- range(
  c(
    plot_long$lower,
    plot_long$upper
  ),
  na.rm = TRUE
)

star_offset <- diff(star_range) * 0.025

if (
  !is.finite(star_offset) ||
  star_offset == 0
) {
  star_offset <- 0.15
}

plot_long[
  ,
  sig_y := upper + star_offset
]


# =============================================================================
# Build contiguous disease-category strip segments
# =============================================================================

selected[
  ,
  category_run := rleid(trait_group)
]

trait_group_strip <- selected[
  ,
  .(
    trait_group = first(trait_group),
    
    xmin = min(x_position) - 0.45,
    xmax = max(x_position) + 0.45,
    
    xmid = mean(
      range(x_position)
    ),
    
    n_traits_in_run = .N
  ),
  by = category_run
]

trait_group_strip[
  ,
  category_label := trait_group
]

trait_group_strip[
  trait_group == "Lipid traits",
  category_label := "Lipid"
]


# =============================================================================
# Plot range
# =============================================================================

all_y_values <- c(
  plot_long$lower,
  plot_long$upper,
  plot_long$sig_y,
  1
)

all_y_values <- all_y_values[
  is.finite(all_y_values)
]

y_range <- range(
  all_y_values,
  na.rm = TRUE
)

y_padding <- diff(y_range) * 0.08

if (
  !is.finite(y_padding) ||
  y_padding == 0
) {
  y_padding <- 0.4
}

y_min <- y_range[1] - y_padding
y_max <- y_range[2] + y_padding

plot_height <- y_max - y_min


# =============================================================================
# Disease-category strip position
# =============================================================================

group_strip_ymin <- y_min
group_strip_ymax <- y_min + plot_height * 0.055

group_strip_ymid <- mean(
  c(
    group_strip_ymin,
    group_strip_ymax
  )
)

plot_y_min <- y_min - plot_height * 0.01


# =============================================================================
# Figure
# =============================================================================

p <- ggplot() +
  
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "#7F7F7F",
    linewidth = 0.65
  ) +
  
  geom_rect(
    data = trait_group_strip,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = group_strip_ymin,
      ymax = group_strip_ymax,
      fill = trait_group
    ),
    inherit.aes = FALSE,
    color = "white",
    linewidth = 0.65
  ) +
  
  geom_text(
    data = trait_group_strip,
    aes(
      x = xmid,
      y = group_strip_ymid,
      label = category_label
    ),
    inherit.aes = FALSE,
    size = 2.6,
    fontface = "bold",
    color = "#222222",
    check_overlap = TRUE
  ) +
  
  scale_fill_manual(
    values = trait_group_colors,
    guide = "none"
  ) +
  
  ggnewscale::new_scale_fill() +
  
  geom_segment(
    data = selected,
    aes(
      x = x_position + context_offset,
      xend = x_position + static_offset,
      y = Context_dependent,
      yend = Static_effect
    ),
    inherit.aes = FALSE,
    linewidth = pair_linewidth,
    color = pair_line_color,
    alpha = 0.90,
    lineend = "round"
  ) +
  
  geom_errorbar(
    data = plot_long,
    aes(
      x = x_plot,
      ymin = lower,
      ymax = upper,
      color = Annotation
    ),
    width = 0,
    linewidth = errorbar_linewidth
  ) +
  
  geom_point(
    data = plot_long,
    aes(
      x = x_plot,
      y = Enrichment,
      fill = Annotation,
      color = Annotation
    ),
    shape = 21,
    size = point_size,
    stroke = 0.8
  ) +
  
  {
    if (SHOW_SIGNIFICANCE_STARS) {
      
      geom_text(
        data = plot_long[
          sig != ""
        ],
        aes(
          x = x_plot,
          y = sig_y,
          label = sig,
          color = Annotation
        ),
        size = star_text_size,
        fontface = "bold",
        show.legend = FALSE
      )
      
    } else {
      
      geom_blank()
    }
  } +
  
  scale_fill_manual(
    values = annotation_fills,
    breaks = c(
      "Context-dependent",
      "Static effect"
    ),
    name = NULL
  ) +
  
  scale_color_manual(
    values = annotation_colors,
    breaks = c(
      "Context-dependent",
      "Static effect"
    ),
    name = NULL
  ) +
  
  scale_x_continuous(
    breaks = selected$x_position,
    labels = selected$trait_label,
    limits = c(
      0.48,
      nrow(selected) + 0.52
    ),
    expand = c(
      0,
      0
    )
  ) +
  
  scale_y_continuous(
    limits = c(
      plot_y_min,
      y_max
    ),
    expand = expansion(
      mult = c(
        0,
        0.015
      )
    )
  ) +
  
  coord_cartesian(
    clip = "off"
  ) +
  
  labs(
    title = "Selected traits with higher context-dependent enrichment estimates",
    
    subtitle = paste0(
      "Traits ranked by context-dependent minus static-effect enrichment; ",
      "error bars show ±",
      ERRORBAR_MULTIPLIER,
      " s.e.; total h2 z-score > ",
      H2_THRESHOLD
    ),
    
    x = NULL,
    y = "S-LDSC enrichment"
  ) +
  
  theme_minimal(
    base_size = 11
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
      size = 9.5,
      color = "#555555",
      margin = margin(
        b = 8
      )
    ),
    
    axis.title.y = element_text(
      size = 11,
      face = "bold",
      color = "#222222",
      margin = margin(
        r = 7
      )
    ),
    
    axis.text.x = element_text(
      size = 8.2,
      color = "#222222",
      angle = 38,
      hjust = 1,
      vjust = 1
    ),
    
    axis.text.y = element_text(
      size = 9.5,
      color = "#333333"
    ),
    
    axis.ticks.x = element_blank(),
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.major.y = element_line(
      color = "#E4E4E4",
      linewidth = 0.42
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "top",
    
    legend.justification = "right",
    
    legend.direction = "horizontal",
    
    legend.text = element_text(
      size = 9.8
    ),
    
    legend.key.width = grid::unit(
      0.9,
      "cm"
    ),
    
    legend.spacing.x = grid::unit(
      0.18,
      "cm"
    ),
    
    plot.margin = margin(
      t = 8,
      r = 10,
      b = 12,
      l = 10
    )
  )


# =============================================================================
# Save selected data
# =============================================================================

fwrite(
  selected,
  out_selected_data,
  sep = "\t"
)


# =============================================================================
# Save figure
# =============================================================================

ggsave(
  filename = out_pdf,
  plot = p,
  width = 9.0,
  height = 5.2,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_png,
  plot = p,
  width = 9.0,
  height = 5.2,
  units = "in",
  dpi = 600,
  bg = "white"
)


# =============================================================================
# Display
# =============================================================================

print(p)


# =============================================================================
# Completion report
# =============================================================================

message("")
message("Saved Figure 3b:")
message("  PDF: ", out_pdf)
message("  PNG: ", out_png)
message("  Selected trait data: ", out_selected_data)
message("  All paired reliable traits: ", out_all_paired_data)
message("  Reliable trait IDs: ", out_reliable_traits)

message("")
message(
  "Selected ",
  nrow(selected),
  " traits from ",
  nrow(paired),
  " complete reliable trait pairs."
)

message("")
message("Displayed traits:")

print(
  selected[
    ,
    .(
      trait_label,
      trait_group,
      Static_effect,
      Context_dependent,
      Static_effect_p,
      Context_dependent_p,
      static_sig,
      context_sig,
      enrichment_difference
    )
  ]
)