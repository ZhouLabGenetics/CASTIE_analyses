#!/usr/bin/env Rscript

.libPaths(c(
  "/humgen/atgu1/fin/cliu/Rlibs",
  .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# =============================================================================
# Fig. 3b-matched plot
#
# Comparison:
#   Context-dependent
#   vs
#   Static + context-dependent
#
# AESTHETICS ARE MATCHED TO:
#   fig3b_joint_static_vs_context_dependent_only.R
#
# - same colors
# - same point size
# - same error-bar width
# - same x offsets
# - same paired-line width
# - same star size / placement
# - same theme_classic()
# - same font sizes
# - same x-axis angle
# - same legend placement
# - same plot dimensions
#
# Trait order is taken from:
#   fig3b_joint_static_vs_context_dependent_only.tsv
# =============================================================================


# =============================================================================
# Paths
# =============================================================================

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc"

SUMMARY_FILE <- file.path(
  BASE_DIR,
  "summary_sldsc_main_dynamic_union.tsv"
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

# Original Fig. 3b output:
# used to copy EXACT trait order
REFERENCE_FILE <- file.path(
  OUT_DIR,
  "fig3b_joint_static_vs_context_dependent_only.tsv"
)

out_pdf <- file.path(
  OUT_DIR,
  "fig3b_context_vs_union_matched.pdf"
)

out_png <- file.path(
  OUT_DIR,
  "fig3b_context_vs_union_matched.png"
)

out_data <- file.path(
  OUT_DIR,
  "fig3b_context_vs_union_matched.tsv"
)


# =============================================================================
# Settings
# EXACTLY MATCH ORIGINAL FIG. 3b
# =============================================================================

H2_THRESHOLD <- 4

ERRORBAR_MULTIPLIER <- 1
SHOW_SIGNIFICANCE_STARS <- TRUE
EXCLUDE_BMI <- TRUE

# same offsets
context_offset <- -0.14
union_offset   <-  0.14

# same sizes
point_size <- 3.3
errorbar_linewidth <- 0.70
pair_linewidth <- 0.65
star_text_size <- 3.2


# =============================================================================
# Colors
# EXACTLY MATCH ORIGINAL FIG. 3b
# =============================================================================

context_fill   <- "#C989AE"
context_border <- "#8D4F71"

# Union uses the same blue-grey aesthetic as Static
union_fill   <- "#D7E0EA"
union_border <- "#788695"

pair_line_color <- "#B0B0B0"

annotation_fills <- c(
  "Context-dependent" = context_fill,
  "Static + context-dependent" = union_fill
)

annotation_colors <- c(
  "Context-dependent" = context_border,
  "Static + context-dependent" = union_border
)


# =============================================================================
# Helpers
# =============================================================================

make_significance_label <- function(p_value) {
  
  out <- rep(
    "",
    length(p_value)
  )
  
  out[
    is.finite(p_value) &
      p_value < 0.05
  ] <- "*"
  
  out[
    is.finite(p_value) &
      p_value < 0.01
  ] <- "**"
  
  out[
    is.finite(p_value) &
      p_value < 0.001
  ] <- "***"
  
  out
}


read_h2_log <- function(file_path) {
  
  base_name <- sub(
    "\\.log$",
    "",
    basename(file_path)
  )
  
  trait_name <- sub(
    "^(all_dynamic|all_main|all_static|all_union)__",
    "",
    base_name
  )
  
  log_lines <- tryCatch(
    readLines(
      file_path,
      warn = FALSE
    ),
    error = function(e) character()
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

if (!file.exists(REFERENCE_FILE)) {
  stop(
    "Reference Fig. 3b TSV does not exist:\n",
    REFERENCE_FILE
  )
}

if (!dir.exists(RESULT_DIR)) {
  stop(
    "Result directory does not exist:\n",
    RESULT_DIR
  )
}


# =============================================================================
# Read total h2 from existing LDSC logs
# =============================================================================

log_files <- list.files(
  RESULT_DIR,
  pattern =
    "^(all_dynamic|all_main|all_static|all_union)__.*\\.log$",
  full.names = TRUE
)

if (length(log_files) == 0) {
  stop(
    "No S-LDSC logs found in:\n",
    RESULT_DIR
  )
}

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
    "No valid total-h2 estimates recovered."
  )
}

h2 <- rbindlist(
  h2_list,
  fill = TRUE
)


# =============================================================================
# Summarize total h2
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


# =============================================================================
# Reliable traits
# =============================================================================

reliable_traits <- h2_summary[
  is.finite(h2z) &
    h2z > H2_THRESHOLD,
  gwas
]

if (EXCLUDE_BMI) {
  
  reliable_traits <- reliable_traits[
    !grepl(
      "BMI",
      reliable_traits,
      ignore.case = TRUE
    )
  ]
}

cat(
  "Traits passing total h2 z >",
  H2_THRESHOLD,
  "after exclusions:",
  length(reliable_traits),
  "\n"
)


# =============================================================================
# Read context + union summary
# =============================================================================

x <- fread(
  SUMMARY_FILE
)

required_columns <- c(
  "annot",
  "gwas",
  "Enrichment",
  "Enrichment_se",
  "Enrichment_p"
)

missing_columns <- setdiff(
  required_columns,
  names(x)
)

if (length(missing_columns) > 0) {
  
  stop(
    "Missing required columns: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


# =============================================================================
# Keep only Context-dependent + Union
# =============================================================================

x <- x[
  annot %in% c(
    "all_dynamic",
    "all_union"
  )
]

x[
  ,
  annotation := fifelse(
    annot == "all_dynamic",
    "Context-dependent",
    "Static + context-dependent"
  )
]


# =============================================================================
# Reliable traits only
# =============================================================================

x <- x[
  gwas %in% reliable_traits
]

x <- x[
  is.finite(Enrichment) &
    is.finite(Enrichment_se)
]


# =============================================================================
# Keep only paired traits
# =============================================================================

pair_counts <- x[
  ,
  uniqueN(annotation),
  by = gwas
]

paired_traits <- pair_counts[
  V1 == 2,
  gwas
]

x <- x[
  gwas %in% paired_traits
]

if (nrow(x) == 0) {
  stop(
    "No paired reliable Context-dependent / Union traits found."
  )
}


# =============================================================================
# Read EXACT trait order from original Fig. 3b
# =============================================================================

ref <- fread(
  REFERENCE_FILE
)

if (
  !all(
    c(
      "gwas",
      "trait_order"
    ) %in% names(ref)
  )
) {
  
  stop(
    "Reference Fig. 3b TSV must contain:",
    "\n  gwas",
    "\n  trait_order"
  )
}

ref_order <- unique(
  ref[
    ,
    .(
      gwas,
      trait_order
    )
  ]
)

setorder(
  ref_order,
  trait_order
)

# Keep only traits appearing in BOTH figures
trait_levels <- ref_order[
  gwas %in% paired_traits,
  gwas
]

cat(
  "Traits shared with original Fig. 3b:",
  length(trait_levels),
  "\n"
)

if (length(trait_levels) == 0) {
  stop(
    "No overlapping traits between union analysis and original Fig. 3b."
  )
}

x <- x[
  gwas %in% trait_levels
]


# =============================================================================
# Force exact x-axis ordering
# =============================================================================

x[
  ,
  gwas_factor := factor(
    gwas,
    levels = trait_levels
  )
]

x[
  ,
  x_base := as.numeric(
    gwas_factor
  )
]


# =============================================================================
# Annotation order
# =============================================================================

x[
  ,
  annotation := factor(
    annotation,
    levels = c(
      "Context-dependent",
      "Static + context-dependent"
    )
  )
]


# =============================================================================
# Offset x positions
# EXACT same geometry as original
# =============================================================================

x[
  ,
  x_plot :=
    x_base +
    fifelse(
      annotation ==
        "Context-dependent",
      context_offset,
      union_offset
    )
]


# =============================================================================
# Error bars
# =============================================================================

x[
  ,
  ymin :=
    Enrichment -
    ERRORBAR_MULTIPLIER *
    Enrichment_se
]

x[
  ,
  ymax :=
    Enrichment +
    ERRORBAR_MULTIPLIER *
    Enrichment_se
]


# =============================================================================
# Significance stars
# EXACT same logic as original
# =============================================================================

x[
  ,
  sig_label :=
    make_significance_label(
      Enrichment_p
    )
]


# =============================================================================
# Star positions
# EXACT same formula as original
# =============================================================================

x[
  ,
  star_y :=
    ymax +
    0.04 *
    max(
      c(
        ymax,
        Enrichment
      ),
      na.rm = TRUE
    )
]


# =============================================================================
# Pair-line coordinates
# =============================================================================

pairs <- dcast(
  x,
  gwas + gwas_factor + x_base ~ annotation,
  value.var = "Enrichment"
)

setnames(
  pairs,
  old = c(
    "Context-dependent",
    "Static + context-dependent"
  ),
  new = c(
    "context_y",
    "union_y"
  )
)

pairs[
  ,
  context_x :=
    x_base +
    context_offset
]

pairs[
  ,
  union_x :=
    x_base +
    union_offset
]


# =============================================================================
# Add original trait order for export
# =============================================================================

x <- merge(
  x,
  ref_order,
  by = "gwas",
  all.x = TRUE
)

setorder(
  x,
  trait_order,
  annotation
)


# =============================================================================
# Export plotted data
# =============================================================================

fwrite(
  x,
  out_data,
  sep = "\t"
)


# =============================================================================
# Plot
# =============================================================================

p <- ggplot() +
  
  # -------------------------------------------------------------------------
# grey line connecting paired estimates
# EXACT original style
# -------------------------------------------------------------------------

geom_segment(
  data = pairs,
  aes(
    x = context_x,
    xend = union_x,
    y = context_y,
    yend = union_y
  ),
  linewidth = pair_linewidth,
  color = pair_line_color
) +
  
  # -------------------------------------------------------------------------
# error bars
# -------------------------------------------------------------------------

geom_errorbar(
  data = x,
  aes(
    x = x_plot,
    ymin = ymin,
    ymax = ymax,
    color = annotation
  ),
  width = 0,
  linewidth = errorbar_linewidth
) +
  
  # -------------------------------------------------------------------------
# points
# -------------------------------------------------------------------------

geom_point(
  data = x,
  aes(
    x = x_plot,
    y = Enrichment,
    fill = annotation,
    color = annotation
  ),
  shape = 21,
  size = point_size,
  stroke = 0.85
) +
  
  # -------------------------------------------------------------------------
# enrichment = 1
# -------------------------------------------------------------------------

geom_hline(
  yintercept = 1,
  linetype = "dashed",
  linewidth = 0.55,
  color = "grey55"
) +
  
  # -------------------------------------------------------------------------
# colors
# -------------------------------------------------------------------------

scale_fill_manual(
  values = annotation_fills
) +
  
  scale_color_manual(
    values = annotation_colors
  ) +
  
  # -------------------------------------------------------------------------
# x axis
# EXACT same expansion
# -------------------------------------------------------------------------

scale_x_continuous(
  breaks = seq_along(
    trait_levels
  ),
  labels = trait_levels,
  expand = expansion(
    mult = c(
      0.015,
      0.025
    )
  )
) +
  
  # -------------------------------------------------------------------------
# labels
# -------------------------------------------------------------------------

labs(
  x = NULL,
  
  y = "S-LDSC enrichment",
  
  fill = NULL,
  color = NULL,
  
  title =
    "S-LDSC enrichment",
  
  subtitle =
    "Context-dependent vs static + context-dependent annotations; total h² z-score > 4"
) +
  
  # =========================================================================
# EXACT THEME FROM ORIGINAL FIG. 3b
# =========================================================================

theme_classic(
  base_size = 11
) +
  
  theme(
    
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1,
      size = 8.2
    ),
    
    axis.text.y = element_text(
      size = 9.5
    ),
    
    axis.title.y = element_text(
      size = 11
    ),
    
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    
    plot.subtitle = element_text(
      size = 9.5
    ),
    
    legend.position = "top",
    
    legend.justification = "left",
    
    legend.box.just = "left",
    
    legend.margin = margin(
      0,
      0,
      2,
      0
    ),
    
    panel.grid = element_blank()
  )


# =============================================================================
# Significance stars
# EXACT same styling
# =============================================================================

if (SHOW_SIGNIFICANCE_STARS) {
  
  p <- p +
    
    geom_text(
      data = x[
        sig_label != ""
      ],
      aes(
        x = x_plot,
        y = star_y,
        label = sig_label,
        color = annotation
      ),
      size = star_text_size,
      show.legend = FALSE
    )
}


# =============================================================================
# Save
# EXACT same width / height logic
# =============================================================================

n_traits <- length(
  trait_levels
)

plot_width <- max(
  10,
  n_traits * 0.34
)

ggsave(
  out_pdf,
  p,
  width = plot_width,
  height = 5.8,
  units = "in"
)

ggsave(
  out_png,
  p,
  width = plot_width,
  height = 5.8,
  units = "in",
  dpi = 400
)

print(p)


# =============================================================================
# Report
# =============================================================================

cat("\nSaved:\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
cat("  ", out_data, "\n")

cat(
  "\nTraits plotted: ",
  length(trait_levels),
  "\n",
  sep = ""
)

cat(
  "\nTrait order copied from original Fig. 3b:\n"
)

print(
  data.table(
    trait_order =
      seq_along(trait_levels),
    
    gwas =
      trait_levels
  )
)