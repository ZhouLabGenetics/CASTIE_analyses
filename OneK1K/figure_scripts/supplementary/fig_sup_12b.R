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
# Figure 3b-style plot for the JOINT conditional S-LDSC model
#
# Model:
#   baseline-LD + Static + Context-dependent-only
#
# Plot:
#   - Context-dependent-only on LEFT
#   - Static on RIGHT
#   - enrichment estimate +/- 1 s.e.
#   - grey line connects estimates for the same GWAS
#   - traits restricted to total observed-scale h2 z > 4
#   - BMI excluded
#   - traits ranked by:
#         Context-dependent-only enrichment - Static enrichment
#
# NOTE:
#   Stars shown here are based on Enrichment_p, matching the old Fig. 3b style.
#   For claims about an INDEPENDENT conditional contribution, use
#   Coefficient_p / Coefficient_p_fdr from the joint model instead.
# =============================================================================

# =============================================================================
# Paths
# =============================================================================

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc"

SUMMARY_FILE <- file.path(
  BASE_DIR,
  "summary_sldsc_joint_static_dynamicOnly.tsv"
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

out_pdf <- file.path(
  OUT_DIR,
  "fig3b_joint_static_vs_context_dependent_only.pdf"
)

out_png <- file.path(
  OUT_DIR,
  "fig3b_joint_static_vs_context_dependent_only.png"
)

out_data <- file.path(
  OUT_DIR,
  "fig3b_joint_static_vs_context_dependent_only.tsv"
)

# =============================================================================
# Settings
# =============================================================================

H2_THRESHOLD <- 4
ERRORBAR_MULTIPLIER <- 1
SHOW_SIGNIFICANCE_STARS <- TRUE
EXCLUDE_BMI <- TRUE

context_offset <- -0.14
static_offset  <-  0.14

point_size <- 3.3
errorbar_linewidth <- 0.70
pair_linewidth <- 0.65
star_text_size <- 3.2

# =============================================================================
# Colors -- same palette as previous Fig. 3b
# =============================================================================

context_fill   <- "#C989AE"
context_border <- "#8D4F71"

static_fill    <- "#D7E0EA"
static_border  <- "#788695"

pair_line_color <- "#B0B0B0"

annotation_fills <- c(
  "Context-dependent-only" = context_fill,
  "Static" = static_fill
)

annotation_colors <- c(
  "Context-dependent-only" = context_border,
  "Static" = static_border
)

# =============================================================================
# Helpers
# =============================================================================

make_significance_label <- function(p_value) {
  out <- rep("", length(p_value))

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
  pattern = "^(all_dynamic|all_main|all_static|all_union)__.*\\.log$",
  full.names = TRUE
)

if (length(log_files) == 0) {
  stop(
    "No all_dynamic/all_main/all_static/all_union logs found in:\n",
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
  stop("No valid total-h2 estimates recovered.")
}

h2 <- rbindlist(
  h2_list,
  fill = TRUE
)

# Same GWAS total h2 can appear in multiple annotation runs.
# Use the median to protect against tiny parsing/run differences.
h2_summary <- h2[
  ,
  .(
    h2 = median(h2, na.rm = TRUE),
    h2_se = median(h2_se, na.rm = TRUE),
    h2z = median(h2z, na.rm = TRUE),
    n_logs = .N
  ),
  by = gwas
]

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
# Read joint S-LDSC summary
# =============================================================================

x <- fread(
  SUMMARY_FILE
)

required_columns <- c(
  "gwas",
  "annotation",
  "Enrichment",
  "Enrichment_se",
  "Enrichment_p",
  "Coefficient",
  "Coefficient_z",
  "Coefficient_p",
  "Coefficient_p_fdr"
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

x <- x[
  annotation %in% c(
    "Context-dependent-only",
    "Static"
  )
]

x <- x[
  gwas %in% reliable_traits
]

# Keep only traits that have BOTH annotations.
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
  stop("No paired reliable traits found.")
}

# =============================================================================
# Wide table for ranking
# =============================================================================

wide <- dcast(
  x,
  gwas ~ annotation,
  value.var = "Enrichment"
)

setnames(
  wide,
  old = c(
    "Context-dependent-only",
    "Static"
  ),
  new = c(
    "context_enrichment",
    "static_enrichment"
  )
)

wide[
  ,
  enrichment_difference :=
    context_enrichment -
    static_enrichment
]

wide <- merge(
  wide,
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

setorder(
  wide,
  -enrichment_difference
)

wide[
  ,
  trait_order := .I
]

# =============================================================================
# Merge plotting order back
# =============================================================================

plot_dt <- merge(
  x,
  wide[
    ,
    .(
      gwas,
      enrichment_difference,
      total_h2_z,
      trait_order
    )
  ],
  by = "gwas",
  all.x = TRUE
)

plot_dt[
  ,
  annotation := factor(
    annotation,
    levels = c(
      "Context-dependent-only",
      "Static"
    )
  )
]

# x-axis ordering = descending dynamic-only minus static enrichment.
trait_levels <- wide[
  order(trait_order),
  gwas
]

plot_dt[
  ,
  gwas_factor := factor(
    gwas,
    levels = trait_levels
  )
]

plot_dt[
  ,
  x_base := as.numeric(
    gwas_factor
  )
]

plot_dt[
  ,
  x_plot := x_base +
    fifelse(
      annotation == "Context-dependent-only",
      context_offset,
      static_offset
    )
]

plot_dt[
  ,
  ymin := Enrichment -
    ERRORBAR_MULTIPLIER *
    Enrichment_se
]

plot_dt[
  ,
  ymax := Enrichment +
    ERRORBAR_MULTIPLIER *
    Enrichment_se
]

plot_dt[
  ,
  sig_label := make_significance_label(
    Enrichment_p
  )
]

# Put star just above each error bar.
plot_dt[
  ,
  star_y := ymax +
    0.04 *
    max(
      c(
        ymax,
        Enrichment
      ),
      na.rm = TRUE
    )
]

# Pair-line coordinates.
pairs <- dcast(
  plot_dt,
  gwas + gwas_factor + x_base ~ annotation,
  value.var = "Enrichment"
)

setnames(
  pairs,
  old = c(
    "Context-dependent-only",
    "Static"
  ),
  new = c(
    "context_y",
    "static_y"
  )
)

pairs[
  ,
  context_x := x_base +
    context_offset
]

pairs[
  ,
  static_x := x_base +
    static_offset
]

# =============================================================================
# Export plotted data
# =============================================================================

out_table <- merge(
  plot_dt[
    ,
    .(
      gwas,
      annotation,
      Enrichment,
      Enrichment_se,
      Enrichment_p,
      Enrichment_p_fdr,
      Coefficient,
      Coefficient_z,
      Coefficient_p,
      Coefficient_p_fdr,
      total_h2_z
    )
  ],
  wide[
    ,
    .(
      gwas,
      enrichment_difference,
      trait_order
    )
  ],
  by = "gwas",
  all.x = TRUE
)

setorder(
  out_table,
  trait_order,
  annotation
)

fwrite(
  out_table,
  out_data,
  sep = "\t"
)

# =============================================================================
# Plot
# =============================================================================

p <- ggplot() +

  # line connecting paired estimates
  geom_segment(
    data = pairs,
    aes(
      x = context_x,
      xend = static_x,
      y = context_y,
      yend = static_y
    ),
    linewidth = pair_linewidth,
    color = pair_line_color
  ) +

  # error bars
  geom_errorbar(
    data = plot_dt,
    aes(
      x = x_plot,
      ymin = ymin,
      ymax = ymax,
      color = annotation
    ),
    width = 0,
    linewidth = errorbar_linewidth
  ) +

  # points
  geom_point(
    data = plot_dt,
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

  # enrichment = 1 reference
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey55"
  ) +

  scale_fill_manual(
    values = annotation_fills
  ) +

  scale_color_manual(
    values = annotation_colors
  ) +

  scale_x_continuous(
    breaks = seq_along(trait_levels),
    labels = trait_levels,
    expand = expansion(
      mult = c(0.015, 0.025)
    )
  ) +

  labs(
    x = NULL,
    y = "S-LDSC enrichment",
    fill = NULL,
    color = NULL,
    title = "Conditional S-LDSC enrichment",
    subtitle = "Static + context-dependent-only modeled jointly with baseline-LD; total h² z-score > 4"
  ) +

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
      0, 0, 2, 0
    ),
    panel.grid = element_blank()
  )

if (SHOW_SIGNIFICANCE_STARS) {

  p <- p +
    geom_text(
      data = plot_dt[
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

cat("\nSaved:\n")
cat("  ", out_pdf, "\n")
cat("  ", out_png, "\n")
cat("  ", out_data, "\n")

cat(
  "\nIMPORTANT: stars reflect Enrichment_p, as in the old figure.\n",
  "For the conditional independent-contribution test, report Coefficient_p / Coefficient_p_fdr.\n",
  sep = ""
)
