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

out_pdf <- file.path(
  OUT_DIR,
  "fig3b_all_reliable_context_vs_union.pdf"
)

out_png <- file.path(
  OUT_DIR,
  "fig3b_all_reliable_context_vs_union.png"
)

out_data <- file.path(
  OUT_DIR,
  "fig3b_all_reliable_context_vs_union.tsv"
)

# =============================================================================
# Settings
# =============================================================================

H2_THRESHOLD <- 4
ERRORBAR_MULTIPLIER <- 1
SHOW_SIGNIFICANCE_STARS <- TRUE

context_offset <- -0.14
union_offset   <-  0.14

point_size <- 3.3
errorbar_linewidth <- 0.70
pair_linewidth <- 0.65
star_text_size <- 3.2

# =============================================================================
# Colors
# =============================================================================

context_fill   <- "#C989AE"
context_border <- "#8D4F71"

union_fill     <- "#D7E0EA"
union_border   <- "#788695"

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
# Helper functions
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
# Total h2 reliability filter
# =============================================================================

log_files <- list.files(
  RESULT_DIR,
  pattern = "^(all_dynamic|all_main|all_static|all_union)__.*\\.log$",
  full.names = TRUE
)

if (length(log_files) == 0) {
  stop(
    "No matching S-LDSC log files found in:\n",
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
    "No valid total-h2 estimates recovered."
  )
}

h2 <- rbindlist(
  h2_list,
  fill = TRUE
)

# Total h2 should be essentially the same across annotation models;
# median across available logs provides one robust trait-level estimate.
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

# h2 > 4 and exclude BMI
reliable_traits <- h2_summary[
  is.finite(h2z) &
    h2z > H2_THRESHOLD &
    !grepl("BMI", gwas, ignore.case = TRUE),
  gwas
]

message(
  "Reliable traits (h2 z > ",
  H2_THRESHOLD,
  ", BMI excluded): ",
  length(reliable_traits)
)

# =============================================================================
# Read enrichment summary
# =============================================================================

d <- fread(
  SUMMARY_FILE
)

required_cols <- c(
  "annot",
  "gwas",
  "Enrichment",
  "Enrichment_se",
  "Enrichment_p"
)

missing_cols <- setdiff(
  required_cols,
  names(d)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing columns in summary file: ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}

d[
  ,
  `:=`(
    gwas = as.character(gwas),
    annot = as.character(annot),
    Enrichment = as.numeric(Enrichment),
    Enrichment_se = as.numeric(Enrichment_se),
    Enrichment_p = as.numeric(Enrichment_p)
  )
]

# Keep only context-dependent and union
d <- d[
  annot %in% c(
    "all_dynamic",
    "all_union"
  )
]

d[
  ,
  Annotation := fifelse(
    annot == "all_dynamic",
    "Context-dependent",
    "Static + context-dependent"
  )
]

# Reliable traits only, no BMI
d <- d[
  gwas %in% reliable_traits
]

d <- d[
  is.finite(Enrichment) &
    is.finite(Enrichment_se) &
    Enrichment_se >= 0
]

# In case of accidental duplicates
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
# Require matched context + union pair
# =============================================================================

pair_check <- d[
  ,
  .(
    has_context = any(
      Annotation == "Context-dependent"
    ),
    has_union = any(
      Annotation == "Static + context-dependent"
    )
  ),
  by = gwas
]

complete_traits <- pair_check[
  has_context &
    has_union,
  gwas
]

d <- d[
  gwas %in% complete_traits
]

message(
  "Complete context/union pairs: ",
  length(complete_traits)
)

# =============================================================================
# Wide format
# =============================================================================

paired_enrichment <- dcast(
  d,
  gwas ~ Annotation,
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

setnames(
  paired_enrichment,
  old = c(
    "Context-dependent",
    "Static + context-dependent"
  ),
  new = c(
    "Context_dependent",
    "Union"
  )
)

setnames(
  paired_se,
  old = c(
    "Context-dependent",
    "Static + context-dependent"
  ),
  new = c(
    "Context_dependent_se",
    "Union_se"
  )
)

setnames(
  paired_p,
  old = c(
    "Context-dependent",
    "Static + context-dependent"
  ),
  new = c(
    "Context_dependent_p",
    "Union_p"
  )
)

paired <- merge(
  paired_enrichment,
  paired_se,
  by = "gwas"
)

paired <- merge(
  paired,
  paired_p,
  by = "gwas"
)

paired <- merge(
  paired,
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
# Differences / error bars / stars
# =============================================================================

paired[
  ,
  enrichment_difference :=
    Context_dependent - Union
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

paired[
  ,
  union_lower :=
    Union -
    ERRORBAR_MULTIPLIER * Union_se
]

paired[
  ,
  union_upper :=
    Union +
    ERRORBAR_MULTIPLIER * Union_se
]

paired[
  ,
  context_sig := make_significance_label(
    Context_dependent_p
  )
]

paired[
  ,
  union_sig := make_significance_label(
    Union_p
  )
]

# Rank all traits by context-dependent minus union enrichment
setorder(
  paired,
  -enrichment_difference,
  -Context_dependent
)

paired[
  ,
  plot_order := seq_len(.N)
]

paired[
  ,
  x_position := plot_order
]

# Use GWAS IDs as labels so every reliable trait is retained
paired[
  ,
  trait_label := gwas
]

# =============================================================================
# Long format for plotting
# =============================================================================

plot_context <- paired[
  ,
  .(
    gwas,
    trait_label,
    plot_order,
    x_position,
    Annotation = "Context-dependent",
    Enrichment = Context_dependent,
    lower = context_lower,
    upper = context_upper,
    sig = context_sig
  )
]

plot_union <- paired[
  ,
  .(
    gwas,
    trait_label,
    plot_order,
    x_position,
    Annotation = "Static + context-dependent",
    Enrichment = Union,
    lower = union_lower,
    upper = union_upper,
    sig = union_sig
  )
]

plot_long <- rbindlist(
  list(
    plot_context,
    plot_union
  )
)

plot_long[
  ,
  Annotation := factor(
    Annotation,
    levels = c(
      "Context-dependent",
      "Static + context-dependent"
    )
  )
]

plot_long[
  ,
  x_plot := x_position + fifelse(
    Annotation == "Context-dependent",
    context_offset,
    union_offset
  )
]

# =============================================================================
# Star positions / y range
# =============================================================================

all_estimate_values <- c(
  plot_long$lower,
  plot_long$upper,
  1
)

all_estimate_values <- all_estimate_values[
  is.finite(all_estimate_values)
]

base_range <- range(
  all_estimate_values,
  na.rm = TRUE
)

star_offset <- diff(base_range) * 0.025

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

y_padding <- diff(y_range) * 0.07

if (
  !is.finite(y_padding) ||
  y_padding == 0
) {
  y_padding <- 0.4
}

y_min <- min(
  -1.5,
  y_range[1] - y_padding
)

y_max <- y_range[2] + y_padding

# =============================================================================
# Plot
# =============================================================================

p <- ggplot() +
  
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "#7F7F7F",
    linewidth = 0.6
  ) +
  
  geom_segment(
    data = paired,
    aes(
      x = x_position + context_offset,
      xend = x_position + union_offset,
      y = Context_dependent,
      yend = Union
    ),
    inherit.aes = FALSE,
    linewidth = pair_linewidth,
    color = pair_line_color,
    alpha = 0.70,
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
      "Static + context-dependent"
    ),
    name = NULL
  ) +
  
  scale_color_manual(
    values = annotation_colors,
    breaks = c(
      "Context-dependent",
      "Static + context-dependent"
    ),
    name = NULL
  ) +
  
  scale_x_continuous(
    breaks = paired$x_position,
    labels = paired$trait_label,
    limits = c(
      0.45,
      nrow(paired) + 0.55
    ),
    expand = c(
      0,
      0
    )
  ) +
  
  scale_y_continuous(
    limits = c(
      y_min,
      y_max
    ),
    expand = expansion(
      mult = c(
        0,
        0.01
      )
    )
  ) +
  
  labs(
    title = "S-LDSC heritability enrichment: context-dependent vs static + context-dependent eQTL annotations",
    
    subtitle = paste0(
      "Reliable immune/blood + lipid traits (total-h2 z > ",
      H2_THRESHOLD,
      "; BMI excluded; n = ",
      nrow(paired),
      "); * p<0.05  ** p<0.01  *** p<0.001 (enrichment)"
    ),
    
    x = NULL,
    y = "S-LDSC enrichment (+/- s.e.)"
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      color = "#222222"
    ),
    
    plot.subtitle = element_text(
      size = 9.3,
      color = "#555555",
      margin = margin(
        b = 10
      )
    ),
    
    axis.title.y = element_text(
      size = 11,
      face = "bold",
      color = "#222222"
    ),
    
    axis.text.x = element_text(
      size = 7.3,
      angle = 52,
      hjust = 1,
      vjust = 1,
      color = "#222222"
    ),
    
    axis.text.y = element_text(
      size = 9.5,
      color = "#333333"
    ),
    
    axis.ticks.x = element_blank(),
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.major.y = element_line(
      color = "#E5E5E5",
      linewidth = 0.42
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "top",
    legend.justification = "right",
    legend.direction = "horizontal",
    
    legend.text = element_text(
      size = 9.8
    ),
    
    plot.margin = margin(
      t = 8,
      r = 10,
      b = 18,
      l = 10
    )
  )

# =============================================================================
# Save
# =============================================================================

fwrite(
  paired,
  out_data,
  sep = "\t"
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 18,
  height = 8.2,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_png,
  plot = p,
  width = 18,
  height = 8.2,
  units = "in",
  dpi = 400,
  bg = "white"
)

print(p)

message("")
message("Saved:")
message("  PDF: ", out_pdf)
message("  PNG: ", out_png)
message("  Data: ", out_data)
message("  Traits shown: ", nrow(paired))
