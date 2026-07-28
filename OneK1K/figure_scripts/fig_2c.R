#!/usr/bin/env Rscript

# =============================================================================
# Lollipop plot of starCAT annotation score distributions
#
# Dots show the median score.
# Horizontal ranges show the interquartile range.
#
# Input:
#   /humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/
#   phenofile/0430/t_all.tsv
#
# Output:
#   starcat_t_context_median_lollipop.pdf
#   starcat_t_context_median_lollipop.png
#   starcat_t_context_median_lollipop_summary.tsv
# =============================================================================


# =============================================================================
# Libraries
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(forcats)
  library(scales)
  library(grid)
})


# =============================================================================
# Input and output
# =============================================================================

pheno_file <- paste0(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/",
  "saige-dynamic/phenofile/0430/t_all.tsv"
)

out_prefix <- "starcat_t_context_median_lollipop"


# =============================================================================
# starCAT contexts used in the T-cell dynamic eQTL model
# =============================================================================

contexts <- c(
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
  "CellCycle.G2M"
)


# =============================================================================
# Context group labels
# =============================================================================

context_group <- data.frame(
  context = contexts,
  
  group = c(
    "CD4 state",                # CD4.Naive
    "CD4 state",                # CD4.CM
    
    "CD4 helper state",         # Th1.Like
    "CD4 helper state",         # Th2.Resting
    "CD4 helper state",         # Th2.Activated
    "CD4 helper state",         # Th17.Activated
    "CD4 helper state",         # Th22
    "CD4 helper state",         # Tfh.1
    "CD4 helper state",         # Tfh.2
    "CD4 helper state",         # Tph
    
    "CD8 state",                # CD8.EM
    "CD8 state",                # CD8.Trm
    "CD8 state",                # TEMRA
    
    "Innate-like/cytotoxic T",  # MAIT
    "Innate-like/cytotoxic T",  # Cytotoxic
    "Innate-like/cytotoxic T",  # Exhaustion
    
    "Cell cycle",               # CellCycle.S
    "Cell cycle"                # CellCycle.G2M
  ),
  
  stringsAsFactors = FALSE
)


# =============================================================================
# Colors
# =============================================================================

t_group_colors <- c(
  "Demographic"             = "#B085B8",
  "Cell cycle"              = "#D8CDEA",
  "CD4 state"               = "#8FA4D8",
  "CD4 helper state"        = "#B3A6D8",
  "CD8 state"               = "#9CC3DE",
  "Innate-like/cytotoxic T" = "#C0D5E8"
)

group_order <- c(
  "CD4 state",
  "CD4 helper state",
  "CD8 state",
  "Innate-like/cytotoxic T",
  "Cell cycle"
)


# =============================================================================
# Read only required columns
# =============================================================================

message("Reading selected starCAT context columns...")

pheno <- tryCatch(
  {
    fread(
      pheno_file,
      select = contexts,
      showProgress = TRUE
    )
  },
  
  error = function(e) {
    
    message("fread(select = contexts) failed.")
    message("Reading the header to check available columns...")
    
    header <- names(
      fread(
        pheno_file,
        nrows = 0
      )
    )
    
    missing_cols <- setdiff(
      contexts,
      header
    )
    
    if (length(missing_cols) > 0) {
      stop(
        "Missing context columns in phenotype file:\n",
        paste(
          missing_cols,
          collapse = ", "
        ),
        "\n\nAvailable columns include:\n",
        paste(
          head(header, 120),
          collapse = ", "
        )
      )
    } else {
      stop(e)
    }
  }
)


# =============================================================================
# Convert context columns to numeric
# =============================================================================

for (ctx in contexts) {
  pheno[[ctx]] <- suppressWarnings(
    as.numeric(pheno[[ctx]])
  )
}


# =============================================================================
# Summarize score distributions
# =============================================================================

summary_df <- rbindlist(
  lapply(
    contexts,
    function(ctx) {
      
      x <- pheno[[ctx]]
      
      x <- x[
        !is.na(x) &
          is.finite(x)
      ]
      
      if (length(x) == 0) {
        return(
          data.table(
            context = ctx,
            n_cells_nonmissing = 0,
            mean_score = NA_real_,
            median_score = NA_real_,
            q10_score = NA_real_,
            q25_score = NA_real_,
            q75_score = NA_real_,
            q90_score = NA_real_,
            max_score = NA_real_
          )
        )
      }
      
      data.table(
        context = ctx,
        n_cells_nonmissing = length(x),
        
        mean_score = as.numeric(
          mean(x)
        ),
        
        median_score = as.numeric(
          median(x)
        ),
        
        q10_score = as.numeric(
          quantile(
            x,
            probs = 0.10,
            names = FALSE
          )
        ),
        
        q25_score = as.numeric(
          quantile(
            x,
            probs = 0.25,
            names = FALSE
          )
        ),
        
        q75_score = as.numeric(
          quantile(
            x,
            probs = 0.75,
            names = FALSE
          )
        ),
        
        q90_score = as.numeric(
          quantile(
            x,
            probs = 0.90,
            names = FALSE
          )
        ),
        
        max_score = as.numeric(
          max(x)
        )
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)


# =============================================================================
# Add group information and order contexts
# =============================================================================

summary_df <- summary_df %>%
  left_join(
    context_group,
    by = "context"
  ) %>%
  mutate(
    group = factor(
      group,
      levels = group_order
    )
  ) %>%
  arrange(
    group,
    desc(median_score)
  ) %>%
  mutate(
    context = factor(
      context,
      levels = rev(context)
    )
  )


# =============================================================================
# Save summary table
# =============================================================================

summary_file <- paste0(
  out_prefix,
  "_summary.tsv"
)

fwrite(
  summary_df,
  summary_file,
  sep = "\t"
)


# =============================================================================
# Determine x-axis range
# =============================================================================

x_upper <- max(
  summary_df$q75_score,
  summary_df$median_score,
  na.rm = TRUE
)

# Add right-side room for median labels
x_upper <- ceiling(
  x_upper * 1.15 * 100
) / 100

# Add left-side room so points close to zero are not clipped
x_lower <- -max(
  0.003,
  x_upper * 0.03
)

# Calculate axis breaks using the meaningful non-negative range
x_breaks <- pretty_breaks(
  n = 5
)(
  c(
    0,
    x_upper
  )
)

x_breaks <- x_breaks[
  x_breaks >= 0 &
    x_breaks <= x_upper
]


# =============================================================================
# Plot: median lollipop with IQR range
# =============================================================================

p <- ggplot(
  summary_df,
  aes(
    y = context,
    color = group,
    fill = group
  )
) +
  
  # Light stem from zero to median
  geom_segment(
    aes(
      x = 0,
      xend = median_score,
      y = context,
      yend = context
    ),
    color = "gray84",
    linewidth = 1.15,
    na.rm = TRUE
  ) +
  
  # IQR line from Q25 to Q75
  geom_errorbarh(
    aes(
      xmin = q25_score,
      xmax = q75_score
    ),
    height = 0,
    linewidth = 1.6,
    alpha = 0.95,
    na.rm = TRUE
  ) +
  
  # Median point
  geom_point(
    aes(
      x = median_score
    ),
    shape = 21,
    size = 5,
    stroke = 0.8,
    color = "gray30",
    na.rm = TRUE
  ) +
  
  # Median value label
  geom_text(
    aes(
      x = median_score,
      label = sprintf(
        "%.3f",
        median_score
      )
    ),
    hjust = -0.25,
    size = 3.4,
    color = "gray22",
    na.rm = TRUE
  ) +
  
  scale_fill_manual(
    values = t_group_colors,
    breaks = group_order,
    drop = FALSE
  ) +
  
  scale_color_manual(
    values = t_group_colors,
    breaks = group_order,
    drop = FALSE
  ) +
  
  # Force the merged legend into one vertical column
  guides(
    color = guide_legend(
      ncol = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = 2,
        size = 4
      )
    ),
    fill = guide_legend(
      ncol = 1,
      byrow = TRUE
    )
  ) +
  
  # Small negative lower limit provides visual padding,
  # while tick labels remain non-negative
  scale_x_continuous(
    limits = c(
      x_lower,
      x_upper
    ),
    breaks = x_breaks,
    labels = label_number(
      accuracy = 0.01
    ),
    expand = expansion(
      mult = c(
        0,
        0.04
      )
    )
  ) +
  
  labs(
    title = "Distribution of starCAT-derived T cell contexts",
    
    subtitle = paste0(
      "Dots show median annotation score; ",
      "horizontal ranges show interquartile range"
    ),
    
    x = "starCAT annotation score",
    y = NULL,
    color = NULL,
    fill = NULL
  ) +
  
  theme_classic(
    base_size = 13
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15,
      color = "gray15"
    ),
    
    plot.subtitle = element_text(
      size = 11.5,
      color = "gray35"
    ),
    
    axis.text.y = element_text(
      size = 11,
      color = "gray20"
    ),
    
    axis.text.x = element_text(
      size = 10.5,
      color = "gray30"
    ),
    
    axis.title.x = element_text(
      size = 11.5,
      color = "gray25",
      margin = margin(
        t = 8
      )
    ),
    
    axis.line.y = element_blank(),
    
    axis.ticks.y = element_blank(),
    
    # Remove all background grid lines
    panel.grid = element_blank(),
    
    # Legend positioned vertically on the right
    legend.position = "right",
    
    legend.direction = "vertical",
    
    legend.box = "vertical",
    
    legend.justification = "center",
    
    legend.text = element_text(
      size = 10.5,
      color = "gray20"
    ),
    
    legend.key.size = unit(
      0.55,
      "cm"
    ),
    
    legend.spacing.y = unit(
      0.16,
      "cm"
    ),
    
    legend.box.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 8
    ),
    
    plot.margin = margin(
      t = 10,
      r = 15,
      b = 10,
      l = 10
    )
  )


# =============================================================================
# Save plots
# =============================================================================

pdf_file <- paste0(
  out_prefix,
  ".pdf"
)

png_file <- paste0(
  out_prefix,
  ".png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 9.6,
  height = 6.4,
  units = "in",
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = p,
  width = 9.6,
  height = 6.4,
  units = "in",
  dpi = 320,
  bg = "white"
)


# =============================================================================
# Finished
# =============================================================================

message("Done!")
message("Saved:")
message("  ", pdf_file)
message("  ", png_file)
message("  ", summary_file)