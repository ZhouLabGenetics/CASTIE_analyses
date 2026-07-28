# =============================================================================
# PHATE pseudotime plot from a saved Slingshot PseudotimeOrdering object
#
# - Selects the RDS locally using file.choose()
# - Uses the original fitted Slingshot trajectory
# - Plots:
#       x = PHATE2
#       y = PHATE1
# - Uses a stronger-contrast blue–purple palette
# - Uses the same wide x/y display ratio as the reference plot
# - Uses larger points
# - Saves a PNG in the current working directory
# =============================================================================

suppressPackageStartupMessages({
  library(TrajectoryUtils)
  library(slingshot)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(grid)
})


# =============================================================================
# 1. Select input RDS
# =============================================================================

rds_file <- file.choose()

out_file <- "PHATE_pseudotime_final_bigger_dots.png"

cat("Input RDS:\n", rds_file, "\n\n")
cat("Output directory:\n", getwd(), "\n\n")


# =============================================================================
# 2. Plot settings
# =============================================================================

# Select which Slingshot lineage to plot
lineage_to_plot <- 1


# -----------------------------------------------------------------------------
# Higher-contrast blue–purple palette
#
# Low pseudotime -> high pseudotime
# -----------------------------------------------------------------------------

pseudotime_colors <- c(
  "#260A3F",
  "#43236C",
  "#61468F",
  "#6F69B0",
  "#527FC0",
  "#319BC4",
  "#73BED8",
  "#D4ECF5"
)

# Unequal spacing makes transitions more visible
pseudotime_color_values <- c(
  0.00,
  0.07,
  0.16,
  0.28,
  0.43,
  0.60,
  0.79,
  1.00
)


# -----------------------------------------------------------------------------
# Point and trajectory appearance
# -----------------------------------------------------------------------------

# Only change from the previous version:
point_size  <- 0.70

point_alpha <- 0.96

trajectory_color <- "black"
trajectory_width <- 1.20


# -----------------------------------------------------------------------------
# Output dimensions
# -----------------------------------------------------------------------------

plot_width  <- 9.2
plot_height <- 6.4
plot_dpi    <- 400


# -----------------------------------------------------------------------------
# Visible coordinate window
#
# Actual plotting:
#   x = PHATE2
#   y = PHATE1
# -----------------------------------------------------------------------------

x_limits <- c(-0.033, 0.054)
y_limits <- c(-0.026, 0.097)

x_breaks <- c(
  -0.025,
  0.000,
  0.025,
  0.050
)

y_breaks <- c(
  -0.025,
  0.000,
  0.025,
  0.050,
  0.075
)


# =============================================================================
# 3. Read the saved object
# =============================================================================

obj <- readRDS(rds_file)

cat("Object class:\n")
print(class(obj))

if (!inherits(obj, "PseudotimeOrdering")) {
  stop(
    "The selected RDS is not a PseudotimeOrdering object.\n",
    "Detected class: ",
    paste(class(obj), collapse = ", ")
  )
}


# =============================================================================
# 4. Extract the original reduced-dimensional coordinates
# =============================================================================

reduced_dim <- slingshot::slingReducedDim(obj)

if (is.null(reduced_dim)) {
  stop("No reduced-dimensional coordinates were found in the RDS.")
}

reduced_dim <- as.matrix(reduced_dim)

if (ncol(reduced_dim) < 2) {
  stop(
    "The reduced-dimensional coordinates contain fewer than two columns."
  )
}

cat("\nReduced-dimension matrix:\n")
print(dim(reduced_dim))

cat("\nReduced-dimension column names:\n")
print(colnames(reduced_dim))


# =============================================================================
# 5. Extract the original pseudotime
# =============================================================================

pseudotime_matrix <- slingshot::slingPseudotime(
  obj,
  na = TRUE
)

pseudotime_matrix <- as.matrix(pseudotime_matrix)

cat("\nPseudotime matrix:\n")
print(dim(pseudotime_matrix))

cat("\nPseudotime lineage names:\n")
print(colnames(pseudotime_matrix))

if (
  lineage_to_plot < 1 ||
  lineage_to_plot > ncol(pseudotime_matrix)
) {
  stop(
    "`lineage_to_plot` must be between 1 and ",
    ncol(pseudotime_matrix),
    "."
  )
}


# =============================================================================
# 6. Extract the original fitted Slingshot trajectory
# =============================================================================

curves <- slingshot::slingCurves(obj)

cat("\nNumber of fitted curves:", length(curves), "\n")

if (length(curves) == 0) {
  stop("No fitted Slingshot curves were found in the RDS.")
}

if (lineage_to_plot > length(curves)) {
  stop(
    "`lineage_to_plot` is greater than the number of fitted curves."
  )
}

selected_curve <- curves[[lineage_to_plot]]

if (is.null(selected_curve$s)) {
  stop(
    "The selected fitted curve does not contain coordinates in `$s`."
  )
}

curve_coordinates <- as.matrix(selected_curve$s)

if (ncol(curve_coordinates) < 2) {
  stop("The fitted trajectory contains fewer than two dimensions.")
}

# Put fitted points into their correct trajectory order
if (
  !is.null(selected_curve$ord) &&
  length(selected_curve$ord) > 0
) {
  curve_coordinates <- curve_coordinates[
    selected_curve$ord,
    ,
    drop = FALSE
  ]
}

curve_df <- data.frame(
  PHATE1 = as.numeric(curve_coordinates[, 1]),
  PHATE2 = as.numeric(curve_coordinates[, 2]),
  stringsAsFactors = FALSE
) %>%
  filter(
    is.finite(PHATE1),
    is.finite(PHATE2)
  )

if (nrow(curve_df) == 0) {
  stop("No valid fitted-trajectory coordinates were found.")
}

cat(
  "Number of fitted trajectory coordinates:",
  nrow(curve_df),
  "\n"
)


# =============================================================================
# 7. Build the cell-level plotting data
# =============================================================================

cell_names <- rownames(reduced_dim)

if (is.null(cell_names)) {
  cell_names <- paste0(
    "Cell_",
    seq_len(nrow(reduced_dim))
  )
}

plot_df <- data.frame(
  cell = cell_names,
  PHATE1 = as.numeric(reduced_dim[, 1]),
  PHATE2 = as.numeric(reduced_dim[, 2]),
  Pseudotime = as.numeric(
    pseudotime_matrix[, lineage_to_plot]
  ),
  stringsAsFactors = FALSE
)

plot_df <- plot_df %>%
  filter(
    is.finite(PHATE1),
    is.finite(PHATE2),
    is.finite(Pseudotime)
  ) %>%
  arrange(Pseudotime)

if (nrow(plot_df) == 0) {
  stop("No cells have valid PHATE coordinates and pseudotime.")
}

cat("\nCells plotted:", nrow(plot_df), "\n")

cat(
  "Pseudotime range:",
  min(plot_df$Pseudotime),
  "to",
  max(plot_df$Pseudotime),
  "\n"
)


# =============================================================================
# 8. Pseudotime legend
# =============================================================================

pseudotime_limits <- range(
  plot_df$Pseudotime,
  na.rm = TRUE
)

pseudotime_breaks <- c(
  0.00,
  0.05,
  0.10,
  0.15
)

pseudotime_breaks <- pseudotime_breaks[
  pseudotime_breaks >= pseudotime_limits[1] &
    pseudotime_breaks <= pseudotime_limits[2]
]


# =============================================================================
# 9. Create plot
#
# Mapping:
#   x = PHATE2
#   y = PHATE1
# =============================================================================

p <- ggplot() +
  
  geom_point(
    data = plot_df,
    mapping = aes(
      x = PHATE2,
      y = PHATE1,
      color = Pseudotime
    ),
    size = point_size,
    alpha = point_alpha,
    shape = 16,
    stroke = 0
  ) +
  
  geom_path(
    data = curve_df,
    mapping = aes(
      x = PHATE2,
      y = PHATE1
    ),
    inherit.aes = FALSE,
    color = trajectory_color,
    linewidth = trajectory_width,
    lineend = "round",
    linejoin = "round"
  ) +
  
  scale_color_gradientn(
    colors = pseudotime_colors,
    values = pseudotime_color_values,
    limits = pseudotime_limits,
    breaks = pseudotime_breaks,
    labels = scales::number_format(
      accuracy = 0.01
    ),
    name = "Pseudotime",
    oob = scales::squish,
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0,
      barheight = unit(3.8, "cm"),
      barwidth = unit(0.52, "cm"),
      ticks = TRUE,
      frame.colour = NA
    )
  ) +
  
  scale_x_continuous(
    breaks = x_breaks,
    labels = scales::number_format(
      accuracy = 0.001
    ),
    expand = expansion(mult = 0)
  ) +
  
  scale_y_continuous(
    breaks = y_breaks,
    labels = scales::number_format(
      accuracy = 0.001
    ),
    expand = expansion(mult = 0)
  ) +
  
  labs(
    x = "PHATE 2",
    y = "PHATE 1"
  ) +
  
  coord_cartesian(
    xlim = x_limits,
    ylim = y_limits,
    expand = FALSE,
    clip = "on"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    aspect.ratio = 0.72,
    
    axis.title.x = element_text(
      size = 16,
      color = "black",
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 16,
      color = "black",
      margin = margin(r = 8)
    ),
    
    axis.text = element_text(
      size = 11,
      color = "black"
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.5
    ),
    
    axis.line = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1.0
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 13,
      face = "plain"
    ),
    
    legend.text = element_text(
      size = 10
    ),
    
    legend.box.margin = margin(
      l = 8
    ),
    
    plot.margin = margin(
      t = 10,
      r = 12,
      b = 10,
      l = 10
    )
  )


# Display plot
print(p)


# =============================================================================
# 10. Save PNG in the current working directory
# =============================================================================

ggsave(
  filename = out_file,
  plot = p,
  width = plot_width,
  height = plot_height,
  units = "in",
  dpi = plot_dpi,
  bg = "white"
)


cat(
  "\nFinished.\n",
  "PNG saved to:\n",
  normalizePath(
    out_file,
    mustWork = FALSE
  ),
  "\n",
  sep = ""
)