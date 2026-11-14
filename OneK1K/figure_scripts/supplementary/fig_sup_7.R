#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# T cell context-only eGene UpSet plot
# Custom ggplot version; no ComplexUpset dependency
# Left set-size bars colored by T-cell context group
# Active intersections colored by T-cell color
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

input_dir <- ifelse(
  length(args) >= 1,
  args[1],
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/t_all/0507/step3"
)

out_prefix <- ifelse(
  length(args) >= 2,
  args[2],
  file.path(input_dir, "t_all_context_only_egene_upset")
)

# Third argument:
#   30   = show top 30 observed intersections
#   60   = show top 60 observed intersections
#   all  = show all observed non-empty intersections
top_n_arg <- ifelse(length(args) >= 3, args[3], "30")

show_all <- tolower(top_n_arg) %in% c(
  "all",
  "inf",
  "infinite",
  "all_intersections"
)

top_n_intersections <- ifelse(
  show_all,
  Inf,
  as.integer(top_n_arg)
)

if (!show_all && is.na(top_n_intersections)) {
  stop("Third argument must be a number, e.g. 30 or 60, or 'all'.")
}

out_dir <- dirname(out_prefix)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

message("Input directory: ", input_dir)
message("Output prefix: ", out_prefix)

if (show_all) {
  message("Intersections shown: all observed non-empty intersections")
} else {
  message("Top intersections shown: ", top_n_intersections)
}

# ============================================================
# Theme
# ============================================================

theme_nature <- function(base_size = 8, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(
        color = "black",
        face = "bold",
        hjust = 0
      ),
      plot.subtitle = element_text(
        color = "black",
        hjust = 0
      ),
      plot.caption = element_text(
        color = "grey30",
        hjust = 0
      ),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      legend.position = "none",
      panel.grid.minor = element_blank()
    )
}

# ============================================================
# Main T-cell colors
# ============================================================

t_all_color <- "#9ab7d3"
t_all_color_dark <- "#6F93B8"
bg_dot_color <- "grey86"

# ============================================================
# T-cell context grouping and colors for left set-size bars
# Lighter blue/purple-centered palette
# ============================================================

t_context_group <- c(
  "Age"             = "Demographic",
  "Sex"             = "Demographic",
  
  "S score"         = "Cell cycle",
  "G2M score"       = "Cell cycle",
  
  "CD4.Naive"       = "CD4 state",
  "CD4.CM"          = "CD4 state",
  
  "Th1.Like"        = "CD4 helper state",
  "Th2.Resting"     = "CD4 helper state",
  "Th2.Activated"   = "CD4 helper state",
  "Th17.Activated"  = "CD4 helper state",
  "Th22"            = "CD4 helper state",
  "Tfh.1"           = "CD4 helper state",
  "Tfh.2"           = "CD4 helper state",
  "Tph"             = "CD4 helper state",
  
  "CD8.EM"          = "CD8 state",
  "CD8.Trm"         = "CD8 state",
  "TEMRA"           = "CD8 state",
  
  "MAIT"            = "Innate-like/cytotoxic T",
  "Cytotoxic"       = "Innate-like/cytotoxic T",
  "Exhaustion"      = "Innate-like/cytotoxic T"
)


t_group_colors <- c(
  "Demographic"             = "#91BBDD",
  "Cell cycle"              = "#D8CDEA",
  "CD4 state"               = "#8FA4D8",
  "CD4 helper state"        = "#B3A6D8",
  "CD8 state"               = "#B085B8",
  "Innate-like/cytotoxic T" = "#C0D5E8"
)




t_context_colors_grouped <- t_group_colors[t_context_group]
names(t_context_colors_grouped) <- names(t_context_group)

# ============================================================
# Read context eGene files
# ============================================================

all_files <- list.files(
  input_dir,
  pattern = "_egene_genes\\.txt$",
  full.names = TRUE
)

exclude_files <- c(
  "pval_ge_CCT_egene_genes.txt",
  "pval_main_egene_genes.txt"
)

files <- all_files[!basename(all_files) %in% exclude_files]

if (length(files) == 0) {
  stop("No context eGene files found after exclusions.")
}

context_names <- basename(files) %>%
  str_replace("_egene_genes\\.txt$", "")

pretty_context <- function(x) {
  x %>%
    str_replace("^pval_", "") %>%
    str_replace_all("_", ".") %>%
    str_replace("^age$", "Age") %>%
    str_replace("^sex$", "Sex") %>%
    str_replace("^CellCycle\\.S$", "S score") %>%
    str_replace("^CellCycle\\.G2M$", "G2M score")
}

context_labels <- pretty_context(context_names)
names(files) <- context_labels

message("Found ", length(files), " context files:")
print(data.frame(context = context_labels, file = basename(files)))

if (length(files) != 20) {
  warning("Expected 20 contexts, but found ", length(files), ".")
}

gene_sets <- lapply(files, function(f) {
  x <- fread(f, header = FALSE, data.table = FALSE)
  genes <- unique(as.character(x[[1]]))
  genes <- genes[!is.na(genes) & genes != ""]
  genes
})

gene_sets <- gene_sets[lengths(gene_sets) > 0]

# Preferred T-cell context order
preferred_order <- c(
  "Age",
  "Sex",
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
  "S score",
  "G2M score"
)

context_cols <- names(gene_sets)

ordered_contexts <- c(
  preferred_order[preferred_order %in% context_cols],
  setdiff(context_cols, preferred_order)
)

gene_sets <- gene_sets[ordered_contexts]

all_genes <- sort(unique(unlist(gene_sets)))

if (length(all_genes) == 0) {
  stop("No genes found in selected context files.")
}

mat <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

for (ctx in ordered_contexts) {
  mat[[ctx]] <- mat$gene %in% gene_sets[[ctx]]
}

message("Total unique context eGenes: ", nrow(mat))

# Safety check for colors
missing_colors <- setdiff(ordered_contexts, names(t_context_colors_grouped))
if (length(missing_colors) > 0) {
  warning(
    "Some contexts do not have colors and will be grey: ",
    paste(missing_colors, collapse = ", ")
  )
  
  fallback_cols <- rep("#D7D7D7", length(missing_colors))
  names(fallback_cols) <- missing_colors
  
  t_context_colors_grouped <- c(t_context_colors_grouped, fallback_cols)
}

# ============================================================
# Output context size table
# ============================================================

context_size_df <- data.frame(
  context = ordered_contexts,
  n_eGenes = sapply(ordered_contexts, function(x) sum(mat[[x]])),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(n_eGenes))

fwrite(
  context_size_df,
  paste0(out_prefix, "_context_sizes.tsv"),
  sep = "\t"
)

message("Context sizes written to: ", paste0(out_prefix, "_context_sizes.tsv"))

# ============================================================
# Output gene membership table
# ============================================================

membership_df <- mat %>%
  mutate(
    n_contexts = rowSums(across(all_of(ordered_contexts))),
    contexts = apply(
      mat[, ordered_contexts, drop = FALSE],
      1,
      function(z) paste(ordered_contexts[which(z)], collapse = ";")
    )
  ) %>%
  arrange(desc(n_contexts), gene)

fwrite(
  membership_df,
  paste0(out_prefix, "_gene_context_membership.tsv"),
  sep = "\t"
)

message("Gene membership table written to: ", paste0(out_prefix, "_gene_context_membership.tsv"))

# ============================================================
# Compute exclusive UpSet intersections
# ============================================================

membership_patterns <- mat %>%
  rowwise() %>%
  mutate(
    intersection = paste(
      ordered_contexts[c_across(all_of(ordered_contexts))],
      collapse = "|"
    ),
    n_contexts = sum(c_across(all_of(ordered_contexts)))
  ) %>%
  ungroup() %>%
  filter(n_contexts > 0)

intersection_df <- membership_patterns %>%
  count(intersection, n_contexts, name = "n_genes") %>%
  arrange(desc(n_genes), desc(n_contexts), intersection)

n_observed_intersections <- nrow(intersection_df)

if (show_all) {
  plot_intersections <- intersection_df
} else {
  plot_intersections <- intersection_df %>%
    slice_head(n = top_n_intersections)
}

plot_intersections <- plot_intersections %>%
  mutate(
    intersection_id = row_number(),
    intersection_label = paste0("I", intersection_id)
  )

message("Observed non-empty intersections: ", n_observed_intersections)
message("Intersections plotted: ", nrow(plot_intersections))

fwrite(
  intersection_df,
  paste0(out_prefix, "_all_observed_intersections.tsv"),
  sep = "\t"
)

fwrite(
  plot_intersections,
  paste0(out_prefix, "_plotted_intersections.tsv"),
  sep = "\t"
)

# ============================================================
# Prepare matrix plot data
# ============================================================

matrix_df <- plot_intersections %>%
  select(intersection_id, intersection) %>%
  separate_rows(intersection, sep = "\\|") %>%
  rename(context = intersection) %>%
  mutate(
    context = factor(context, levels = rev(ordered_contexts))
  )

all_matrix_grid <- expand.grid(
  intersection_id = plot_intersections$intersection_id,
  context = ordered_contexts,
  stringsAsFactors = FALSE
) %>%
  mutate(
    context = factor(context, levels = rev(ordered_contexts))
  ) %>%
  left_join(
    matrix_df %>% mutate(present = TRUE),
    by = c("intersection_id", "context")
  ) %>%
  mutate(present = ifelse(is.na(present), FALSE, present))

context_y_lookup <- data.frame(
  context = factor(ordered_contexts, levels = rev(ordered_contexts)),
  y = as.numeric(factor(ordered_contexts, levels = rev(ordered_contexts)))
)

segment_df <- matrix_df %>%
  left_join(context_y_lookup, by = "context") %>%
  group_by(intersection_id) %>%
  summarize(
    y_min = min(y),
    y_max = max(y),
    .groups = "drop"
  )

# ============================================================
# Plot size
# ============================================================

n_plot <- nrow(plot_intersections)

plot_width <- if (show_all) {
  max(16, min(80, 0.18 * n_plot + 7))
} else {
  max(8.5, 0.11 * n_plot + 5.5)
}

plot_height <- 8.2

if (show_all && n_plot > 250) {
  warning(
    "You are plotting ", n_plot,
    " intersections. The PDF will be very wide. This is useful for QC, but not ideal for a manuscript figure."
  )
}

# ============================================================
# Shared x scale for top bar and matrix
# ============================================================

shared_x_scale <- scale_x_continuous(
  limits = c(0.5, n_plot + 0.5),
  breaks = seq_len(n_plot),
  expand = expansion(mult = 0, add = 0)
)

# ============================================================
# Top bar: intersection size
# ============================================================

label_threshold <- ifelse(n_plot <= 40, 5, 10)

p_bar <- ggplot(plot_intersections, aes(x = intersection_id, y = n_genes)) +
  geom_col(width = 0.75, fill = t_all_color) +
  geom_text(
    data = plot_intersections %>% filter(n_genes >= label_threshold),
    aes(label = n_genes),
    size = 2.0,
    angle = 90,
    vjust = 0.5,
    hjust = -0.05,
    color = "black"
  ) +
  shared_x_scale +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(
    title = "T cell context-dependent eGene sharing",
    subtitle = paste0(
      "Exclusive intersections across ",
      length(ordered_contexts), " dynamic contexts"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_nature(base_size = 8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    # critical: remove y-axis so p_bar panel starts exactly
    # where the matrix panel starts
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.25),
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 8.5),
    plot.margin = margin(5.5, 5.5, 0, 0)
  )

# ============================================================
# Bottom matrix: intersection membership
# No y-axis labels here; labels are a separate panel
# ============================================================

p_matrix <- ggplot() +
  geom_point(
    data = all_matrix_grid,
    aes(x = intersection_id, y = context),
    size = 1.6,
    color = bg_dot_color
  ) +
  geom_segment(
    data = segment_df,
    aes(
      x = intersection_id,
      xend = intersection_id,
      y = y_min,
      yend = y_max
    ),
    linewidth = 0.4,
    color = t_all_color_dark
  ) +
  geom_point(
    data = matrix_df,
    aes(x = intersection_id, y = context),
    size = 2.5,
    color = t_all_color
  ) +
  shared_x_scale +
  labs(
    x = "Context intersection, ordered by number of eGenes",
    y = NULL,
    caption = paste0(
      "Total unique context eGenes = ",
      format(nrow(mat), big.mark = ","),
      ". Observed non-empty intersections = ",
      format(n_observed_intersections, big.mark = ","),
      ". Plotted intersections = ",
      format(nrow(plot_intersections), big.mark = ","),
      "."
    )
  ) +
  theme_nature(base_size = 8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.25),
    axis.line.x = element_blank(),
    plot.caption = element_text(size = 7),
    plot.margin = margin(0, 5.5, 5.5, 0)
  )

# ============================================================
# Left bar: set size per context
# No y-axis labels here; labels are in separate p_context_labels
# ============================================================

set_size_df <- context_size_df %>%
  mutate(
    context = factor(context, levels = rev(ordered_contexts)),
    group = t_context_group[as.character(context)]
  )

p_set_size <- ggplot(set_size_df, aes(x = n_eGenes, y = context)) +
  geom_col(aes(fill = group), width = 0.65) +
  scale_fill_manual(values = t_group_colors, drop = FALSE) +
  scale_x_reverse(expand = expansion(mult = c(0.05, 0.02))) +
  labs(
    x = "eGenes per context",
    y = NULL
  ) +
  theme_nature(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 8),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.25),
    legend.position = "none",
    plot.margin = margin(0, 0, 5.5, 5.5)
  )

# ============================================================
# Separate context label panel
# This prevents labels from shifting the matrix panel
# ============================================================

label_df <- data.frame(
  context = factor(ordered_contexts, levels = rev(ordered_contexts)),
  label = ordered_contexts,
  stringsAsFactors = FALSE
)

p_context_labels <- ggplot(label_df, aes(x = 1, y = context, label = label)) +
  geom_text(
    hjust = 0,
    size = 2.6,
    color = "black"
  ) +
  scale_x_continuous(
    limits = c(1, 2),
    expand = expansion(mult = 0, add = 0)
  ) +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = 8) +
  theme(
    plot.margin = margin(0, 0, 5.5, 0)
  )

# ============================================================
# Combine panels
# Three columns:
#   1. left set-size bars
#   2. context labels
#   3. top bars / matrix
# This forces p_bar and p_matrix to start at the same x position
# ============================================================

blank_plot <- ggplot() + theme_void()

bottom_row <- p_set_size + p_context_labels + p_matrix +
  plot_layout(widths = c(1.25, 0.75, 6))

top_row <- blank_plot + blank_plot + p_bar +
  plot_layout(widths = c(1.25, 0.75, 6))

upset_plot <- top_row / bottom_row +
  plot_layout(heights = c(2.3, 3.5))

# ============================================================
# Save UpSet plot
# ============================================================

pdf_file <- paste0(out_prefix, ".pdf")
png_file <- paste0(out_prefix, ".png")

ggsave(
  filename = pdf_file,
  plot = upset_plot,
  width = plot_width,
  height = plot_height,
  units = "in",
  device = pdf
)

ggsave(
  filename = png_file,
  plot = upset_plot,
  width = plot_width,
  height = plot_height,
  units = "in",
  dpi = 600
)

message("Saved PDF: ", pdf_file)
message("Saved PNG: ", png_file)

# ============================================================
# Companion context-size barplot
# ============================================================

bar_plot <- context_size_df %>%
  mutate(
    context = factor(context, levels = rev(context)),
    group = t_context_group[as.character(context)]
  ) %>%
  ggplot(aes(x = context, y = n_eGenes)) +
  geom_col(aes(fill = group), width = 0.7) +
  scale_fill_manual(values = t_group_colors, drop = FALSE) +
  coord_flip() +
  labs(
    title = "T cell context eGene counts",
    x = NULL,
    y = "Number of eGenes"
  ) +
  theme_nature(base_size = 8) +
  theme(
    plot.title = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 7),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.25),
    legend.position = "none"
  )

ggsave(
  filename = paste0(out_prefix, "_context_size_barplot.pdf"),
  plot = bar_plot,
  width = 4.8,
  height = 4.8,
  units = "in",
  device = pdf
)

ggsave(
  filename = paste0(out_prefix, "_context_size_barplot.png"),
  plot = bar_plot,
  width = 4.8,
  height = 4.8,
  units = "in",
  dpi = 600
)

message("Saved context-size barplot.")
message("Done.")
