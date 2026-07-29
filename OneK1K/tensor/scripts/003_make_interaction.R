#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

opt_list <- list(
  make_option(c("--meta"), type="character", help="cell-level metadata TSV/TSV.GZ"),
  make_option(c("--group"), type="character", help="grouping column (e.g., individual)"),
  make_option(c("--out"), type="character", help="output TSV"),
  make_option(c("--bed"), type="character", help="Phenotype BED file to match sample order (REQUIRED)"),
  make_option(c("--mean"), type="character", default="", help="variables to mean (pseudotime)"),
  make_option(c("--first"), type="character", default="", help="variables to take first (sex/batch)"),
  make_option(c("--interaction"), type="character", default="", help="vars to include in interaction file")
)

opt <- parse_args(OptionParser(option_list=opt_list))

# 1. Get Sample Order from BED
if(is.null(opt$bed)) stop("You must provide --bed to align sample IDs.")
bed_header <- names(fread(opt$bed, nrows = 0))
# Samples start at column 5 in a standard BED
bed_samples <- bed_header[5:length(bed_header)]

# 2. Load Metadata
dt <- fread(opt$meta)

# Parse lists
parse_list <- function(x) {
  if (is.null(x) || nchar(x) == 0) return(character())
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

mean_vars <- parse_list(opt$mean)
first_vars <- parse_list(opt$first)
inter_vars <- parse_list(opt$interaction)

# If --interaction is empty, use mean/first vars as default
if (length(inter_vars) == 0) inter_vars <- unique(c(mean_vars, first_vars))

# 3. Create the ordered base table
out_dt <- data.table(group = bed_samples)

# 4. Process Mean Variables
for (v in mean_vars) {
  tmp <- dt[, .(val = mean(as.numeric(get(v)), na.rm = TRUE)), by = eval(opt$group)]
  out_dt[tmp, (v) := i.val, on = c(group = opt$group)]
}

# 5. Process First Variables
for (v in first_vars) {
  tmp <- dt[, .(val = get(v)[!is.na(get(v)) & get(v) != ""][1]), by = eval(opt$group)]
  # Convert to numeric (TensorQTL interaction terms must be numeric)
  if(!is.numeric(tmp$val)) tmp[, val := as.numeric(as.factor(val))]
  out_dt[tmp, (v) := i.val, on = c(group = opt$group)]
}

# 6. Final Formatting for Interaction File
# TensorQTL interaction file: 
# Rows = Samples (Order must match BED)
# Cols = Interaction variables (e.g., pseudotime)
# The first column is usually the ID/Index

# Filter out any samples in BED that weren't in Metadata (fill with 0 or NA)
if (any(is.na(out_dt))) {
  warning("Some samples in BED were missing in metadata. Filling with 0.")
  out_dt[is.na(out_dt)] <- 0
}

# Keep only the interaction variables requested
final_cols <- c("group", inter_vars)
out_dt <- out_dt[, ..final_cols]

# IMPORTANT: For the interaction file, TensorQTL expects the IDs as the INDEX.
# In the text file, this just means the first column.
fwrite(out_dt, file = opt$out, sep = "\t", quote = FALSE, na = "0", col.names = TRUE)

cat(sprintf("Interaction file created with %d samples and %d variables.\n", nrow(out_dt), length(inter_vars)))
