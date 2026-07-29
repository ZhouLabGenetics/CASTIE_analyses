#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

opt_list <- list(
  make_option(c("--meta"), type="character", help="cell-level metadata TSV"),
  make_option(c("--group"), type="character", help="grouping column"),
  make_option(c("--out"), type="character", help="output TSV"),
  make_option(c("--mean"), type="character", default="", help="mean covariates"),
  make_option(c("--first"), type="character", default="", help="first covariates"),
  make_option(c("--const1"), action="store_true", default=FALSE, help="add const1"),
  make_option(c("--bed"), type="character", help="Path to phenotype BED file to match sample order")
)

opt <- parse_args(OptionParser(option_list=opt_list))

# 1. Get the target order from the BED file
if(is.null(opt$bed)) stop("Please provide --bed to align sample order.")
# Read only the header of the BED file
bed_header <- names(fread(opt$bed, nrows = 0))
# Phenotype BED samples start at column 5 (after #chr, start, end, gid)
bed_samples <- bed_header[5:length(bed_header)]

# 2. Load and Process Metadata
dt <- fread(opt$meta)
mean_covs  <- if (nchar(opt$mean)  > 0) trimws(strsplit(opt$mean,  ",")[[1]]) else character()
first_covs <- if (nchar(opt$first) > 0) trimws(strsplit(opt$first, ",")[[1]]) else character()

res_list <- list()
# Calculate Means
for (cv in mean_covs) {
  dt[[cv]] <- as.numeric(as.character(dt[[cv]]))
  tmp <- dt[, .(val = mean(get(cv), na.rm=TRUE)), by = eval(opt$group)]
  setnames(tmp, "val", cv)
  res_list[[cv]] <- tmp
}
# Calculate Firsts
for (cv in first_covs) {
  tmp <- dt[, .(val = get(cv)[!is.na(get(cv)) & get(cv) != ""][1]), by = eval(opt$group)]
  if(!is.numeric(tmp$val)) tmp[, val := as.numeric(as.factor(val))]
  setnames(tmp, "val", cv)
  res_list[[cv]] <- tmp
}

# 3. Merge
out_dt <- data.table(ID = unique(dt[[opt$group]]))
for (item in res_list) {
  out_dt <- merge(out_dt, item, by.x="ID", by.y=opt$group, all.x=TRUE)
}
if (isTRUE(opt$const1)) out_dt[, const1 := 1.0]

# 4. STRICT ALIGNMENT: Reorder and Filter rows to match BED columns
# Filter out any metadata samples not in the BED, and sort by BED order
out_dt <- out_dt[match(bed_samples, ID)]

# Check for missing samples
if (any(is.na(out_dt$ID))) {
  missing <- bed_samples[which(is.na(out_dt$ID))]
  stop(paste("Samples found in BED but missing in metadata:", head(missing, 5)))
}

# 5. Transpose and Write
# make.names ensures the column headers are the sample IDs in bed_samples order
final_mat <- transpose(out_dt, make.names = "ID", keep.names = "covariate")

# Final check for NAs (common if mean couldn't be calculated)
final_mat[is.na(final_mat)] <- 0

fwrite(final_mat, file=opt$out, sep="\t", quote=FALSE, col.names=TRUE)
cat("Success! Covariates aligned to BED sample order.\n")