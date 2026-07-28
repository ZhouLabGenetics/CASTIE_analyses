library(data.table)

# 1. Load your metadata
# Replace "your_metadata_file.tsv" with the actual path to the df shown above
df <- fread("your_metadata_file.tsv")

# 2. Define the contexts you are using for GxC (and main effects)
# Based on your data, these are the likely candidates
contexts_to_scale <- c("age", "sex", "pseudotime", "S.Score", "G2M.Score")

# 3. Apply Z-score normalization: (x - mean) / sd
# We use as.numeric to handle potential integer-to-double conversions
df[, (contexts_to_scale) := lapply(.SD, function(x) {
  return(as.numeric(scale(as.numeric(x))))
}), .SDcols = contexts_to_scale]

# 4. Global Scaling (Match CellRegMap/SAIGE-QTL Logic)
# In CellRegMap, the matrix is often divided by the square root of the number of contexts
# to keep the interaction variance stable regardless of how many contexts are added.
K <- length(contexts_to_scale)
df[, (contexts_to_scale) := lapply(.SD, function(x) x / sqrt(K)), .SDcols = contexts_to_scale]

# 5. Optional: Gaussianize (Match CellRegMap Quantile Gaussianization)
# If you want to strictly follow the CellRegMap paper, you can force normality:
# df[, (contexts_to_scale) := lapply(.SD, function(x) qnorm((rank(x) - 0.5) / length(x))), .SDcols = contexts_to_scale]

# 6. Verify the results
# All means should be very close to 0
print("Standardization Summary:")
print(summary(df[, ..contexts_to_scale]))

# 7. Save the normalized file for your SAIGE-QTL runs
fwrite(df, "metadata_standardized.tsv", sep = "\t")
