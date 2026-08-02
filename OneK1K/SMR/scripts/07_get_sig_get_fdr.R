#!/usr/bin/env Rscript

library(data.table)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript combine_all_contexts_FDR.R <cell_type>")
}

cell_type <- args[1]

base_dir <- file.path(
  "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/finngen_ukb_meta_results",
  cell_type,
  "smr_results"
)

out_combined <- file.path(
  base_dir,
  paste0(cell_type, "_combined_all_contexts_with_FDR.tsv")
)

out_sig_fdr <- file.path(
  base_dir,
  paste0(cell_type, "_SMR_significant_results_all_contexts_FDR.tsv")
)

out_sig_bonf <- file.path(
  base_dir,
  paste0(cell_type, "_SMR_significant_results_all_contexts_Bonferroni.tsv")
)

summary_out <- file.path(
  base_dir,
  paste0(cell_type, "_SMR_significance_summary_by_context_gwas.tsv")
)

if (!dir.exists(base_dir)) {
  stop("Directory does not exist: ", base_dir)
}

context_dirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)

if (length(context_dirs) == 0) {
  stop("No context directories found under: ", base_dir)
}

dt_list <- list()

for (dir in context_dirs) {
  
  context <- basename(dir)
  smr_files <- list.files(dir, pattern = "\\.smr$", full.names = TRUE)
  
  if (length(smr_files) == 0) {
    message("Skipping ", context, ": no .smr files found")
    next
  }
  
  message("Reading context: ", context)
  message("Number of .smr files: ", length(smr_files))
  
  tmp_list <- lapply(smr_files, function(f) {
    x <- fread(f)
    x[, gwas := sub("\\.smr$", "", basename(f))]
    x[, context := context]
    x[, cell_type := cell_type]
    x
  })
  
  dt_list[[context]] <- rbindlist(tmp_list, fill = TRUE)
}

if (length(dt_list) == 0) {
  stop("No .smr files found in any context directory under: ", base_dir)
}

df_all <- rbindlist(dt_list, fill = TRUE)

# ------------------------------------------------------------
# Add FDR and Bonferroni columns
# ------------------------------------------------------------

# Keep rows with missing p_SMR in df_all, but q_SMR will stay NA
df_all[, q_SMR := NA_real_]

# FDR correction per context per GWAS
df_all[!is.na(p_SMR), q_SMR := p.adjust(p_SMR, method = "BH"), by = .(context, gwas)]

# Bonferroni threshold per context
df_all[, n_egenes_context := uniqueN(Gene), by = context]
df_all[, smr_bonf_threshold := 0.05 / n_egenes_context]

# Significance flags
df_all[, sig_fdr_0.05 := q_SMR <= 0.05]
df_all[, sig_bonf := p_SMR <= smr_bonf_threshold]

# ------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------

# Full combined table with FDR / Bonferroni columns
fwrite(df_all, out_combined, sep = "\t")

# FDR significant results
sig_fdr <- df_all[sig_fdr_0.05 == TRUE]
fwrite(sig_fdr, out_sig_fdr, sep = "\t")

# Bonferroni significant results
sig_bonf <- df_all[sig_bonf == TRUE]
fwrite(sig_bonf, out_sig_bonf, sep = "\t")

# Summary table
summary_dt <- df_all[, .(
  n_rows = .N,
  n_genes = uniqueN(Gene),
  n_fdr_sig = sum(sig_fdr_0.05, na.rm = TRUE),
  n_bonf_sig = sum(sig_bonf, na.rm = TRUE)
), by = .(context, gwas)]

fwrite(summary_dt, summary_out, sep = "\t")

# ------------------------------------------------------------
# Messages
# ------------------------------------------------------------

message("============================================================")
message("Cell type: ", cell_type)
message("Base directory: ", base_dir)
message("")
message("Written combined all-context file with FDR / Bonferroni columns:")
message("  ", out_combined)
message("")
message("Written FDR significant results:")
message("  ", out_sig_fdr)
message("")
message("Written Bonferroni significant results:")
message("  ", out_sig_bonf)
message("")
message("Written summary table:")
message("  ", summary_out)
message("")
message("Total rows: ", nrow(df_all))
message("FDR significant rows: ", nrow(sig_fdr))
message("Bonferroni significant rows: ", nrow(sig_bonf))
message("============================================================")
