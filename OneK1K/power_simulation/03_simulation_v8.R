#!/usr/bin/env Rscript
# ======================================================================
# 03_simulation_v8_merged.R
#
# SAIGE-QTL Dynamic / CellRegMap-style Poisson simulation with:
#   log(mu) = offset + eta_base + eta_model
#
#   eta_model = X*alpha + C*alphaC + G*betaG + G ⊙ (C*betaGxC) + b + u
#
# Random effects:
#   b ~ N(0, tau1 * ZZ^T)                 (donor intercept)
#   u ~ N(0, tau2 * (ZZ^T ⊙ CC^T))        (donor-blocked context latent effect)
#       simulated via donor-specific latent vectors U_d:
#         u_i = C_i^T U_{d(i)}, U_d ~ N(0, tau2 I)
#
# Effect-size control (moment-matching on eta scale):
#   sigmaG2 = total genetic variance in (mainG + gxC) on eta scale
#   rho     = fraction allocated to gxC
#   target Var(mainG) = sigmaG2*(1-rho)
#   target Var(gxC)   = sigmaG2*rho
#
# Context scaling:
#   C_mat <- scale(C) / sqrt(K)  (keeps scale comparable as K changes)
#
# Baseline modes (eta_base):
#   1) fitted (DEFAULT, RECOMMENDED):
#        Fit null Poisson GLM per gene: glm(y_obs ~ C_mat + offset, family=poisson)
#        eta_base = predicted linear predictor (minus offset, added back later)
#        Rates estimated from shared params — never zero. Includes real context
#        main effects + library size. No need to specify alphaC.
#   2) intercept_offset:
#        lib = exp(offset)
#        rate_g = sum(y_obs)/sum(lib)
#        eta_base = log(rate_g + eps) replicated across cells
#   3) logobs:
#        eta_base = log(y_obs + eps) - offset   (then added back by +offset)
#        => effectively per-cell log(y_obs+eps) baseline (can have dead zeros)
#   4) fixed_intercept (debug):
#        eta_base = constant for all cells (estimated from nonzero y_obs)
#
# Outputs:
#   out_root/rho_<rho>/rep_<rep>/rho_<rho>_final.tsv   (sim data merged w meta)
#   out_root/rho_<rho>/rep_<rep>/truth.tsv             (truth mapping & params)
#   out_root/rho_<rho>/rep_<rep>/diagnostics.tsv       (sanity metrics)
# ======================================================================

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
getArg <- function(k, default = NULL) {
  hit <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", k, "="), "", hit[1]) else default
}

# ---------------------------
# Required inputs
# ---------------------------
pheno_path   <- getArg("pheno")
genes_path   <- getArg("genes")
truth_path   <- getArg("truth")
geno_raw     <- getArg("geno_raw")
contexts_str <- getArg("contexts")
rep          <- suppressWarnings(as.integer(getArg("rep", NA)))

# ---------------------------
# Optional inputs / flags
# ---------------------------
x_covars_str <- getArg("x_covars", "")  # comma-separated

offset_col <- getArg("offset_col", "log_cell_read_counts")

baseline_mode <- getArg("baseline_mode", "fitted")
baseline_mode <- tolower(trimws(baseline_mode))
if (!(baseline_mode %in% c("fitted","intercept_offset","logobs","fixed_intercept"))) {
  stop("--baseline_mode must be one of: fitted, intercept_offset, logobs, fixed_intercept")
}

# fixed effects (optional; default 0 injection)
alphaC_val <- suppressWarnings(as.numeric(getArg("alphaC_val", "0.0")))
alphaC_vec_str <- getArg("alphaC_vec", NULL)

alphaX_val <- suppressWarnings(as.numeric(getArg("alphaX_val", "0.0")))
alphaX_vec_str <- getArg("alphaX_vec", NULL)

# effect-size knobs
sigmaG2 <- suppressWarnings(as.numeric(getArg("sigmaG2", "0.0")))
rho     <- suppressWarnings(as.numeric(getArg("rho", "1.0")))

# random effects
tau1 <- suppressWarnings(as.numeric(getArg("tau1", "0.0")))
tau2 <- suppressWarnings(as.numeric(getArg("tau2", "0.0")))

# safety
eps     <- suppressWarnings(as.numeric(getArg("eps", "1e-3")))
eta_cap <- suppressWarnings(as.numeric(getArg("eta_cap", "12")))

# output
out_root <- getArg("out_root", "sim_results_v8")

# meta merge
meta_path <- getArg("meta_path", "power/B_all_meta.tsv")

# ---------------------------
# Validate args
# ---------------------------
if (any(is.null(c(pheno_path, genes_path, truth_path, geno_raw, contexts_str))) || is.na(rep)) {
  stop("Missing required args. Need --pheno --genes --truth --geno_raw --contexts --rep")
}
if (!is.finite(eps) || eps <= 0) stop("--eps must be > 0")
if (!is.finite(eta_cap) || eta_cap <= 0) stop("--eta_cap must be > 0")
if (!is.finite(sigmaG2) || sigmaG2 < 0) stop("--sigmaG2 must be >= 0")
if (!is.finite(rho) || rho < 0 || rho > 1) stop("--rho must be in [0,1]")
if (!is.finite(tau1) || tau1 < 0) stop("--tau1 must be >= 0")
if (!is.finite(tau2) || tau2 < 0) stop("--tau2 must be >= 0")
if (!is.finite(alphaC_val) || !is.finite(alphaX_val)) stop("--alphaC_val/--alphaX_val must be numeric")

set.seed(10000 + rep)

# ---------------------------
# Load inputs
# ---------------------------
genes <- fread(genes_path, header = FALSE)[[1]]
truth <- fread(truth_path)

dt    <- fread(pheno_path)
graw  <- fread(geno_raw, header = TRUE, fill = TRUE)  # PLINK .raw whitespace

# SNP columns in geno_raw
snp_cols <- setdiff(names(graw), c("FID","IID","PAT","MAT","SEX","PHENOTYPE"))

# Map "CHR:BP" -> actual geno_raw column name, e.g. "1:5267970_A"
clean_snp_names <- sub("_[ACGT]+$", "", snp_cols)  # drop allele suffix
mapping_table <- setNames(snp_cols, clean_snp_names)


# required columns in pheno
for (coln in c("barcode","individual")) {
  if (!(coln %in% names(dt))) stop(paste("pheno missing required column:", coln))
}
if (!(offset_col %in% names(dt))) stop(paste("pheno missing offset column:", offset_col))

# clean IDs
dt[, individual := trimws(as.character(individual))]
if (!("IID" %in% names(graw))) stop("geno_raw must contain column IID")
graw[, IID := trimws(as.character(IID))]

# intersect donors
common_donors <- intersect(dt$individual, graw$IID)
if (length(common_donors) == 0) stop("No overlapping donors between pheno and geno_raw.")
dt <- dt[individual %in% common_donors]
setkey(graw, IID)

# offset (log library size)
offset_vec <- as.numeric(dt[[offset_col]])
if (any(!is.finite(offset_vec))) stop(paste0("offset_col has non-finite values: ", offset_col))

# ---------------------------
# Contexts matrix C
# ---------------------------
contexts <- trimws(strsplit(contexts_str, ",")[[1]])
if (length(contexts) < 1) stop("Need >=1 context in --contexts")
missing_ctx <- setdiff(contexts, names(dt))
if (length(missing_ctx) > 0) stop(paste("Missing context columns:", paste(missing_ctx, collapse=", ")))

C_mat <- as.matrix(dt[, ..contexts])
C_mat <- scale(C_mat)
K <- ncol(C_mat)
C_mat <- C_mat / sqrt(K)

# fixed context effects
if (!is.null(alphaC_vec_str) && nzchar(alphaC_vec_str)) {
  alphaC <- as.numeric(trimws(strsplit(alphaC_vec_str, ",")[[1]]))
  if (anyNA(alphaC)) stop("--alphaC_vec contains non-numeric values")
  if (length(alphaC) != K) stop("alphaC_vec length must equal #contexts")
} else {
  alphaC <- rep(alphaC_val, K)
}
C_fix <- as.numeric(C_mat %*% alphaC)

# ---------------------------
# X covariates
# ---------------------------
X_fix <- rep(0, nrow(dt))
alphaX <- NULL
x_covars_str <- trimws(x_covars_str)
if (nzchar(x_covars_str)) {
  x_covars <- trimws(strsplit(x_covars_str, ",")[[1]])
  missing_x <- setdiff(x_covars, names(dt))
  if (length(missing_x) > 0) stop(paste("Missing X covariates:", paste(missing_x, collapse=", ")))

  X_mat <- as.matrix(dt[, ..x_covars])
  X_mat <- scale(X_mat)
  P <- ncol(X_mat)

  if (!is.null(alphaX_vec_str) && nzchar(alphaX_vec_str)) {
    alphaX <- as.numeric(trimws(strsplit(alphaX_vec_str, ",")[[1]]))
    if (anyNA(alphaX)) stop("--alphaX_vec contains non-numeric values")
    if (length(alphaX) != P) stop("alphaX_vec length must equal #x_covars")
  } else {
    alphaX <- rep(alphaX_val, P)
  }
  X_fix <- as.numeric(X_mat %*% alphaX)
}

# ---------------------------
# Donor structure and random effects
# ---------------------------
donor_id <- dt$individual
n_cells <- nrow(dt)
donors <- unique(donor_id)
donor_index <- match(donor_id, donors)
n_donors <- length(donors)

# b: donor random intercept
b_cell <- rep(0, n_cells)
if (tau1 > 0) {
  b_donor <- rnorm(n_donors, 0, sqrt(tau1))
  b_cell <- b_donor[donor_index]
}

# u: donor-blocked context latent effect
u_cell <- rep(0, n_cells)
if (tau2 > 0) {
  U_donor <- matrix(rnorm(n_donors * K), nrow=n_donors, ncol=K) * sqrt(tau2)
  u_cell <- rowSums(C_mat * U_donor[donor_index, , drop=FALSE])
}

# ---------------------------
# SNP mapping to geno_raw
# ---------------------------
snp_cols <- setdiff(names(graw), c("FID","IID","PAT","MAT","SEX","PHENOTYPE"))
truth <- truth[gene %in% genes]
truth[, snp_col := ifelse(snp %in% snp_cols, snp, mapping_table[snp])]
truth[is.na(snp_col) | !(snp_col %in% names(graw)), snp_col := NA_character_]

# ---------------------------
# Output container
# ---------------------------
out_dt <- data.table(barcode = dt$barcode, individual = donor_id)

# diagnostics (gene-level)
diag_dt <- data.table()

# ---------------------------
# Pre-loop diagnostics: why genes might be dropped
# ---------------------------
n_total   <- length(genes)
n_in_pheno <- sum(genes %in% names(dt))
n_in_truth <- sum(genes %in% truth$gene)
n_has_snp  <- sum(!is.na(truth[gene %in% genes]$snp_col))

cat("=== Gene filtering diagnostics ===\n")
cat("  Total genes in list:       ", n_total, "\n")
cat("  Found in pheno columns:    ", n_in_pheno, "\n")
cat("  Found in truth table:      ", n_in_truth, "\n")
cat("  Have valid SNP in geno_raw:", n_has_snp, "\n")

# Show first few gene names vs pheno column names if mismatch
if (n_in_pheno == 0 && n_total > 0) {
  cat("  ** First 5 genes:        ", head(genes, 5), "\n")
  gene_like_cols <- grep("^ENSG|^ENS", names(dt), value = TRUE)
  cat("  ** First 5 gene-like pheno cols: ", head(gene_like_cols, 5), "\n")
  cat("  ** First 5 pheno cols:   ", head(names(dt), 10), "\n")
}
if (n_in_pheno > 0 && n_in_truth == 0) {
  cat("  ** First 5 genes:        ", head(genes, 5), "\n")
  cat("  ** First 5 truth$gene:   ", head(truth$gene, 5), "\n")
}
if (n_in_truth > 0 && n_has_snp == 0) {
  cat("  ** First 5 truth SNPs:   ", head(truth[gene %in% genes]$snp, 5), "\n")
  cat("  ** First 5 geno_raw SNP cols: ", head(snp_cols, 5), "\n")
}
cat("==================================\n")

# ---------------------------
# Main simulation loop
# ---------------------------
for (g in genes) {
  if (!(g %in% names(dt))) next

  row_info <- truth[gene == g]
  if (nrow(row_info) == 0) next
  snp_col <- row_info$snp_col[1]
  if (is.na(snp_col)) next

  # donor genotype -> cell genotype
  gi <- graw[J(donors), ..snp_col][[1]]
  gi <- as.numeric(gi)
  if (anyNA(gi)) {
    m_val <- mean(gi, na.rm=TRUE)
    gi[is.na(gi)] <- if (is.finite(m_val)) m_val else 0
  }
  g_cell <- gi[donor_index]

  # observed baseline counts (for baseline calibration only)
  y_obs <- as.numeric(dt[[g]])

  # ---- baseline eta_base ----
  if (baseline_mode == "fitted") {
    # RECOMMENDED: fit null Poisson GLM on real data, use predicted rates.
    # Includes real context main effects + library size — no dead zeros.
    # Like CellRegMap's adata.X baseline but rates from shared parameters.
    fit <- tryCatch(
      glm(y_obs ~ C_mat + offset(offset_vec), family = poisson(link = "log")),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      # predict(type="link") = X*beta + offset; subtract offset (added back later)
      eta_base <- as.numeric(predict(fit, type = "link")) - offset_vec
    } else {
      # Fallback to intercept_offset if GLM fails (e.g., all zeros)
      lib <- exp(offset_vec)
      rate_g <- sum(y_obs) / sum(lib)
      eta_base <- rep(log(rate_g + eps), n_cells)
    }
  } else if (baseline_mode == "intercept_offset") {
    # Correct baseline for Poisson + offset: gene intercept on rate-per-read scale
    lib <- exp(offset_vec)
    rate_g <- sum(y_obs) / sum(lib)
    mu_gene <- log(rate_g + eps)
    eta_base <- rep(mu_gene, n_cells)
  } else if (baseline_mode == "logobs") {
    # per-cell baseline (can have dead zeros)
    eta_base <- log(y_obs + eps) - offset_vec
  } else { # fixed_intercept (debug)
    nz <- y_obs[y_obs > 0]
    if (length(nz) == 0) {
      mu_gene <- log(eps)
    } else {
      mu_gene <- mean(log(nz + 1))
    }
    eta_base <- rep(mu_gene, n_cells)
  }

  # ---- genetic terms with moment matching ----
  mainG <- rep(0, n_cells)
  gxC   <- rep(0, n_cells)

  var_mainG_actual <- 0
  var_gxC_actual   <- 0

  if (sigmaG2 > 0) {
    # persistent component
    if (rho < 1) {
      zG <- rnorm(1)
      mainG_raw <- g_cell * zG
      vG <- var(mainG_raw)
      if (is.finite(vG) && vG > 0) {
        mainG <- mainG_raw * sqrt(sigmaG2 * (1 - rho) / vG)
      }
      var_mainG_actual <- var(mainG)
    }

    # interaction component
    if (rho > 0) {
      z <- rnorm(K)
      z <- z / sqrt(sum(z^2))
      c_raw <- as.numeric(C_mat %*% z)
      gxC_raw <- g_cell * c_raw
      vI <- var(gxC_raw)
      if (is.finite(vI) && vI > 0) {
        gxC <- gxC_raw * sqrt(sigmaG2 * rho / vI)
      }
      var_gxC_actual <- var(gxC)
    }
  }

  # ---- eta_model ----
  eta_model <- X_fix + C_fix + mainG + gxC + b_cell + u_cell

  # final log mean
  eta <- offset_vec + eta_base + eta_model

  lam <- exp(pmin(eta, eta_cap))
  y_sim <- rpois(n_cells, lam)
  out_dt[[g]] <- as.integer(y_sim)

  # diagnostics (first N genes only to keep small)
  if (nrow(diag_dt) < 200) {
    diag_dt <- rbind(diag_dt, data.table(
      gene=g, snp=snp_col,
      baseline_mode=baseline_mode,
      sigmaG2=sigmaG2, rho=rho,
      tau1=tau1, tau2=tau2,
      K=K,
      eta_base_mean=mean(eta_base),
      eta_base_sd=sd(eta_base),
      var_mainG_actual=var_mainG_actual,
      var_gxC_actual=var_gxC_actual,
      eta_mean=mean(eta),
      eta_sd=sd(eta),
      eta_p99=as.numeric(quantile(eta, 0.99)),
      lam_p99=as.numeric(quantile(lam, 0.99)),
      y_sim_zeros=mean(y_sim == 0)
    ))
  }
}

# ---------------------------
# Output directory: out_root/rho/rep
# ---------------------------
out_dir <- file.path(out_root,
                     paste0("rho_", rho),
                     paste0("rep_", sprintf("%04d", rep)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# Merge with meta and write FINAL TSV (NOT gz)
# ---------------------------
if (!file.exists(meta_path)) stop(paste("meta_path not found:", meta_path))
meta_dt <- fread(meta_path, sep = "\t", header = TRUE)
if (!("barcode" %in% names(meta_dt))) stop("meta file must contain column: barcode")

final_dt <- merge(out_dt, meta_dt, by = "barcode", all.x = TRUE)

final_path <- file.path(out_dir, paste0("rho_", rho, "_final.tsv"))
fwrite(final_dt, final_path, sep = "\t")

# write truth + diagnostics
truth_out <- truth[, .(gene, snp, snp_col,
                       sigmaG2, rho,
                       baseline_mode,
                       offset_col,
                       x_covars = x_covars_str,
                       alphaC = paste(alphaC, collapse=","),
                       alphaX = if (!is.null(alphaX)) paste(alphaX, collapse=",") else as.character(alphaX_val),
                       tau1, tau2, eps, eta_cap, rep)]
fwrite(truth_out, file.path(out_dir, "truth.tsv"), sep = "\t")
if (nrow(diag_dt)) fwrite(diag_dt, file.path(out_dir, "diagnostics.tsv"), sep = "\t")

cat("Done.\n",
    "Wrote final TSV: ", final_path, "\n",
    "Out dir: ", out_dir, "\n",
    "Genes written: ", (ncol(out_dt) - 2), "\n",
    "Baseline mode: ", baseline_mode, "\n",
    "rho: ", rho, " sigmaG2: ", sigmaG2, "\n",
    sep = "")
