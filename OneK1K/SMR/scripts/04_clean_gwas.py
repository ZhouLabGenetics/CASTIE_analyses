#!/usr/bin/env python3
"""
04_clean_gwas_meta.py
---------------------
Clean FinnGen + pan-UKBB META-ANALYSIS GWAS files for SMR input.

For each meta-analysis file:
  1. Extract needed columns
  2. Build SNP ID as CHR:POS
  3. Build freq = coalesce(UKBB_af_alt, FINNGEN_af_alt)
       (UKBB AF if present, else FinnGen AF — keeps AF on the European
        reference scale for well-powered variants, falls back to FinnGen
        only for FinnGen-only variants)
  4. Use the meta-analysis effect statistics:
       all_inv_var_meta_beta / _sebeta / _p
  5. Drop rows with missing meta summary statistics or missing freq
  6. Keep only single-base A/C/G/T (biallelic SNP) alleles
  7. Write cleaned file in GCTA-COJO / SMR format:
       snp  A1  A2  freq  b  se  p  n

Allele convention:
  FinnGen harmonizes both cohorts and the meta beta to the ALT allele.
  => A1 (effect) = ALT, A2 (other) = REF, freq = freq(ALT). No flip needed.

Sample size (n):
  all_meta_N is the NUMBER OF STUDIES (1 or 2), NOT a sample size, so it is
  NOT used. If a manifest of per-cohort sample sizes is supplied (--manifest),
  per-variant n is computed from which cohorts contributed:
       n = (FinnGen contributed ? n_finngen : 0)
         + (UKBB    contributed ? n_ukbb    : 0)
  contribution is inferred from non-missing FINNGEN_beta / UKBB_beta.
  If no manifest is supplied, n is written as NA (SMR/HEIDI does not use n
  in its core test, so NA is safe; supply the manifest if a downstream step
  needs it).

Usage:
    python 04_clean_gwas_meta.py --gwas_file /path/TRAIT_meta_out.tsv.gz --config config.yaml
    python 04_clean_gwas_meta.py --all --config config.yaml [--manifest n_per_trait.tsv]
"""

import argparse
import logging
import os
import re
import sys
import glob

import pandas as pd
import yaml

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Columns read from the raw meta-analysis file
# ---------------------------------------------------------------------------
#   #CHR, POS, ALT, REF              -> position + alleles (A1=ALT, A2=REF)
#   FINNGEN_af_alt, UKBB_af_alt      -> coalesced into freq
#   FINNGEN_beta, UKBB_beta          -> only used to infer cohort contribution for n
#   all_inv_var_meta_beta            -> b
#   all_inv_var_meta_sebeta          -> se
#   all_inv_var_meta_p               -> p
# ---------------------------------------------------------------------------
RAW_COLS = [
    "#CHR",
    "POS",
    "ALT",
    "REF",
    "FINNGEN_af_alt",
    "UKBB_af_alt",
    "FINNGEN_beta",
    "UKBB_beta",
    "all_inv_var_meta_beta",
    "all_inv_var_meta_sebeta",
    "all_inv_var_meta_p",
]


def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def load_manifest(path: str) -> dict:
    """
    Optional per-trait sample sizes.
    Expects a TSV with a phenotype/trait column and FinnGen + UKBB N columns.
    Recognized name variants (case-insensitive):
       trait:    phenotype | trait | phenocode | name
       finngen:  n_finngen | fg_n | finngen_n
       ukbb:     n_ukbb | ukbb_n | ukb_n
    Returns {trait: (n_finngen, n_ukbb)}.
    """
    m = pd.read_csv(path, sep="\t")
    cols = {c.lower(): c for c in m.columns}

    def pick(options):
        for o in options:
            if o in cols:
                return cols[o]
        return None

    c_trait = pick(["phenotype", "trait", "phenocode", "name"])
    c_fg = pick(["n_finngen", "fg_n", "finngen_n"])
    c_ukb = pick(["n_ukbb", "ukbb_n", "ukb_n"])

    if not (c_trait and c_fg and c_ukb):
        log.warning(
            f"Manifest {path}: could not find trait/FinnGen-N/UKBB-N columns "
            f"(saw {list(m.columns)}); ignoring manifest."
        )
        return {}

    out = {}
    for _, row in m.iterrows():
        out[str(row[c_trait])] = (row[c_fg], row[c_ukb])
    log.info(f"Loaded sample sizes for {len(out)} traits from {path}")
    return out


def get_trait_name(fpath: str) -> str:
    """
    finngen_R12_Z21_PREVIOUS_SUICIDE_ATTEMPT_meta_out.tsv.gz
      -> Z21_PREVIOUS_SUICIDE_ATTEMPT
    """
    name = os.path.basename(fpath)
    name = re.sub(r"^finngen_R\d+_", "", name)             # strip release prefix
    name = re.sub(r"_meta_out(_filtered)?\.tsv(\.gz)?$", "", name)
    name = re.sub(r"\.tsv\.gz$", "", name)
    name = re.sub(r"\.tsv$", "", name)
    name = re.sub(r"\.gz$", "", name)
    return name


def clean_gwas(fpath: str, outdir: str, manifest: dict) -> bool:
    trait = get_trait_name(fpath)
    out_path = os.path.join(outdir, f"{trait}.ma")

    if os.path.exists(out_path):
        log.info(f"  {trait}: already exists, skipping")
        return True

    log.info(f"Processing: {trait}")

    try:
        df = pd.read_csv(fpath, sep="\t", usecols=RAW_COLS, low_memory=False)
    except Exception as e:
        log.error(f"  {trait}: failed to read — {e}")
        return False

    n_raw = len(df)

    # ---- freq = coalesce(UKBB_af_alt, FINNGEN_af_alt) ----
    df["freq"] = df["UKBB_af_alt"].combine_first(df["FINNGEN_af_alt"])

    # ---- per-variant n from cohort contribution (if manifest available) ----
    if trait in manifest:
        n_fg, n_ukb = manifest[trait]
        fg_contrib = df["FINNGEN_beta"].notna().astype(float)
        ukb_contrib = df["UKBB_beta"].notna().astype(float)
        df["n"] = fg_contrib * float(n_fg) + ukb_contrib * float(n_ukb)
        log.info(f"  {trait}: n from manifest (FinnGen={n_fg}, UKBB={n_ukb})")
    else:
        df["n"] = pd.NA
        log.info(f"  {trait}: no manifest entry; writing n as NA")

    # ---- Drop rows with missing meta stats or missing freq ----
    required_nonmissing = [
        "freq",
        "all_inv_var_meta_beta",
        "all_inv_var_meta_sebeta",
        "all_inv_var_meta_p",
    ]
    df = df.dropna(subset=required_nonmissing)
    n_dropped = n_raw - len(df)
    log.info(
        f"  {trait}: {n_raw:,} rows → dropped {n_dropped:,} with missing meta stats/freq → {len(df):,} retained"
    )
    if len(df) == 0:
        log.warning(f"  {trait}: no rows after NA filter — skipping")
        return False

    # ---- SNP ID = CHR:POS ----
    df["SNP"] = df["#CHR"].astype(str) + ":" + df["POS"].astype(str)

    # ---- Keep only single-nucleotide (biallelic SNP) alleles ----
    n_before = len(df)
    df["ALT"] = df["ALT"].astype(str)
    df["REF"] = df["REF"].astype(str)
    df = df[
        df["ALT"].str.match(r"^[ACGTacgt]$", na=False)
        & df["REF"].str.match(r"^[ACGTacgt]$", na=False)
    ]
    n_indels = n_before - len(df)
    if n_indels > 0:
        log.info(f"  {trait}: removed {n_indels:,} indels / non-SNP alleles")
    if len(df) == 0:
        log.warning(f"  {trait}: no SNP rows after allele filter — skipping")
        return False

    df["ALT"] = df["ALT"].str.upper()
    df["REF"] = df["REF"].str.upper()

    # ---- Drop duplicate SNPs (CHR:POS), keep first ----
    n_before = len(df)
    df = df.drop_duplicates(subset="SNP", keep="first")
    n_dup = n_before - len(df)
    if n_dup > 0:
        log.info(f"  {trait}: dropped {n_dup:,} duplicate SNPs")

    # ---- Build GCTA-COJO / SMR output: A1=ALT, A2=REF ----
    out = pd.DataFrame({
        "snp":  df["SNP"],
        "A1":   df["ALT"],
        "A2":   df["REF"],
        "freq": df["freq"],
        "b":    df["all_inv_var_meta_beta"],
        "se":   df["all_inv_var_meta_sebeta"],
        "p":    df["all_inv_var_meta_p"],
        "n":    df["n"],
    })

    # ---- Final numeric sanity filter (n excluded; may be NA by design) ----
    numeric_cols = ["freq", "b", "se", "p"]
    for col in numeric_cols:
        out[col] = pd.to_numeric(out[col], errors="coerce")
    n_before = len(out)
    out = out.dropna(subset=numeric_cols)
    out = out[
        (out["freq"] >= 0) & (out["freq"] <= 1)
        & (out["p"] >= 0) & (out["p"] <= 1)
        & (out["se"] > 0)
    ]
    n_bad = n_before - len(out)
    if n_bad > 0:
        log.info(f"  {trait}: dropped {n_bad:,} rows with invalid numeric values")
    if len(out) == 0:
        log.warning(f"  {trait}: no rows after numeric filter — skipping")
        return False

    out.to_csv(out_path, sep="\t", index=False, header=True, na_rep="NA")
    log.info(f"  Written: {out_path}")
    log.info(f"  Final rows: {len(out):,}")
    return True


def main():
    parser = argparse.ArgumentParser(description="Clean FinnGen+UKBB meta-analysis GWAS files for SMR")
    parser.add_argument("--gwas_file", help="Single meta-analysis file to clean")
    parser.add_argument("--all", action="store_true", help="Clean all files in config gwas.dir")
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--manifest", help="Optional TSV of per-trait FinnGen/UKBB sample sizes")
    args = parser.parse_args()

    if not args.gwas_file and not args.all:
        log.error("Specify either --gwas_file or --all")
        sys.exit(1)

    config = load_config(args.config)
    manifest = load_manifest(args.manifest) if args.manifest else {}

    outdir = "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/meta_cleaned/"
    os.makedirs(outdir, exist_ok=True)

    gwas_dir = config["gwas"]["dir"]

    if args.all:
        pattern = os.path.join(gwas_dir, config["gwas"]["file_pattern"])
        files = sorted(glob.glob(pattern))
        if not files:
            log.error(f"No files found matching: {pattern}")
            sys.exit(1)
        log.info(f"Found {len(files)} GWAS files to clean")
        log.info(f"Output directory: {outdir}")
        n_ok = n_failed = 0
        for f in files:
            if clean_gwas(f, outdir, manifest):
                n_ok += 1
            else:
                n_failed += 1
        log.info(f"Done: {n_ok} succeeded, {n_failed} failed")
    else:
        if not os.path.exists(args.gwas_file):
            log.error(f"File not found: {args.gwas_file}")
            sys.exit(1)
        ok = clean_gwas(args.gwas_file, outdir, manifest)
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()