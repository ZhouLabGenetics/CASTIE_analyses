#!/usr/bin/env python3
"""
02_liftover.py
--------------
Lifts over eQTL summary stats from hg37 to hg38 using pyliftover.
Reads the parsed TSV from Step 1, updates CHR/POS/SNP to hg38 coordinates,
drops unmapped SNPs, and writes a clean hg38 TSV.

Usage:
    python 02_liftover.py \
        --cell_type b_all \
        --context main \
        --config config.yaml \
        --outdir /path/to/output/b_all/lifted/

Inputs:
    {output_dir}/{cell_type}/parsed/{cell_type}_{context}_parsed.tsv.gz

Outputs:
    {outdir}/{cell_type}_{context}_hg38.tsv.gz
    {outdir}/{cell_type}_{context}_liftover_failed.tsv.gz
"""

import argparse
import logging
import os
import sys

import pandas as pd
import yaml
from pyliftover import LiftOver

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)

STANDARD_CHROMS = {str(i) for i in range(1, 23)}


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


# ---------------------------------------------------------------------------
# Liftover
# ---------------------------------------------------------------------------

def liftover_dataframe(df: pd.DataFrame, lo: "LiftOver") -> "tuple":
    """
    Lift over CHR:POS from hg37 to hg38.
    - pyliftover uses 0-based coords; our POS is 1-based -> subtract 1 before, add 1 after
    - Drops SNPs that:
        * fail to map
        * map to non-standard chromosomes (e.g. chrUn_*, chrM)
        * map to a different chromosome than the original (rare but happens)
    Returns two DataFrames: (lifted_ok, lifted_failed)
    """
    log.info(f"Lifting over {len(df):,} SNP-gene rows ...")

    chr_hg38     = []
    pos_hg38     = []
    ok_flags     = []
    fail_reasons = []

    for chrom, pos in zip(df["CHR"], df["POS"]):
        chrom_str = f"chr{chrom}"
        result = lo.convert_coordinate(chrom_str, int(pos) - 1)  # 0-based input

        if not result or len(result) == 0:
            chr_hg38.append(None)
            pos_hg38.append(None)
            ok_flags.append(False)
            fail_reasons.append("no_mapping")
            continue

        new_chrom     = result[0][0]                  # e.g. 'chr6'
        new_pos       = int(result[0][1]) + 1         # back to 1-based
        new_chrom_str = new_chrom.replace("chr", "")

        # Reject non-standard chromosomes
        if new_chrom_str not in STANDARD_CHROMS:
            chr_hg38.append(None)
            pos_hg38.append(None)
            ok_flags.append(False)
            fail_reasons.append(f"non_standard_chrom:{new_chrom}")
            continue

        # Reject if mapped to a different chromosome (rare liftover artifact)
        if new_chrom_str != str(chrom):
            chr_hg38.append(None)
            pos_hg38.append(None)
            ok_flags.append(False)
            fail_reasons.append(f"chrom_mismatch:{chrom}->{new_chrom_str}")
            continue

        chr_hg38.append(new_chrom_str)
        pos_hg38.append(new_pos)
        ok_flags.append(True)
        fail_reasons.append(None)

    df = df.copy()
    df["CHR_hg38"]    = chr_hg38
    df["POS_hg38"]    = pos_hg38
    df["liftover_ok"] = ok_flags
    df["fail_reason"] = fail_reasons

    # Split into ok and failed
    failed = df[~df["liftover_ok"]].copy()
    lifted = df[df["liftover_ok"]].copy()

    # Update CHR, POS, SNP columns in lifted df
    lifted["CHR"] = lifted["CHR_hg38"].astype(int)
    lifted["POS"] = lifted["POS_hg38"].astype(int)
    lifted["SNP"] = lifted["CHR"].astype(str) + ":" + lifted["POS"].astype(str)

    # Drop helper columns
    lifted = lifted.drop(columns=["CHR_hg38", "POS_hg38", "liftover_ok", "fail_reason"])
    failed = failed.drop(columns=["CHR_hg38", "POS_hg38", "liftover_ok"])

    return lifted, failed


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Liftover eQTL summary stats hg37 -> hg38")
    parser.add_argument("--cell_type", required=True, help="e.g. b_all")
    parser.add_argument("--context",   required=True, help="e.g. main | age")
    parser.add_argument("--config",    required=True, help="Path to config.yaml")
    parser.add_argument("--outdir",    required=True, help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    config = load_config(args.config)

    # ---- Input file (Step 1 output) ----
    parsed_dir = os.path.join(
        config["output_dir"],
        args.cell_type,
        "parsed"
    )
    in_file = os.path.join(parsed_dir, f"{args.cell_type}_{args.context}_parsed.tsv.gz")
    if not os.path.exists(in_file):
        log.error(f"Input file not found: {in_file}")
        sys.exit(1)

    # ---- Load chain file ----
    chain_file = config["reference"]["chain_file"]
    if not os.path.exists(chain_file):
        log.error(f"Chain file not found: {chain_file}")
        sys.exit(1)
    log.info(f"Loading chain file: {chain_file}")
    lo = LiftOver(chain_file)

    # ---- Load parsed eQTL data ----
    log.info(f"Loading: {in_file}")
    df = pd.read_csv(in_file, sep="\t", low_memory=False)
    log.info(f"Loaded {len(df):,} rows across {df['gene'].nunique():,} genes")

    # ---- Liftover ----
    lifted, failed = liftover_dataframe(df, lo)

    n_total  = len(df)
    n_lifted = len(lifted)
    n_failed = len(failed)
    pct_ok   = 100 * n_lifted / n_total if n_total > 0 else 0

    log.info("Liftover complete:")
    log.info(f"  Mapped:  {n_lifted:,} ({pct_ok:.1f}%)")
    log.info(f"  Failed:  {n_failed:,} ({100 - pct_ok:.1f}%)")

    if n_failed > 0:
        reasons = failed["fail_reason"].value_counts()
        for reason, count in reasons.items():
            log.info(f"    {reason}: {count:,}")

    # ---- Write outputs ----
    out_lifted = os.path.join(args.outdir, f"{args.cell_type}_{args.context}_hg38.tsv.gz")
    out_failed = os.path.join(args.outdir, f"{args.cell_type}_{args.context}_liftover_failed.tsv.gz")

    lifted.to_csv(out_lifted, sep="\t", index=False, compression="gzip")
    log.info(f"Written: {out_lifted}")

    if n_failed > 0:
        failed.to_csv(out_failed, sep="\t", index=False, compression="gzip")
        log.info(f"Written (failed): {out_failed}")

    # ---- Gene retention summary ----
    genes_all    = df["gene"].nunique()
    genes_lifted = lifted["gene"].nunique()
    if genes_all != genes_lifted:
        log.warning(
            f"{genes_all - genes_lifted} genes lost all SNPs after liftover "
            f"(check {out_failed})"
        )
    else:
        log.info(f"All {genes_lifted:,} genes retained after liftover")


if __name__ == "__main__":
    main()
