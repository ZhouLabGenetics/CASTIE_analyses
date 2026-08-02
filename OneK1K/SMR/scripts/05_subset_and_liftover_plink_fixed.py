#!/usr/bin/env python3
"""
05_subset_and_liftover_plink.py  [FIXED]
----------------------------------------
Fix: liftover_bim now carries SNP_orig (hg37 ID) through, and
make_clean_hg38_plink aligns by SNP_orig instead of fragile index alignment.

Steps:
  1. Build hg37 range file from gene location file
  2. Per chromosome: plink --extract range to subset hg37 PLINK
  3. Per chromosome: liftover subsetted bim hg37 -> hg38 using pyliftover
  4. Per chromosome: exclude unmapped variants, update SNP IDs to CHR:POS_hg38
  5. Merge all chromosomes into one PLINK file

Usage:
    python 05_subset_and_liftover_plink_fixed.py --config config.yaml
"""

import argparse
import logging
import os
import shutil
import subprocess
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


def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


# ---------------------------------------------------------------------------
# Step 1: Build hg37 range file from gene location file
# ---------------------------------------------------------------------------

def build_hg37_range_file(gene_loc_path: str, out_path: str, cis_wind_bp: int = 0) -> None:
    df = pd.read_csv(gene_loc_path, sep="\t", low_memory=False)
    df = df.drop_duplicates(subset="gene_name", keep="first")
    df = df[df["seqid"].astype(str).isin(STANDARD_CHROMS)]

    out = pd.DataFrame({
        "CHR":   df["seqid"].astype(int),
        "START": (df["start"].astype(int) - cis_wind_bp).clip(lower=1),
        "END":   (df["end"].astype(int) + cis_wind_bp),
        "GENE":  df["gene_name"],
    })
    out = out.sort_values(["CHR", "START"]).reset_index(drop=True)
    out.to_csv(out_path, sep="\t", index=False, header=False)
    log.info(f"Written hg37 range file: {out_path} ({len(out):,} genes)")


# ---------------------------------------------------------------------------
# Step 2: Subset hg37 PLINK per chromosome using --extract range
# ---------------------------------------------------------------------------

def plink_extract_range(plink_in: str, range_file: str, plink_out: str) -> bool:
    cmd = [
        "plink",
        "--bfile",   plink_in,
        "--extract", "range", range_file,
        "--make-bed",
        "--out",     plink_out,
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        log.error(f"PLINK extract failed:\n{r.stdout[-300:]}\n{r.stderr[-300:]}")
        return False
    if not os.path.exists(plink_out + ".bed"):
        log.warning(f"No output bed produced — no SNPs in regions?")
        return False
    n = sum(1 for _ in open(plink_out + ".bim"))
    log.info(f"  Extracted {n:,} SNPs")
    return True


# ---------------------------------------------------------------------------
# Step 3: Liftover subsetted bim hg37 -> hg38
# FIX: carry SNP_orig (hg37 ID) through so make_clean_hg38_plink
#      can align by ID instead of fragile index
# ---------------------------------------------------------------------------

def liftover_bim(bim_path: str, chrom: int, lo: "LiftOver") -> "tuple":
    """
    Read bim, liftover positions hg37->hg38.
    Returns (lifted_df, unmapped_orig_snp_ids)

    FIX vs original:
      - lifted_df now includes SNP_orig column (original hg37 SNP ID)
      - This allows make_clean_hg38_plink to map by ID, not by index
    """
    df = pd.read_csv(
        bim_path, sep="\t", header=None,
        names=["CHR", "SNP", "GD", "POS", "A1", "A2"],
        low_memory=False,
    )

    chrom_str = f"chr{chrom}"
    new_pos   = []
    ok_flags  = []

    for pos in df["POS"]:
        result = lo.convert_coordinate(chrom_str, int(pos) - 1)
        if not result:
            new_pos.append(None); ok_flags.append(False)
            continue
        nc  = result[0][0].replace("chr", "")
        np_ = int(result[0][1]) + 1
        if nc not in STANDARD_CHROMS or nc != str(chrom):
            new_pos.append(None); ok_flags.append(False)
        else:
            new_pos.append(np_); ok_flags.append(True)

    df["POS_hg38"] = new_pos
    df["ok"]       = ok_flags

    # Unmapped: original SNP IDs that failed liftover
    unmapped_orig = df[~df["ok"]]["SNP"].tolist()

    lifted = df[df["ok"]].copy()

    # Drop duplicate hg38 positions
    n_before = len(lifted)
    lifted_dedup = lifted.drop_duplicates(subset="POS_hg38", keep="first")
    dup_mask = ~lifted.index.isin(lifted_dedup.index)
    unmapped_orig += lifted[dup_mask]["SNP"].tolist()
    lifted = lifted_dedup.copy()
    n_dup = n_before - len(lifted)
    if n_dup > 0:
        log.info(f"  Dropped {n_dup:,} duplicate hg38 positions")

    # FIX: save original hg37 SNP ID BEFORE overwriting SNP column
    lifted["SNP_orig"] = lifted["SNP"].copy()

    # Update to hg38 positions and CHR:POS SNP IDs
    lifted["POS"] = lifted["POS_hg38"].astype(int)
    lifted["SNP"] = lifted["CHR"].astype(str) + ":" + lifted["POS"].astype(str)

    log.info(f"  Lifted: {len(lifted):,}, unmapped: {len(unmapped_orig):,}")

    # Return lifted bim with SNP_orig included
    return lifted[["CHR", "SNP", "GD", "POS", "A1", "A2", "SNP_orig"]], unmapped_orig


# ---------------------------------------------------------------------------
# Step 4: Exclude unmapped, write clean hg38 PLINK per chromosome
# FIX: align snp_to_hg38 by SNP_orig (ID-based) not by index
# ---------------------------------------------------------------------------

def make_clean_hg38_plink(
    subset_prefix: str,
    lifted_bim: pd.DataFrame,
    unmapped_orig_snps: list,
    out_prefix: str,
    chrom: int,
) -> bool:
    """
    FIX vs original:
      - snp_to_hg38 is built from lifted_bim["SNP_orig"] directly
      - No index alignment needed — robust to deduplication index gaps
    """
    # FIX: build map from original hg37 SNP ID -> hg38 POS using SNP_orig column
    # Original code used index alignment which breaks after drop_duplicates
    snp_to_hg38 = dict(zip(
        lifted_bim["SNP_orig"],    # FIX: was orig_bim.loc[lifted_bim.index, "SNP_orig"]
        lifted_bim["POS"].values,
    ))

    # Write unmapped original SNP ID list
    unmapped_path = out_prefix + "_unmapped_orig.txt"
    with open(unmapped_path, "w") as f:
        f.write("\n".join(unmapped_orig_snps))

    # Run plink --exclude to remove unmapped SNPs
    cmd = [
        "plink",
        "--bfile",   subset_prefix,
        "--exclude", unmapped_path,
        "--make-bed",
        "--out",     out_prefix,
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        log.error(f"PLINK exclude failed:\n{r.stdout[-300:]}\n{r.stderr[-300:]}")
        return False
    if not os.path.exists(out_prefix + ".bed"):
        log.error(f"No output bed for chr{chrom}")
        return False

    # Read plink output bim (hg37 positions still)
    out_bim = pd.read_csv(
        out_prefix + ".bim", sep="\t", header=None,
        names=["CHR", "SNP", "GD", "POS", "A1", "A2"],
        low_memory=False,
    )

    # FIX: map hg38 positions by SNP ID — robust alignment
    n_before = len(out_bim)
    out_bim["POS"] = out_bim["SNP"].map(snp_to_hg38)

    # Check how many SNPs failed to map (should be 0 after fix)
    n_unmapped = out_bim["POS"].isna().sum()
    if n_unmapped > 0:
        log.warning(f"  Chr{chrom}: {n_unmapped:,} SNPs failed ID mapping — dropping")
        out_bim = out_bim.dropna(subset=["POS"])

    out_bim["POS"] = out_bim["POS"].astype(int)
    # Update SNP ID to CHR:POS_hg38
    out_bim["SNP"] = out_bim["CHR"].astype(str) + ":" + out_bim["POS"].astype(str)
    out_bim.to_csv(out_prefix + ".bim", sep="\t", index=False, header=False)

    n_final = len(out_bim)
    log.info(f"  Chr{chrom}: {n_final:,} SNPs in final hg38 PLINK (was {n_before:,} before mapping)")
    return True


# ---------------------------------------------------------------------------
# Step 5: Merge all chromosomes
# ---------------------------------------------------------------------------

def merge_chromosomes(chr_prefixes: list, out_prefix: str, tmp_dir: str) -> bool:
    merge_list = os.path.join(tmp_dir, "merge_list.txt")
    with open(merge_list, "w") as f:
        for p in chr_prefixes[1:]:
            f.write(p + "\n")

    cmd = [
        "plink",
        "--bfile",      chr_prefixes[0],
        "--merge-list", merge_list,
        "--make-bed",
        "--out",        out_prefix,
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    if r.returncode != 0:
        log.error(f"Merge failed:\n{r.stderr[-500:]}")
        return False
    return os.path.exists(out_prefix + ".bed")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config",   required=True)
    parser.add_argument("--cis-wind", type=int, default=0,
                        help="Extra buffer around gene body in kb (default 0 = use gene start/end directly)")
    args = parser.parse_args()
    # Wire cis_wind_bp into build step
    args._cis_wind_bp = args.cis_wind * 1000

    config       = load_config(args.config)
    out_base     = config["output_dir"]
    plink_hg38   = os.path.join(out_base, "plink_hg38")
    tmp_dir      = os.path.join(plink_hg38, "tmp_chr")
    final_prefix = config["reference"]["plink_hg38_merged"]

    os.makedirs(plink_hg38, exist_ok=True)
    os.makedirs(tmp_dir,    exist_ok=True)

    # Skip if done
    if os.path.exists(final_prefix + ".bed"):
        log.info("Final merged PLINK already exists — skipping")
        log.info("Delete or rename the existing file to rerun")
        sys.exit(0)

    # ---- Step 1: Build hg37 range file ----
    cis_wind_bp   = args.cis_wind * 1000
    gene_loc_path = config["reference"]["gene_location_file"]
    range_file    = os.path.join(plink_hg38, f"gene_regions_hg37_cis{args.cis_wind}kb.txt")
    build_hg37_range_file(gene_loc_path, range_file, cis_wind_bp=cis_wind_bp)

    # ---- Load chain for liftover ----
    log.info("Loading chain file ...")
    lo = LiftOver(config["reference"]["chain_file"])

    # ---- Per chromosome ----
    chr_prefixes = []

    for chrom in range(1, 23):
        log.info(f"--- Chr{chrom} ---")

        plink_in = os.path.join(
            os.path.dirname(
                config["reference"]["plink_bim_pattern"].replace("{chrom}", str(chrom))
            ),
            f"full_genome_chr{chrom}"
        )
        subset_prefix = os.path.join(tmp_dir, f"chr{chrom}.subset")
        clean_prefix  = os.path.join(tmp_dir, f"chr{chrom}.hg38.clean")

        if not os.path.exists(plink_in + ".bed"):
            log.warning(f"  Chr{chrom}: hg37 PLINK not found at {plink_in} — skipping")
            continue

        # Step 2: Extract gene regions in hg37
        log.info(f"  Extracting gene regions ...")
        ok = plink_extract_range(plink_in, range_file, subset_prefix)
        if not ok:
            log.warning(f"  Chr{chrom}: no SNPs extracted — skipping")
            continue

        # Step 3: Liftover bim hg37 -> hg38
        log.info(f"  Lifting over bim hg37 -> hg38 ...")
        lifted_bim, unmapped = liftover_bim(subset_prefix + ".bim", chrom, lo)

        # Step 4: Write clean hg38 PLINK
        log.info(f"  Writing clean hg38 PLINK ...")
        ok = make_clean_hg38_plink(subset_prefix, lifted_bim, unmapped, clean_prefix, chrom)
        if not ok:
            log.warning(f"  Chr{chrom}: clean step failed — skipping")
            continue

        chr_prefixes.append(clean_prefix)

    if not chr_prefixes:
        log.error("No chromosomes processed successfully")
        sys.exit(1)

    # ---- Step 5: Merge ----
    log.info(f"Merging {len(chr_prefixes)} chromosomes ...")
    ok = merge_chromosomes(chr_prefixes, final_prefix, tmp_dir)
    if not ok:
        log.error("Merge failed")
        sys.exit(1)

    n_final = sum(1 for _ in open(final_prefix + ".bim"))
    log.info(f"Done! Final merged PLINK: {n_final:,} SNPs")
    log.info(f"Output: {final_prefix}.bed/bim/fam")

    # ---- Cleanup tmp ----
    shutil.rmtree(tmp_dir, ignore_errors=True)
    log.info("Cleaned up tmp files")


if __name__ == "__main__":
    main()
