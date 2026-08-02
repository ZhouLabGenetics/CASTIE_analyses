#!/usr/bin/env python3
"""
03_make_besd.py
---------------
For a given cell type + context, reads the hg38 TSV from Step 2,
writes per-gene .esd files + one .flist file, then runs
`smr --eqtl-flist --make-besd` to produce ONE merged BESD containing
all eGenes for this cell type × context.

Follows the same approach as your original 003get_BESD.R script.

Usage:
    python 03_make_besd.py \
        --cell_type b_all \
        --context main \
        --config config.yaml

Inputs:
    {output_dir}/{cell_type}/lifted/{cell_type}_{context}_hg38.tsv.gz
    gene location file (config: reference.gene_location_file)  [hg37]
    chain file         (config: reference.chain_file)           [hg19->hg38]

Outputs:
    {output_dir}/{cell_type}/besd/{context}/esd/{gene}.esd   (per gene)
    {output_dir}/{cell_type}/besd/{context}/{cell_type}_{context}.flist
    {output_dir}/{cell_type}/besd/{context}/{cell_type}_{context}.besd
    {output_dir}/{cell_type}/besd/{context}/{cell_type}_{context}.esi
    {output_dir}/{cell_type}/besd/{context}/{cell_type}_{context}.epi

ESD format (with header, tab-separated):
    Chr  SNP  Bp  A1  A2  Freq  Beta  se  p

FLIST format (with header, tab-separated):
    Chr  ProbeID  GeneticDistance  ProbeBp  Gene  Orientation  PathOfEsd

FIX (2026-06-22):
    ProbeBp was previously written using raw TSS from GeneLocations.renamegene2.tsv
    which is in hg37 coordinates. It is now lifted over to hg38 via pyliftover
    before writing the .flist / .epi, so the SMR cis-window is centered correctly.
"""

import argparse
import logging
import os
import subprocess
import sys

import pandas as pd
import yaml

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


# ---------------------------------------------------------------------------
# Gene locations
# ---------------------------------------------------------------------------

def load_gene_locations(path: str) -> pd.DataFrame:
    """
    Load gene location file. Columns:
        gene_name  gene_id  seqid  start  end  strand
    TSS = start if strand=='+', end if strand=='-'
    For duplicated gene_names, keep first occurrence.
    NOTE: coordinates are in hg37; liftover is applied downstream.
    """
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df = df.drop_duplicates(subset="gene_name", keep="first")
    df["TSS"] = df.apply(
        lambda r: r["start"] if r["strand"] == "+" else r["end"], axis=1
    )
    return df.set_index("gene_name")


# ---------------------------------------------------------------------------
# Liftover helper
# ---------------------------------------------------------------------------

def liftover_tss(lo, chrom: int, tss_hg37: int) -> "int | None":
    """
    Lift a single hg37 TSS coordinate to hg38.
    Returns the hg38 position (int) or None if liftover fails.
    
    pyliftover expects 0-based coordinates; gene location files are 1-based,
    so we subtract 1 before converting and add 1 after.
    """
    result = lo.convert_coordinate(f"chr{chrom}", tss_hg37 - 1)
    if not result:
        return None
    return int(result[0][1]) + 1


# ---------------------------------------------------------------------------
# Write per-gene ESD files and flist
# ---------------------------------------------------------------------------

def write_esd_and_flist(
    df: pd.DataFrame,
    gene_locs: pd.DataFrame,
    lo,                   # pyliftover.LiftOver instance
    esd_dir: str,
    flist_path: str,
) -> "tuple":
    """
    Write one .esd file per gene and one .flist file listing all genes.
    Returns (n_written, no_loc_genes)

    ESD columns: Chr SNP Bp A1 A2 Freq Beta se p
    FLIST columns: Chr ProbeID GeneticDistance ProbeBp Gene Orientation PathOfEsd
    """
    os.makedirs(esd_dir, exist_ok=True)

    genes      = df["gene"].unique()
    flist_rows = []
    no_loc     = []
    n_written  = 0
    n_liftover_fail = 0

    for gene in genes:
        if gene not in gene_locs.index:
            log.warning(f"  {gene}: not in gene location file — skipping")
            no_loc.append(gene)
            continue

        gene_loc = gene_locs.loc[gene]
        gene_df  = df[df["gene"] == gene]
        chrom    = int(gene_df["CHR"].iloc[0])

        # ---- Liftover TSS from hg37 -> hg38 ----
        tss_hg37 = int(gene_loc["TSS"])
        tss_hg38 = liftover_tss(lo, chrom, tss_hg37)

        if tss_hg38 is None:
            log.warning(
                f"  {gene}: TSS liftover failed (hg37 chr{chrom}:{tss_hg37}) — skipping"
            )
            no_loc.append(gene)
            n_liftover_fail += 1
            continue

        log.debug(f"  {gene}: TSS hg37={tss_hg37} -> hg38={tss_hg38}")

        # ---- Write ESD file ----
        esd_path = os.path.join(esd_dir, f"{gene}.esd")
        esd = pd.DataFrame({
            "Chr":  gene_df["CHR"],
            "SNP":  gene_df["SNP"],
            "Bp":   gene_df["POS"],
            "A1":   gene_df["A1"],
            "A2":   gene_df["A2"],
            "Freq": gene_df["AF_A1"],
            "Beta": gene_df["BETA"],
            "se":   gene_df["SE"],
            "p":    gene_df["P"],
        })
        esd.to_csv(esd_path, sep="\t", index=False, header=True)

        # ---- Add flist row (ProbeBp is now hg38) ----
        orientation = gene_loc["strand"] if pd.notna(gene_loc["strand"]) else "+"
        gene_id     = gene_loc["gene_id"] if "gene_id" in gene_loc.index else gene

        flist_rows.append({
            "Chr":             chrom,
            "ProbeID":         gene_id,
            "GeneticDistance": 0,
            "ProbeBp":         tss_hg38,   # hg38 coordinate
            "Gene":            gene,
            "Orientation":     orientation,
            "PathOfEsd":       esd_path,
        })
        n_written += 1

    # ---- Write flist ----
    flist_df = pd.DataFrame(flist_rows)
    flist_df.to_csv(flist_path, sep="\t", index=False, header=True)
    log.info(f"Written flist: {flist_path} ({len(flist_df)} genes)")

    if n_liftover_fail:
        log.warning(f"{n_liftover_fail} genes dropped due to TSS liftover failure")

    return n_written, no_loc


# ---------------------------------------------------------------------------
# Run SMR --eqtl-flist --make-besd
# ---------------------------------------------------------------------------

def run_make_besd(
    smr_bin: str,
    ld_lib: str,
    flist_path: str,
    out_prefix: str,
) -> bool:
    """
    Run smr --eqtl-flist --make-besd to create one merged BESD.
    Returns True if successful.
    """
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = ld_lib + ":" + env.get("LD_LIBRARY_PATH", "")

    cmd = [
        smr_bin,
        "--eqtl-flist", flist_path,
        "--make-besd",
        "--out",        out_prefix,
    ]

    try:
        result = subprocess.run(
            cmd,
            env=env,
            capture_output=True,
            text=True,
            timeout=3600,
        )
        if result.returncode != 0:
            log.error(f"SMR --make-besd failed:\n{result.stderr[-500:]}")
            return False
        if not os.path.exists(out_prefix + ".besd"):
            log.error(f"No .besd file produced at {out_prefix}")
            log.error(f"SMR stdout: {result.stdout[-300:]}")
            return False
        return True
    except subprocess.TimeoutExpired:
        log.error("SMR timed out")
        return False
    except Exception as e:
        log.error(f"SMR error: {e}")
        return False


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Make merged BESD per cell type x context")
    parser.add_argument("--cell_type", required=True, help="e.g. b_all")
    parser.add_argument("--context",   required=True, help="e.g. main | age")
    parser.add_argument("--config",    required=True, help="Path to config.yaml")
    args = parser.parse_args()

    config   = load_config(args.config)
    out_base = config["output_dir"]
    smr_bin  = config["smr_bin"]
    ld_lib   = config["smr_ld_library_path"]

    # ---- Paths ----
    lifted_dir = os.path.join(out_base, args.cell_type, "lifted")
    besd_dir   = os.path.join(out_base, args.cell_type, "besd", args.context)
    esd_dir    = os.path.join(besd_dir, "esd")
    os.makedirs(besd_dir, exist_ok=True)

    in_file    = os.path.join(lifted_dir, f"{args.cell_type}_{args.context}_hg38.tsv.gz")
    flist_path = os.path.join(besd_dir, f"{args.cell_type}_{args.context}.flist")
    out_prefix = os.path.join(besd_dir, f"{args.cell_type}_{args.context}")

    # Skip if already done
    if os.path.exists(out_prefix + ".besd"):
        log.info(f"BESD already exists: {out_prefix}.besd — skipping")
        sys.exit(0)

    if not os.path.exists(in_file):
        log.error(f"Input file not found: {in_file}")
        sys.exit(1)

    # ---- Load liftover chain (hg37 -> hg38) ----
    chain_file = config["reference"]["chain_file"]
    log.info(f"Loading liftover chain: {chain_file}")
    try:
        from pyliftover import LiftOver
        lo = LiftOver(chain_file)
    except ImportError:
        log.error("pyliftover not installed. Run: pip install pyliftover")
        sys.exit(1)

    # ---- Load gene locations (hg37) ----
    gene_loc_path = config["reference"]["gene_location_file"]
    log.info(f"Loading gene locations (hg37): {gene_loc_path}")
    gene_locs = load_gene_locations(gene_loc_path)

    # ---- Load hg38 eQTL data ----
    log.info(f"Loading: {in_file}")
    df = pd.read_csv(in_file, sep="\t", low_memory=False)
    log.info(f"Loaded {len(df):,} rows across {df['gene'].nunique():,} genes")

    # ---- Write ESD files + flist ----
    log.info("Writing ESD files and flist (with hg38 TSS liftover) ...")
    n_written, no_loc = write_esd_and_flist(df, gene_locs, lo, esd_dir, flist_path)
    log.info(f"Written {n_written:,} ESD files")

    if no_loc:
        no_loc_path = os.path.join(besd_dir, f"no_location_{args.cell_type}_{args.context}.txt")
        with open(no_loc_path, "w") as f:
            f.write("\n".join(no_loc))
        log.warning(f"{len(no_loc)} genes missing location — written to {no_loc_path}")

    # ---- Run SMR --make-besd ----
    log.info(f"Running smr --eqtl-flist --make-besd ...")
    ok = run_make_besd(smr_bin, ld_lib, flist_path, out_prefix)

    if ok:
        log.info(f"Success! BESD written: {out_prefix}.besd")
        log.info(f"  .esi: {out_prefix}.esi")
        log.info(f"  .epi: {out_prefix}.epi")
    else:
        log.error("BESD creation failed")
        sys.exit(1)


if __name__ == "__main__":
    main()