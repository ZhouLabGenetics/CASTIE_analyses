#!/usr/bin/env python3
"""
03_write_esd_only.py

Write per-gene .esd files from an already lifted eQTL TSV.
This is for repairing missing ESD files only.
It does not run smr --make-besd and does not touch the merged BESD.
"""

import argparse
import os
import sys
import logging

import pandas as pd
import yaml

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def main():
    parser = argparse.ArgumentParser(description="Write missing per-gene ESD files only")
    parser.add_argument("--cell_type", required=True)
    parser.add_argument("--context", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--gene_list", required=True)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    config = load_config(args.config)
    out_base = config["output_dir"]

    lifted_file = os.path.join(
        out_base,
        args.cell_type,
        "lifted",
        f"{args.cell_type}_{args.context}_hg38.tsv.gz"
    )

    esd_dir = os.path.join(
        out_base,
        args.cell_type,
        "besd",
        args.context,
        "esd"
    )

    if not os.path.exists(lifted_file):
        log.error(f"Lifted file not found: {lifted_file}")
        sys.exit(1)

    os.makedirs(esd_dir, exist_ok=True)

    with open(args.gene_list) as f:
        genes = [line.strip() for line in f if line.strip()]

    genes_set = set(genes)
    log.info(f"Loaded {len(genes)} target genes from {args.gene_list}")

    log.info(f"Reading lifted eQTL file: {lifted_file}")
    df = pd.read_csv(lifted_file, sep="\t", low_memory=False)

    df = df[df["gene"].isin(genes_set)].copy()

    found_genes = set(df["gene"].unique())
    missing_genes = sorted(genes_set - found_genes)

    log.info(f"Found {len(found_genes)} / {len(genes_set)} genes in lifted file")

    if missing_genes:
        missing_path = os.path.join(
            esd_dir,
            f"missing_from_lifted_{args.cell_type}_{args.context}.txt"
        )
        with open(missing_path, "w") as f:
            f.write("\n".join(missing_genes) + "\n")
        log.warning(f"{len(missing_genes)} genes not found in lifted file: {missing_path}")

    n_written = 0
    n_skipped = 0

    for gene, gene_df in df.groupby("gene", sort=False):
        esd_path = os.path.join(esd_dir, f"{gene}.esd")

        if os.path.exists(esd_path) and not args.overwrite:
            log.info(f"Skip existing: {esd_path}")
            n_skipped += 1
            continue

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
        log.info(f"Written: {esd_path} ({len(esd):,} SNPs)")
        n_written += 1

    log.info(f"Done. Written: {n_written}; skipped existing: {n_skipped}")


if __name__ == "__main__":
    main()
