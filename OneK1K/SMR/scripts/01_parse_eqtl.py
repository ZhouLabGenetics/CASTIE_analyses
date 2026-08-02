#!/usr/bin/env python3
"""
01_parse_eqtl.py
----------------
For a given cell type + context, reads eGene step2 files,
extracts the relevant BETA/SE/P columns, assigns alleles to SMR
convention, and writes a single merged TSV ready for liftover.

Allele/effect convention:
    SAIGE-QTL reports BETA with respect to Allele2 (the effect allele,
    matching AF_Allele2). We name that effect allele as A1 for SMR:
        A1    = Allele2   (effect allele)
        A2    = Allele1
        AF_A1 = AF_Allele2 (frequency of A1)
        BETA  = BETA       (already on Allele2 = A1; NO sign flip)
        SE    = SE
    Negating BETA here would put the sign on Allele1 while A1/AF refer to
    Allele2, which is internally inconsistent and reverses effect direction.

Usage:
    python 01_parse_eqtl.py \
        --cell_type t_all \
        --context main \
        --config config.yaml \
        --outdir /path/to/output/t_all/parsed/ \
        --gene_list /path/to/missing_static_esd_genes.txt

Outputs:
    {outdir}/{cell_type}_{context}_parsed.tsv.gz
    {outdir}/{cell_type}_{context}_missing_genes.txt
"""

import argparse
import logging
import os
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
# Config helpers
# ---------------------------------------------------------------------------

def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def get_context_index(config: dict, cell_type: str, context: str) -> int:
    """
    Return 0-based index of context in the context list for this cell type.
    'main' is handled separately and does not need a context index.
    """
    contexts = config["cell_types"][cell_type]["contexts"]
    if context not in contexts:
        raise ValueError(
            f"Context '{context}' not found for cell type '{cell_type}'. "
            f"Available: {contexts}"
        )
    return contexts.index(context)


# ---------------------------------------------------------------------------
# File discovery
# ---------------------------------------------------------------------------

def get_step2_path(config: dict, cell_type: str, gene: str) -> str:
    """Build the expected path for a gene's step2 result file."""
    pattern = config["cell_types"][cell_type]["step2_pattern"]
    return pattern.format(gene=gene, cell_type=cell_type)


def load_egene_list(config: dict, cell_type: str, context: str) -> list:
    """Load the configured significant eGene list for this cell type + context."""
    egene_dir = config["cell_types"][cell_type]["egene_dir"]

    if context == "main":
        fname = config["egene_filename"]["main"]
    else:
        fname = config["egene_filename"]["context_template"].format(context=context)

    fpath = os.path.join(egene_dir, fname)
    if not os.path.exists(fpath):
        raise FileNotFoundError(f"eGene list not found: {fpath}")

    with open(fpath) as f:
        genes = [line.strip() for line in f if line.strip()]

    log.info(f"Loaded {len(genes)} eGenes from configured list: {fpath}")
    return genes


def load_custom_gene_list(gene_list_path: str) -> list:
    """Load a custom newline-delimited gene list."""
    if not os.path.exists(gene_list_path):
        raise FileNotFoundError(f"Custom gene list not found: {gene_list_path}")

    with open(gene_list_path) as f:
        genes = [line.strip() for line in f if line.strip()]

    # Deduplicate while preserving order
    seen = set()
    genes_unique = []
    for g in genes:
        if g not in seen:
            genes_unique.append(g)
            seen.add(g)

    log.info(
        f"Loaded {len(genes_unique)} unique genes from custom gene list: "
        f"{gene_list_path}"
    )
    return genes_unique


# ---------------------------------------------------------------------------
# Core parsing
# ---------------------------------------------------------------------------

REQUIRED_COLS = {"CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "N"}
MAIN_EFFECT_COLS = {"BETA", "SE", "p.value"}
CONTEXT_COLS = {"Beta_ge", "seBeta_ge", "pval_ge"}


def parse_one_gene(
    fpath: str,
    gene: str,
    context: str,
    context_idx: int,  # ignored when context == "main"
) -> "pd.DataFrame | None":
    """
    Read one step2 file and return a tidy DataFrame with columns:
        CHR, POS, SNP, A1, A2, AF_A1, BETA, SE, P, N, gene

    Allele/effect convention (NO sign flip):
        A1    = original Allele2  (effect allele)
        A2    = original Allele1
        AF_A1 = AF_Allele2        (frequency of A1)
        BETA  = BETA              (already on Allele2 = A1)
        SE    = SE
    """
    try:
        df = pd.read_csv(fpath, sep="\t", low_memory=False)
    except Exception as e:
        log.warning(f"  Could not read {fpath}: {e}")
        return None

    # ---- Validate required columns first ----
    missing = REQUIRED_COLS - set(df.columns)
    if missing:
        log.warning(f"  {gene}: missing required columns {missing} — skipping")
        return None

    if context == "main":
        missing_main = MAIN_EFFECT_COLS - set(df.columns)
        if missing_main:
            log.warning(f"  {gene}: missing main-effect columns {missing_main} — skipping")
            return None

        # Drop truncated / invalid rows for main-effect model
        df = df.dropna(subset=["N", "BETA", "SE", "p.value"])

        beta_col = df["BETA"]
        se_col = df["SE"]
        p_col = df["p.value"]

    else:
        missing_ctx = CONTEXT_COLS - set(df.columns)
        if missing_ctx:
            log.warning(f"  {gene}: missing context columns {missing_ctx} — skipping")
            return None

        # Drop truncated / invalid rows for context model
        df = df.dropna(subset=["N", "Beta_ge", "seBeta_ge", "pval_ge"])

        # Split comma-separated context columns
        try:
            beta_col = (
                df["Beta_ge"]
                .astype(str)
                .str.split(",", expand=True)
                .iloc[:, context_idx]
                .astype(float)
            )
            se_col = (
                df["seBeta_ge"]
                .astype(str)
                .str.split(",", expand=True)
                .iloc[:, context_idx]
                .astype(float)
            )
            p_col = (
                df["pval_ge"]
                .astype(str)
                .str.split(",", expand=True)
                .iloc[:, context_idx]
                .astype(float)
            )
        except Exception as e:
            log.warning(
                f"  {gene}: failed to parse context columns at index "
                f"{context_idx}: {e}"
            )
            return None

    if df.empty:
        log.warning(f"  {gene}: no valid rows after dropping NA rows — skipping")
        return None

    # ---- Build output DataFrame ----
    out = pd.DataFrame()
    out["CHR"] = df["CHR"].astype(int)
    out["POS"] = df["POS"].astype(int)  # hg37 — liftover in Step 2
    out["SNP"] = df["CHR"].astype(str) + ":" + df["POS"].astype(str)

    # Assign effect allele (Allele2) as A1 — NO sign flip on BETA
    out["A1"] = df["Allele2"]
    out["A2"] = df["Allele1"]
    out["AF_A1"] = df["AF_Allele2"]
    out["BETA"] = beta_col
    out["SE"] = se_col
    out["P"] = p_col
    out["N"] = df["N"].astype(int)
    out["gene"] = gene

    # ---- Drop rows with missing BETA/SE/P ----
    before = len(out)
    out = out.dropna(subset=["BETA", "SE", "P"])
    dropped = before - len(out)

    if dropped:
        log.debug(f"  {gene}: dropped {dropped} rows with NA BETA/SE/P")

    if out.empty:
        log.warning(f"  {gene}: no valid rows after final BETA/SE/P filtering — skipping")
        return None

    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Parse eQTL step2 files per cell type + context"
    )
    parser.add_argument("--cell_type", required=True, help="e.g. t_all")
    parser.add_argument("--context", required=True, help="e.g. age | main")
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument(
        "--gene_list",
        default=None,
        help=(
            "Optional custom newline-delimited gene list. "
            "If provided, overrides the configured eGene list."
        ),
    )

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    config = load_config(args.config)

    # Validate cell type
    if args.cell_type not in config["cell_types"]:
        log.error(
            f"Cell type '{args.cell_type}' not in config. "
            f"Available: {list(config['cell_types'].keys())}"
        )
        sys.exit(1)

    # Get context index for non-main contexts
    is_main = args.context == "main"
    context_idx = None

    if not is_main:
        context_idx = get_context_index(config, args.cell_type, args.context)
        log.info(f"Context '{args.context}' → index {context_idx} in Beta_ge columns")
    else:
        log.info("Context is 'main'; using BETA, SE, p.value columns")

    # Load genes
    if args.gene_list is not None:
        genes = load_custom_gene_list(args.gene_list)
    else:
        genes = load_egene_list(config, args.cell_type, args.context)

    if not genes:
        log.error("Gene list is empty")
        sys.exit(1)

    # Parse each gene
    frames = []
    missing = []
    parsed_genes = []

    for gene in genes:
        fpath = get_step2_path(config, args.cell_type, gene)

        if not os.path.exists(fpath):
            log.warning(f"Step2 file not found: {fpath}")
            missing.append(gene)
            continue

        log.info(f"Parsing {gene} ...")
        df = parse_one_gene(fpath, gene, args.context, context_idx)

        if df is not None and len(df) > 0:
            frames.append(df)
            parsed_genes.append(gene)

    # Write missing gene list
    missing_path = os.path.join(
        args.outdir,
        f"{args.cell_type}_{args.context}_missing_genes.txt"
    )

    with open(missing_path, "w") as f:
        if missing:
            f.write("\n".join(missing) + "\n")

    if missing:
        log.warning(f"{len(missing)} genes had no step2 file — written to {missing_path}")
    else:
        log.info(f"No missing step2 files. Empty missing list written to {missing_path}")

    if not frames:
        log.error("No data parsed — check paths and gene list.")
        sys.exit(1)

    # Concatenate and write
    merged = pd.concat(frames, ignore_index=True)

    log.info(f"Genes requested: {len(genes):,}")
    log.info(f"Genes parsed:    {len(set(parsed_genes)):,}")
    log.info(f"Total SNP-gene pairs parsed: {len(merged):,}")

    out_path = os.path.join(
        args.outdir,
        f"{args.cell_type}_{args.context}_parsed.tsv.gz"
    )

    merged.to_csv(out_path, sep="\t", index=False, compression="gzip")
    log.info(f"Written: {out_path}")


if __name__ == "__main__":
    main()