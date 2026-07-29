#!/usr/bin/env python3
# Christiana Liu
# Build per-run CellRegMap inputs:
#   1) cell_order_barcodes.txt
#   2) expanded_hK.txt
#   3) per-gene expanded genotype vectors G_<gene>.txt
#
# Shared W and C are built separately and reused across runs.
# Reordered y files are built separately by the combined 001 script.

import os
import sys
import pandas as pd
from scipy.linalg import cholesky

# -----------------------------
# CONFIG: edit these paths
# -----------------------------
META_PATH = "/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.tsv"
K_PATH = "/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/test/input/donor_identity_matrix.csv"
PAIRS_PATH = "/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz"

PLINK_PREFIX = "/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/genotypes_sim_fromtruth"
BIM_PATH = PLINK_PREFIX + ".bim"
RAW_PATH = PLINK_PREFIX + ".raw"

OUTDIR = "/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/rho_0/rep_0001/inputs"
OUT_G_PER_GENE_DIR = os.path.join(OUTDIR, "expanded_genotype_per_gene")

SHARED_W = "/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs/W_fixed.txt"
SHARED_C = "/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs/C_3contexts.txt"

def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)

def raw_col_for_snp(snp_id: str, snp_to_A1: dict, geno_cols: list) -> str:
    a1 = snp_to_A1[snp_id]
    candidate = f"{snp_id}_{a1}"
    if candidate in geno_cols:
        return candidate

    hits = [c for c in geno_cols if c.startswith(snp_id + "_")]
    if len(hits) == 1:
        return hits[0]
    if len(hits) == 0:
        raise KeyError(f"No RAW column found for SNP {snp_id}. Expected {candidate} or {snp_id}_*")
    raise KeyError(f"Multiple RAW columns match SNP {snp_id}: {hits[:5]} ...")

def main():
    ensure_dir(OUTDIR)
    ensure_dir(OUT_G_PER_GENE_DIR)

    # 1) Load metadata and define canonical cell order
    meta = pd.read_csv(META_PATH, sep="\t")
    required_cols = {"individual", "barcode"}
    missing_cols = required_cols - set(meta.columns)
    if missing_cols:
        raise ValueError(f"{META_PATH} missing columns: {missing_cols}")

    meta = meta[["individual", "barcode"]].copy()
    meta["barcode"] = meta["barcode"].astype(str)
    meta["individual"] = meta["individual"].astype(str)

    meta = meta.sort_values("barcode").reset_index(drop=True)
    cell_barcodes = meta["barcode"].tolist()

    pd.DataFrame({"barcode": cell_barcodes}).to_csv(
        os.path.join(OUTDIR, "cell_order_barcodes.txt"),
        index=False,
        header=False
    )

    # 2) Kinship K (donors x donors), Cholesky, expand to cells
    K = pd.read_csv(K_PATH, index_col=0)
    if not all(K.columns.astype(str) == K.index.astype(str)):
        raise ValueError("K matrix columns != index (donor names not aligned/symmetric).")

    donors = K.index.astype(str)
    K.index = donors
    K.columns = donors

    missing_donors_in_K = sorted(set(meta["individual"]) - set(donors))
    if missing_donors_in_K:
        raise ValueError(
            f"{len(missing_donors_in_K)} donors in META not found in K. "
            f"Example: {missing_donors_in_K[:5]}"
        )

    hK_donor = cholesky(K.values, lower=True)
    hK_donor = pd.DataFrame(hK_donor, index=donors)

    expanded_hK = hK_donor.loc[meta["individual"]].reset_index(drop=True)
    expanded_hK.to_csv(
        os.path.join(OUTDIR, "expanded_hK.txt"),
        sep="\t",
        index=False,
        header=False
    )

    # 3) Load causal pairs, BIM, RAW
    pairs = pd.read_csv(PAIRS_PATH, sep="\t", compression="gzip")
    if "gene" not in pairs.columns or "snp" not in pairs.columns:
        raise ValueError(f"{PAIRS_PATH} must have columns: gene, snp")

    pairs = pairs[["gene", "snp"]].dropna().copy()
    pairs["gene"] = pairs["gene"].astype(str)
    pairs["snp"] = pairs["snp"].astype(str)

    if pairs["gene"].duplicated().any():
        dup = pairs.loc[pairs["gene"].duplicated(), "gene"].unique().tolist()
        print(f"[WARN] duplicated genes in pairs list (keeping first): {dup[:10]} ...", file=sys.stderr)
        pairs = pairs.drop_duplicates(subset=["gene"], keep="first")

    bim = pd.read_csv(
        BIM_PATH,
        sep=r"\s+",
        header=None,
        names=["chr", "snpid", "cm", "bp", "A1", "A2"],
        dtype={"snpid": str, "A1": str, "A2": str}
    )
    snp_to_A1 = dict(zip(bim["snpid"], bim["A1"]))

    missing_in_bim = sorted(set(pairs["snp"]) - set(bim["snpid"]))
    if missing_in_bim:
        raise ValueError(
            f"{len(missing_in_bim)} causal SNPs not found in BIM IDs. "
            f"Example: {missing_in_bim[:5]}"
        )

    geno = pd.read_csv(RAW_PATH, sep=r"\s+")
    geno = geno.drop(columns=["FID", "PAT", "MAT", "SEX", "PHENOTYPE"], errors="ignore")
    geno = geno.rename(columns={"IID": "individual"}).set_index("individual")
    geno.index = geno.index.astype(str)

    missing_donors_in_raw = sorted(set(meta["individual"]) - set(geno.index))
    if missing_donors_in_raw:
        raise ValueError(
            f"{len(missing_donors_in_raw)} donors in META not found in RAW. "
            f"Example: {missing_donors_in_raw[:5]}"
        )

    geno_cell = geno.loc[meta["individual"]].reset_index(drop=True)
    geno_cols = list(geno_cell.columns)

    # 4) Per-gene G_<gene>.txt
    for gene, snp in pairs[["gene", "snp"]].itertuples(index=False):
        col = raw_col_for_snp(snp, snp_to_A1, geno_cols)
        g_vec = geno_cell[col].values

        g_txt = os.path.join(OUT_G_PER_GENE_DIR, f"G_{gene}.txt")
        pd.DataFrame(g_vec).to_csv(
            g_txt,
            sep="\t",
            index=False,
            header=False
        )

    print("DONE.")
    print(f"Outputs written to: {OUTDIR}")
    print("Key files:")
    print(f"  - {OUTDIR}/cell_order_barcodes.txt")
    print(f"  - {OUTDIR}/expanded_hK.txt")
    print(f"  - {OUT_G_PER_GENE_DIR}/G_<gene>.txt")
    print("Shared files used separately:")
    print(f"  - {SHARED_W}")
    print(f"  - {SHARED_C}")

if __name__ == "__main__":
    main()