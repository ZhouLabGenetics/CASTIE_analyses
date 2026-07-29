#!/usr/bin/env python3
"""
Build CellRegMap W and C matrices in cell order.

W columns:
  1, age, sex, pc1-6, pf1-2, pseudotime, S.Score, G2M.Score
C columns:
  pseudotime, S.Score, G2M.Score

Rows are cells, in the canonical barcode order provided by cell_order_barcodes.txt.
"""

import argparse
import os
import numpy as np
import pandas as pd


def load_ordered_meta(meta_path: str, cell_order_path: str) -> pd.DataFrame:
    meta = pd.read_csv(meta_path, sep="\t")
    if "barcode" not in meta.columns:
        raise ValueError(f"{meta_path} must contain a 'barcode' column")

    order = pd.read_csv(cell_order_path, header=None, names=["barcode"], dtype=str)
    meta["barcode"] = meta["barcode"].astype(str)

    df = order.merge(meta, on="barcode", how="left")
    if df.isna().all(axis=1).any():
        raise ValueError("Some barcodes from cell_order_barcodes.txt were not found in metadata")
    return df


def numeric_col(df: pd.DataFrame, col: str) -> np.ndarray:
    if col not in df.columns:
        raise ValueError(f"Metadata missing required column: {col}")
    x = pd.to_numeric(df[col], errors="coerce")
    if x.isna().any():
        bad_n = int(x.isna().sum())
        raise ValueError(f"Column {col} contains {bad_n} NA/non-numeric values after coercion")
    return x.to_numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", required=True, help="Cell-level metadata TSV")
    ap.add_argument("--cell-order", required=True, help="cell_order_barcodes.txt")
    ap.add_argument("--outdir", required=True, help="Output directory")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    df = load_ordered_meta(args.meta, args.cell_order)

    # Use exact metadata names here; adjust only if your file uses different capitalization.
    w_cols = [
        np.ones(len(df), dtype=float),
        numeric_col(df, "age"),
        numeric_col(df, "sex"),
        numeric_col(df, "pc1"),
        numeric_col(df, "pc2"),
        numeric_col(df, "pc3"),
        numeric_col(df, "pc4"),
        numeric_col(df, "pc5"),
        numeric_col(df, "pc6"),
        numeric_col(df, "pf1"),
        numeric_col(df, "pf2"),
        numeric_col(df, "pseudotime"),
        numeric_col(df, "S.Score"),
        numeric_col(df, "G2M.Score"),
    ]
    W = np.column_stack(w_cols)

    c_cols = [
        numeric_col(df, "pseudotime"),
        numeric_col(df, "S.Score"),
        numeric_col(df, "G2M.Score"),
    ]
    C = np.column_stack(c_cols)

    np.savetxt(os.path.join(args.outdir, "W_fixed.txt"), W, fmt="%.10g", delimiter="\t")
    np.savetxt(os.path.join(args.outdir, "C_3contexts.txt"), C, fmt="%.10g", delimiter="\t")

    # Optional barcode-annotated versions for debugging
    W_df = pd.DataFrame(W, columns=[
        "intercept", "age", "sex", "pc1", "pc2", "pc3", "pc4", "pc5", "pc6",
        "pf1", "pf2", "pseudotime", "S.Score", "G2M.Score"
    ])
    W_df.insert(0, "barcode", df["barcode"].astype(str).to_numpy())
    W_df.to_csv(os.path.join(args.outdir, "W_fixed.tsv.gz"), sep="\t", index=False, compression="gzip")

    C_df = pd.DataFrame(C, columns=["pseudotime", "S.Score", "G2M.Score"])
    C_df.insert(0, "barcode", df["barcode"].astype(str).to_numpy())
    C_df.to_csv(os.path.join(args.outdir, "C_3contexts.tsv.gz"), sep="\t", index=False, compression="gzip")

    print("DONE")
    print(f"W shape: {W.shape} -> {os.path.join(args.outdir, 'W_fixed.txt')}")
    print(f"C shape: {C.shape} -> {os.path.join(args.outdir, 'C_3contexts.txt')}")


if __name__ == "__main__":
    main()
