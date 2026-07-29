#!/usr/bin/env python3
import os
import argparse
import numpy as np
from cellregmap import run_interaction

def load_mat(path: str) -> np.ndarray:
    x = np.loadtxt(path)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    return x

def main():
    ap = argparse.ArgumentParser(
        description="Run CellRegMap run_interaction for one gene with robust I/O checks."
    )
    ap.add_argument("--gene", required=True, help="Gene symbol, e.g. RPS27A")
    ap.add_argument(
        "--base",
        default="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/rho_0/rep_0001",
        help="Per-run directory containing inputs/y_per_gene_reordered/"
    )
    ap.add_argument(
        "--shared",
        default="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs",
        help="Shared input directory containing W, C, hK, and expanded_genotype_per_gene/"
    )
    ap.add_argument(
        "--w",
        default="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs/W_fixed.txt",
        help="Shared W_fixed.txt"
    )
    ap.add_argument(
        "--c",
        default="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs/C_2contexts.txt",
        help="Shared C_2contexts.txt"
    )
    ap.add_argument(
        "--out",
        default=None,
        help="Output TSV path. Default: result_<GENE>.tsv in current working directory."
    )
    args = ap.parse_args()

    gene = args.gene
    base = args.base.rstrip("/")
    shared = args.shared.rstrip("/")
    w_path = args.w
    c_path = args.c
    out_tsv = args.out if args.out is not None else f"result_{gene}.tsv"

    y_path  = f"{base}/inputs/y_per_gene_reordered/y_{gene}.reordered.txt"
    g_path  = f"{shared}/expanded_genotype_per_gene/G_{gene}.txt"
    hK_path = f"{shared}/expanded_hK.txt"

    def fail(msg: str):
        with open(out_tsv, "w") as f:
            f.write("gene\tstatus\tmessage\tp_interaction\n")
            f.write(f"{gene}\tFAIL\t{msg}\tNA\n")
        raise RuntimeError(msg)

    print("PWD   :", os.getcwd())
    print("GENE  :", gene)
    print("BASE  :", base)
    print("SHARED:", shared)
    print("W     :", w_path)
    print("C     :", c_path)
    print("OUT   :", out_tsv)

    needed = [y_path, g_path, hK_path, w_path, c_path]
    missing = [p for p in needed if not os.path.exists(p)]
    if missing:
        fail("Missing input files: " + "; ".join(missing))

    print("Loading files...")
    y  = load_mat(y_path)
    G  = load_mat(g_path)
    W  = load_mat(w_path)
    E  = load_mat(c_path)
    hK = load_mat(hK_path)

    n = y.shape[0]
    print("Shapes:", "y", y.shape, "G", G.shape, "W", W.shape, "E", E.shape, "hK", hK.shape)

    if not (G.shape[0] == n and W.shape[0] == n and E.shape[0] == n and hK.shape[0] == n):
        fail(f"Row mismatch among y/G/W/E/hK: y={y.shape}, G={G.shape}, W={W.shape}, E={E.shape}, hK={hK.shape}")

    print("Running run_interaction...")
    pv = run_interaction(y=y, G=G, W=W, E=E, hK=hK)[0]

    with open(out_tsv, "w") as f:
        f.write("gene\tstatus\tmessage\tp_interaction\n")
        f.write(f"{gene}\tOK\tNA\t{pv}\n")

    print(f"[DONE] wrote {out_tsv} p_interaction={pv}")

if __name__ == "__main__":
    main()