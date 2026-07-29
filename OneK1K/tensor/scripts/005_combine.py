#!/usr/bin/env python3

import os
import glob
import pandas as pd
import pyarrow.parquet as pq

base_dir = "/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320"
pair_file = "/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz"

pairs = pd.read_csv(pair_file, sep="\t", compression="gzip", dtype=str)
pairs = pairs.rename(columns={"gene": "phenotype_id", "snp": "variant_id"})
pairs = pairs[["phenotype_id", "variant_id"]].drop_duplicates()
target_pairs = set(zip(pairs["phenotype_id"], pairs["variant_id"]))

wanted_cols = [
    "phenotype_id",
    "variant_id",
    "pval_g-age",
    "pval_g-sex",
]

all_results = []

for rho_dir in sorted(glob.glob(os.path.join(base_dir, "rho_*"))):
    rho_name = os.path.basename(rho_dir)

    for rep_dir in sorted(glob.glob(os.path.join(rho_dir, "rep_*"))):
        rep_name = os.path.basename(rep_dir)
        out_dir = os.path.join(rep_dir, "output")

        if not os.path.isdir(out_dir):
            continue

        parquet_files = sorted(glob.glob(os.path.join(out_dir, f"{rho_name}.cis_qtl_pairs.*.parquet")))
        if not parquet_files:
            continue

        print(f"Processing {rho_name} / {rep_name}")

        results = []
        for f in parquet_files:
            pf = pq.ParquetFile(f)
            for rg in range(pf.num_row_groups):
                df = pf.read_row_group(rg, columns=wanted_cols).to_pandas()
                df["phenotype_id"] = df["phenotype_id"].astype(str)
                df["variant_id"] = df["variant_id"].astype(str)

                sub = df[
                    [(g, s) in target_pairs for g, s in zip(df["phenotype_id"], df["variant_id"])]
                ].copy()

                if not sub.empty:
                    sub["rho"] = rho_name
                    sub["rep"] = rep_name
                    results.append(sub)

        if results:
            out = pd.concat(results, ignore_index=True).drop_duplicates()
            out = pairs.merge(out, on=["phenotype_id", "variant_id"], how="left")
            all_results.append(out)

if all_results:
    final = pd.concat(all_results, ignore_index=True)
else:
    final = pd.DataFrame(columns=["phenotype_id", "variant_id", "rho", "rep"] + wanted_cols[2:])

final_out = os.path.join(base_dir, "all_rho_all_rep.causal_pairs_selected_pvals.tsv")
final.to_csv(final_out, sep="\t", index=False)
print(f"Saved: {final_out}")