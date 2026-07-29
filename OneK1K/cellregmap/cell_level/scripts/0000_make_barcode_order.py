import os
import pandas as pd

meta = pd.read_csv("/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.tsv", sep="\t")
os.makedirs("/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs", exist_ok=True)
meta[["barcode"]].to_csv(
    "/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs/cell_order_barcodes_new.txt",
    sep="\t", index=False, header=False
)
print("done")
