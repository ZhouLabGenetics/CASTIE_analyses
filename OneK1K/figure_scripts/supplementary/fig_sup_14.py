#!/usr/bin/env python3
from pathlib import Path
import glob

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch


RAW_ROOT = Path("/Users/liuyijia/Desktop/smr_0.2.5.9_figure_update/smr_filter_temp")
EGENE_ROOT = Path("/Users/liuyijia/Desktop/dynamic_saige/manuscript/NG/new_eGenes")
MAP_FILE = Path("/Users/liuyijia/Desktop/smr_0.2.5.9_figure_update/smr_trait_category_map_0.2.5.9.tsv")
OUT = Path("/Users/liuyijia/Documents/Codex/2026-08-09/i-h/smr_fig14_filtered_0259")
OUT.mkdir(parents=True, exist_ok=True)


def read_gene_set(path):
    return {
        line.strip().split("\t")[0]
        for line in path.read_text().splitlines()
        if line.strip() and not line.lower().startswith("gene")
    }


def context_file(cell_type, context):
    context = str(context)
    if context in {"main", "pval_main"}:
        stem = "pval_main"
    else:
        stem = context
    return EGENE_ROOT / cell_type / f"{stem}_egene_genes.txt"


files = sorted(glob.glob(str(RAW_ROOT / "*" / "*_SMR_significant_results_all_contexts_FDR.tsv")))
if len(files) != 14:
    raise RuntimeError(f"Expected 14 temporary SMR tables, found {len(files)} under {RAW_ROOT}")

frames = []
for file in files:
    df = pd.read_csv(file, sep="\t", low_memory=False)
    df["source_dataset"] = Path(file).parent.name
    df["source_file"] = Path(file).name
    frames.append(df)
results = pd.concat(frames, ignore_index=True)
if "sig_fdr_0.05" in results.columns:
    results = results.loc[results["sig_fdr_0.05"].fillna(False).astype(bool)].copy()

required = {"Gene", "gwas", "context", "cell_type", "ProbeChr", "Probe_bp"}
missing_columns = sorted(required - set(results.columns))
if missing_columns:
    raise RuntimeError(f"Missing SMR columns: {missing_columns}")

gene_sets = {}
missing_lists = []
for cell_type, context in results[["cell_type", "context"]].drop_duplicates().itertuples(index=False):
    path = context_file(cell_type, context)
    if not path.is_file():
        missing_lists.append((cell_type, context, str(path)))
    else:
        gene_sets[(cell_type, context)] = read_gene_set(path)
if missing_lists:
    raise RuntimeError("Missing context-specific 0.2.5.9 eGene lists:\n" + "\n".join(map(str, missing_lists)))

results["eligible_0259"] = [
    gene in gene_sets[(cell_type, context)]
    for gene, cell_type, context in results[["Gene", "cell_type", "context"]].itertuples(index=False)
]

audit = (
    results.groupby(["source_dataset", "cell_type", "context"], dropna=False)
    .agg(
        smr_rows_before=("Gene", "size"),
        smr_rows_after=("eligible_0259", "sum"),
        genes_before=("Gene", "nunique"),
    )
    .reset_index()
)
after_counts = (
    results.loc[results["eligible_0259"]]
    .groupby(["source_dataset", "cell_type", "context"])["Gene"]
    .nunique()
    .rename("genes_after")
    .reset_index()
)
audit = audit.merge(after_counts, how="left").fillna({"genes_after": 0})
audit["smr_rows_removed"] = audit["smr_rows_before"] - audit["smr_rows_after"]
audit["genes_removed"] = audit["genes_before"] - audit["genes_after"]
audit.to_csv(OUT / "smr_0259_egene_filter_audit.tsv", sep="\t", index=False)

filtered = results.loc[results["eligible_0259"]].copy()

trait_map = pd.read_csv(MAP_FILE, sep="\t")
lipid_traits = sorted(
    filtered.loc[filtered["source_dataset"] == "lipids", "gwas"].dropna().unique()
)
lipid_map = pd.DataFrame({
    "gwas": lipid_traits,
    "plot_category": "Blood lipids",
    "include_fig14": True,
    "immune_mediated": False,
})
trait_map = pd.concat([
    trait_map,
    lipid_map.loc[~lipid_map["gwas"].isin(trait_map["gwas"])]
], ignore_index=True)

pairs = filtered[["Gene", "gwas", "ProbeChr", "Probe_bp"]].drop_duplicates(["Gene", "gwas"])
pairs["MHC"] = (
    (pairs["ProbeChr"] == 6)
    & pairs["Probe_bp"].between(25_000_000, 34_000_000)
)
pairs = pairs.merge(
    trait_map[["gwas", "plot_category", "include_fig14", "immune_mediated"]],
    on="gwas",
    how="left",
    validate="many_to_one",
)
if pairs["plot_category"].isna().any():
    unknown = sorted(pairs.loc[pairs["plot_category"].isna(), "gwas"].unique())
    raise RuntimeError(f"Unmapped traits: {unknown}")

plot_pairs = pairs.loc[(~pairs["MHC"]) & pairs["include_fig14"].fillna(False)].copy()
summary = (
    plot_pairs.groupby(["plot_category", "immune_mediated"], dropna=False)
    .size()
    .reset_index(name="count")
    .sort_values(["count", "plot_category"], ascending=[False, True])
)
summary["percent"] = summary["count"] / summary["count"].sum()
summary["label"] = summary.apply(lambda r: f"{int(r['count'])} ({r['percent']:.1%})", axis=1)
summary.to_csv(OUT / "supp_fig14_smr_categories_filtered_to_0259_egenes.tsv", sep="\t", index=False)

light, dark = "#C998B8", "#B35C8A"
colors = [dark if bool(v) else light for v in summary["immune_mediated"]]
plt.rcParams.update({
    "font.family": "Arial", "font.size": 10, "axes.labelsize": 11,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "pdf.fonttype": 42,
    "ps.fonttype": 42,
})
fig, ax = plt.subplots(figsize=(8.2, 6.0))
y = range(len(summary))
ax.barh(y, summary["count"], color=colors, edgecolor="none", height=0.72)
ax.set_yticks(list(y), labels=summary["plot_category"])
ax.invert_yaxis()
ax.set_xlabel("SMR associations (non-MHC, unique gene–trait)")
xmax = float(summary["count"].max())
for yi, (_, row) in enumerate(summary.iterrows()):
    ax.text(row["count"] + xmax * 0.014, yi, row["label"], va="center", fontsize=8.5)
ax.set_xlim(0, xmax * 1.18)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["left", "bottom"]].set_linewidth(0.8)
ax.tick_params(axis="both", width=0.7, length=3)
ax.legend(
    handles=[Patch(facecolor=dark, edgecolor="none", label="Immune-mediated")],
    frameon=False, loc="center right", bbox_to_anchor=(0.86, 0.30),
)
fig.subplots_adjust(left=0.31, right=0.97, bottom=0.13, top=0.98)
png = OUT / "supp_fig14_smr_categories_filtered_to_0259_egenes.png"
pdf = OUT / "supp_fig14_smr_categories_filtered_to_0259_egenes.pdf"
fig.savefig(png, dpi=400, bbox_inches="tight", facecolor="white")
fig.savefig(pdf, bbox_inches="tight", facecolor="white")
plt.close(fig)

print(f"SMR rows before eGene filter: {len(results):,}")
print(f"SMR rows after eGene filter:  {len(filtered):,}")
print(f"Rows removed:                  {len(results) - len(filtered):,}")
print(f"Plotted non-MHC gene-trait pairs: {len(plot_pairs):,}")
print(summary[["plot_category", "count", "percent", "immune_mediated"]].to_string(index=False))
print(f"PNG: {png}")
