#!/usr/bin/env python3
"""
06_generate_smr_jobs.py
-----------------------
Generates all SMR job scripts and a master SGE submission script.

Job structure:
  - One job per: cell_type × context × GWAS_chunk (10 traits)
  - Each job runs SMR for ALL eGenes (via --besd-flist) × 10 GWAS traits
  - Results written per gene per GWAS trait

Job array pattern (matches your existing submit style):
  - Each job is a bash script
  - Jobs listed in a .job file
  - SGE array script reads line SGE_TASK_ID and runs it

Usage:
    python 06_generate_smr_jobs.py \
        --cell_type b_all \
        --context main \
        --config config.yaml

    # Or generate for all cell types and contexts:
    python 06_generate_smr_jobs.py --all --config config.yaml
"""

import argparse
import glob
import logging
import math
import os
import sys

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
# Helper: get all contexts for a cell type (main + context-specific)
# ---------------------------------------------------------------------------

def get_all_contexts(config: dict, cell_type: str) -> list:
    contexts = ["main"] + config["cell_types"][cell_type]["contexts"]
    return contexts


# ---------------------------------------------------------------------------
# Helper: get eGene list for cell type + context
# ---------------------------------------------------------------------------

def get_egene_list(config: dict, cell_type: str, context: str) -> list:
    egene_dir = config["cell_types"][cell_type]["egene_dir"]
    if context == "main":
        fname = config["egene_filename"]["main"]
    else:
        fname = config["egene_filename"]["context_template"].format(context=context)
    fpath = os.path.join(egene_dir, fname)
    if not os.path.exists(fpath):
        log.warning(f"eGene list not found: {fpath}")
        return []
    with open(fpath) as f:
        return [line.strip() for line in f if line.strip()]


# ---------------------------------------------------------------------------
# Helper: get GWAS files and chunk them
# ---------------------------------------------------------------------------

def get_gwas_chunks(config: dict) -> list:
    """
    Returns list of lists — each sublist is one chunk of GWAS cleaned files.
    """
    cleaned_dir  = config["gwas"]["cleaned_dir"]
    chunk_size   = config["gwas"]["chunk_size"]
    gwas_files   = sorted(glob.glob(os.path.join(cleaned_dir, "*.ma")))

    if not gwas_files:
        log.error(f"No cleaned GWAS files found in {cleaned_dir}")
        return []

    chunks = []
    for i in range(0, len(gwas_files), chunk_size):
        chunks.append(gwas_files[i:i + chunk_size])

    log.info(f"Found {len(gwas_files)} GWAS files → {len(chunks)} chunks of {chunk_size}")
    return chunks


# ---------------------------------------------------------------------------
# Write besd flist for a cell type × context
# ---------------------------------------------------------------------------

def write_besd_flist(config: dict, cell_type: str, context: str, genes: list) -> str:
    """
    Write a file listing all BESD prefixes for SMR --besd-flist.
    Returns path to flist file.
    """
    besd_dir  = os.path.join(config["output_dir"], cell_type, "besd", context)
    flist_dir = os.path.join(config["output_dir"], cell_type, "besd")
    os.makedirs(flist_dir, exist_ok=True)

    flist_path = os.path.join(flist_dir, f"{cell_type}_{context}_besd.flist")

    found = []
    missing = []
    for gene in genes:
        besd_prefix = os.path.join(besd_dir, gene)
        if os.path.exists(besd_prefix + ".besd"):
            found.append(besd_prefix)
        else:
            missing.append(gene)

    if missing:
        log.warning(f"  {cell_type}/{context}: {len(missing)} genes missing BESD files")

    with open(flist_path, "w") as f:
        f.write("\n".join(found) + "\n")

    log.info(f"  Written flist: {flist_path} ({len(found)} genes)")
    return flist_path


# ---------------------------------------------------------------------------
# Calculate --peqtl-smr threshold per cell type x context
# = top SNP p-value of the weakest eGene (max of per-gene min p-values)
# ---------------------------------------------------------------------------

def calc_peqtl_smr(config: dict, cell_type: str, context: str) -> float:
    """
    For each gene, find its minimum P value (= top eQTL p-value).
    Return the maximum across genes = weakest eGene's top eQTL p-value.
    This matches the approach: use weakest eGene still under FDR<5% threshold.
    """
    import gzip
    lifted_file = os.path.join(
        config["output_dir"], cell_type, "lifted",
        f"{cell_type}_{context}_hg38.tsv.gz"
    )
    if not os.path.exists(lifted_file):
        log.warning(f"  Lifted file not found for {cell_type}/{context} — using default peqtl-smr 5e-8")
        return 5e-8

    gene_minp = {}
    with gzip.open(lifted_file, "rt") as f:
        header = f.readline().strip().split("\t")
        p_idx   = header.index("P")
        gene_idx = header.index("gene")
        for line in f:
            parts = line.strip().split("\t")
            gene = parts[gene_idx]
            try:
                p = float(parts[p_idx])
            except ValueError:
                continue
            if gene not in gene_minp or p < gene_minp[gene]:
                gene_minp[gene] = p

    if not gene_minp:
        return 5e-8

    threshold = max(gene_minp.values())
    log.info(f"  peqtl-smr threshold for {cell_type}/{context}: {threshold:.2e} ({len(gene_minp)} genes)")
    return threshold


# ---------------------------------------------------------------------------
# Write one SMR job script (one chunk of GWAS traits)
# ---------------------------------------------------------------------------

def write_smr_job(
    config: dict,
    cell_type: str,
    context: str,
    chunk_idx: int,
    gwas_chunk: list,
    peqtl_smr: float,
    job_dir: str,
    log_dir: str,
) -> str:
    """
    Write a bash script that runs SMR for all genes × one GWAS chunk.
    Uses merged BESD (--beqtl-summary) per cell type × context.
    Includes skip-if-exists logic matching your old pipeline.
    Returns path to job script.
    """
    smr_bin   = config["smr_bin"]
    ld_lib    = config["smr_ld_library_path"]
    plink_ref = config["reference"]["plink_hg38_merged"]
    besd_prefix = os.path.join(
        config["output_dir"], cell_type, "besd", context,
        f"{cell_type}_{context}"
    )
    out_base  = os.path.join(
        config["output_dir"], cell_type, "smr_results", context
    )
    os.makedirs(out_base, exist_ok=True)

    job_path = os.path.join(job_dir, f"{cell_type}_{context}_chunk{chunk_idx:03d}.sh")

    lines = [
        "#!/bin/bash",
        f"# SMR job: {cell_type} | {context} | GWAS chunk {chunk_idx}",
        f"# peqtl-smr threshold: {peqtl_smr:.2e}",
        f"",
        f"export LD_LIBRARY_PATH={ld_lib}:$LD_LIBRARY_PATH",
        f"SMR={smr_bin}",
        f"PLINK={plink_ref}",
        f"BEQTL={besd_prefix}",
        f"OUTDIR={out_base}",
        f"",
        f"mkdir -p $OUTDIR",
        f"",
    ]

    for gwas_file in gwas_chunk:
        trait      = os.path.basename(gwas_file).replace(".ma", "")
        out_prefix = os.path.join("$OUTDIR", trait)
        lines += [
            f"# GWAS: {trait}",
            f"# Skip if already done",
            f'if [ -s "{out_prefix}.smr" ]; then',
            f'    echo "Skip (exists): {trait}"',
            f"else",
            f"    $SMR \\",
            f"        --bfile $PLINK \\",
            f"        --gwas-summary {gwas_file} \\",
            f"        --beqtl-summary $BEQTL \\",
            f"        --out {out_prefix} \\",
            f"        --peqtl-smr {peqtl_smr:.2e} \\",
            f"        --peqtl-heidi 1.57e-3 \\",
            f"        --cis-wind 1000 \\",
            f"        --heidi-min-m 3 \\",
            f"        --heidi-max-m 20 \\",
            f"        --thread-num 1",
            f"fi",
            f"",
        ]

    with open(job_path, "w") as f:
        f.write("\n".join(lines))
    os.chmod(job_path, 0o755)

    return job_path


# ---------------------------------------------------------------------------
# Write SGE array submit script (matches your existing pattern)
# ---------------------------------------------------------------------------

def write_sge_array_script(
    config: dict,
    cell_type: str,
    context: str,
    job_list_path: str,
    n_jobs: int,
    sub_scripts_dir: str,
    log_dir: str,
) -> str:
    """
    Write SGE array script matching your existing submit pattern.
    """
    script_path = os.path.join(
        sub_scripts_dir, f"submit_{cell_type}_{context}_smr.sh"
    )
    memory  = config["cluster"]["memory_smr"]
    runtime = config["cluster"]["runtime_smr"]
    ld_lib  = config["smr_ld_library_path"]

    lines = [
        "#!/bin/bash",
        f"#$ -pe smp 1 -R y -binding linear:1",
        f"#$ -l h_rt={runtime},h_vmem={memory}",
        f"#$ -o {log_dir}",
        f"#$ -e {log_dir}",
        f"#$ -t 1-{n_jobs}",
        f"",
        f"source /broad/software/scripts/useuse",
        f"reuse {config['cluster']['reuse_token']}",
        f"use {config['cluster']['plink_token']}",
        f"export PYTHONPATH={config['cluster']['pythonpath']}:$PYTHONPATH",
        f"export LD_LIBRARY_PATH={ld_lib}:$LD_LIBRARY_PATH",
        f"",
        f"i=$SGE_TASK_ID",
        f"joblist={job_list_path}",
        f'declare -a FILES=(`cat $joblist`)',
        f'eachjob=${{FILES[$((i-1))]}}',
        f"",
        f"/bin/time -o {log_dir}/run.${{SGE_TASK_ID}}.runinfo.txt -v bash ${{eachjob}}",
    ]

    with open(script_path, "w") as f:
        f.write("\n".join(lines))
    os.chmod(script_path, 0o755)

    return script_path


# ---------------------------------------------------------------------------
# Generate jobs for one cell type × context
# ---------------------------------------------------------------------------

def generate_for_context(config: dict, cell_type: str, context: str) -> None:
    log.info(f"Generating SMR jobs: {cell_type} | {context}")

    sub_scripts_dir = config["cluster"]["sub_scripts_dir"]
    log_dir         = config["cluster"]["logdir"]
    job_dir         = os.path.join(sub_scripts_dir, cell_type, context)
    os.makedirs(job_dir,         exist_ok=True)
    os.makedirs(log_dir,         exist_ok=True)

    # ---- eGenes ----
    genes = get_egene_list(config, cell_type, context)
    if not genes:
        log.warning(f"  No eGenes found for {cell_type}/{context} — skipping")
        return
    log.info(f"  {len(genes)} eGenes")

    # ---- Check merged BESD exists ----
    besd_prefix = os.path.join(
        config["output_dir"], cell_type, "besd", context,
        f"{cell_type}_{context}"
    )
    if not os.path.exists(besd_prefix + ".besd"):
        log.error(f"  Merged BESD not found: {besd_prefix}.besd")
        log.error(f"  Run 03_make_besd.py first for {cell_type}/{context}")
        return
    log.info(f"  Merged BESD: {besd_prefix}.besd")

    # ---- GWAS chunks ----
    gwas_chunks = get_gwas_chunks(config)
    if not gwas_chunks:
        log.error("No GWAS chunks found — run 04_clean_gwas.py first")
        return

    # ---- Calculate peqtl-smr threshold ----
    peqtl_smr = 1.0  # use 1 to let eGene list control gene filtering, not p-value threshold

    # ---- Write job scripts ----
    job_paths = []
    for chunk_idx, gwas_chunk in enumerate(gwas_chunks):
        job_path = write_smr_job(
            config, cell_type, context,
            chunk_idx, gwas_chunk,
            peqtl_smr, job_dir, log_dir,
        )
        job_paths.append(job_path)

    # ---- Write job list file ----
    job_list_path = os.path.join(
        sub_scripts_dir, f"{cell_type}_{context}_smr.job"
    )
    with open(job_list_path, "w") as f:
        f.write("\n".join(job_paths) + "\n")

    log.info(f"  Written {len(job_paths)} job scripts → {job_list_path}")

    # ---- Write SGE array submit script ----
    sge_script = write_sge_array_script(
        config, cell_type, context,
        job_list_path, len(job_paths),
        sub_scripts_dir, log_dir,
    )
    log.info(f"  Written SGE script → {sge_script}")
    log.info(f"  Submit with: qsub {sge_script}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Generate SMR jobs")
    parser.add_argument("--cell_type", help="e.g. b_all")
    parser.add_argument("--context",   help="e.g. main | age")
    parser.add_argument("--all",       action="store_true", help="Generate for all cell types and contexts")
    parser.add_argument("--config",    required=True)
    args = parser.parse_args()

    if not args.all and not (args.cell_type and args.context):
        log.error("Specify --all or both --cell_type and --context")
        sys.exit(1)

    config = load_config(args.config)

    if args.all:
        for cell_type in config["cell_types"]:
            contexts = get_all_contexts(config, cell_type)
            if not contexts:
                continue
            for context in contexts:
                generate_for_context(config, cell_type, context)
    else:
        generate_for_context(config, args.cell_type, args.context)

    log.info("Job generation complete!")
    log.info("Submit all jobs with:")
    log.info(f"  for f in {config['cluster']['sub_scripts_dir']}submit_*_smr.sh; do qsub $f; done")


if __name__ == "__main__":
    main()