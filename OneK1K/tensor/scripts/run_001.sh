Rscript /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/001_make_bed_from_saige.R \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/logobs/donor_level/rho_1/rep_0001/rho_1_final.tsv \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz \
  /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/input/rho_1.bed.gz

# loop all
#!/usr/bin/env bash

sim_root="/data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/logobs/donor_level"
truth="/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz"
out_root="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/001_make_bed_from_saige.R"

for rho_dir in "$sim_root"/rho_*; do
  rho_name=$(basename "$rho_dir")

  for rep_dir in "$rho_dir"/rep_*; do
    rep_name=$(basename "$rep_dir")

    final_tsv="$rep_dir/${rho_name}_final.tsv"
    out_dir="$out_root/$rho_name/$rep_name/input"
    out_bed="$out_dir/${rho_name}.bed.gz"

    mkdir -p "$out_dir"

    Rscript "$script" \
      "$final_tsv" \
      "$truth" \
      "$out_bed"
  done
done