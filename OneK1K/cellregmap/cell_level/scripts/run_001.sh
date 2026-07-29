#run 001 with one test 

Rscript /data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/scripts/001_make_y_per_gene_reordered.R \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/logobs/rho_0/rep_0002/rho_0_final.tsv \
  barcode \
  /data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs/cell_order_barcodes.txt \
  /data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/rho_0/rep_0002/inputs/y_per_gene_reordered \
  $(cat /data/wzhougroup/cliu/saige_qtl_dynamic/power/scripts/genes_sim_500_sorted.txt)



##### loop through the rest ###########

#!/usr/bin/env bash

in_base="/data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/logobs"
out_base="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/scripts/001_make_y_per_gene_reordered.R"
barcode_col="barcode"
cell_order="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0315/shared_inputs/cell_order_barcodes.txt"
gene_file="/data/wzhougroup/cliu/saige_qtl_dynamic/power/scripts/genes_sim_500_sorted.txt"

mapfile -t genes < "$gene_file"

for rho in 0 0.25 0.5 0.75 1; do
  rho_name="rho_$rho"
  rho_dir="$in_base/$rho_name"
  [ -d "$rho_dir" ] || continue

  for rep_dir in "$rho_dir"/rep_*; do
    [ -d "$rep_dir" ] || continue
    rep_name=$(basename "$rep_dir")

    # skip the one you already ran
    if [ "$rho_name" = "rho_0" ] && [ "$rep_name" = "rep_0001" ]; then
      echo "Skipping $rho_name / $rep_name"
      continue
    fi

    infile="$rep_dir/${rho_name}_final.tsv"
    outdir="$out_base/$rho_name/$rep_name/inputs/y_per_gene_reordered"

    if [ ! -f "$infile" ]; then
      echo "Skipping $rho_name / $rep_name : missing $infile"
      continue
    fi

    mkdir -p "$outdir"

    echo "Running $rho_name / $rep_name"

    Rscript "$script" \
      "$infile" \
      "$barcode_col" \
      "$cell_order" \
      "$outdir" \
      "${genes[@]}"
  done
done

echo "Done."