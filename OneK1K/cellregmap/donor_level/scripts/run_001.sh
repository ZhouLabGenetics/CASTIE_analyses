in_base="/data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/logobs/donor_level/"
out_base="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/scripts/001_make_y_per_gene_reordered.R"
barcode_col="barcode"
cell_order="/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs/cell_order_barcodes.txt"
gene_file="/data/wzhougroup/cliu/saige_qtl_dynamic/power/scripts/genes_sim_500_sorted.txt"

mapfile -t genes < "$gene_file"

for rho in 0 0.25 0.5 0.75 1; do
  rho_name="rho_$rho"
  rho_dir="$in_base/$rho_name"
  [ -d "$rho_dir" ] || continue

  for rep in $(seq -w 1 6); do
    rep_name="rep_$rep"
    rep_dir="$rho_dir/$rep_name"
    [ -d "$rep_dir" ] || continue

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
