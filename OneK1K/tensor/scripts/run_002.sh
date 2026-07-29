#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/"
meta="/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.sorted.tsv"
rscript_cov="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/002_make_covariates.R"

for rho_dir in "$base_dir"/rho_*; do
  [ -d "$rho_dir" ] || continue
  rho_name=$(basename "$rho_dir")   # e.g. rho_0

  for rep_dir in "$rho_dir"/rep_*; do
    [ -d "$rep_dir" ] || continue
    input_dir="$rep_dir/input"
    [ -d "$input_dir" ] || continue

    bed_file="$input_dir/${rho_name}.sorted.bed.gz"
    out_file="$input_dir/${rho_name}.covariates.tsv"

    if [ ! -f "$bed_file" ]; then
      echo "Skipping $input_dir : missing $bed_file"
      continue
    fi

    echo "Processing $rho_name / $(basename "$rep_dir")"

    Rscript "$rscript_cov" \
      --meta "$meta" \
      --group individual \
      --mean pf1,pf2 \
      --first age,sex,pc1,pc2,pc3,pc4,pc5,pc6 \
      --bed "$bed_file" \
      --out "$out_file"
  done
done

echo "Done."

################### for donor level test one rep

#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/"
meta="/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.sorted.tsv"
rscript_cov="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/002_make_covariates.R"

input_dir="$base_dir/input"
rho_name="rho_1"

bed_file="$input_dir/${rho_name}.sorted.bed.gz"
out_file="$input_dir/${rho_name}.covariates.tsv"

Rscript "$rscript_cov" \
  --meta "$meta" \
  --group individual \
  --mean pf1,pf2 \
  --first age,sex,pc1,pc2,pc3,pc4,pc5,pc6 \
  --bed "$bed_file" \
  --out "$out_file"


