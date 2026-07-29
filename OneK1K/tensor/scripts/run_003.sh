#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0314"
meta="/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.tsv"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/003_make_interaction.R"

for rho_dir in "$base_dir"/rho_*; do
  [ -d "$rho_dir" ] || continue
  rho_name=$(basename "$rho_dir")   # e.g. rho_0, rho_0.5, rho_1

  for rep_dir in "$rho_dir"/rep_*; do
    [ -d "$rep_dir" ] || continue
    input_dir="$rep_dir/input"
    [ -d "$input_dir" ] || continue

    bed_file="$input_dir/${rho_name}.sorted.bed.gz"
    out_file="$input_dir/${rho_name}.interaction.tsv"

    if [ ! -f "$bed_file" ]; then
      echo "Skipping $(basename "$rep_dir"): missing $bed_file"
      continue
    fi

    echo "Processing $rho_name / $(basename "$rep_dir")"

    Rscript "$script" \
      --bed "$bed_file" \
      --meta "$meta" \
      --group individual \
      --interaction pseudotime,S.Score,G2M.Score \
      --mean pseudotime,S.Score,G2M.Score \
      --out "$out_file"
  done
done

echo "Done."

################### for donor level test one rep

#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/"
meta="/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.tsv"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/003_make_interaction.R"

input_dir="$base_dir/input"
rho_name="rho_1"

bed_file="$input_dir/${rho_name}.sorted.bed.gz"
out_file="$input_dir/${rho_name}.interaction.tsv"

Rscript "$script" \
  --bed "$bed_file" \
  --meta "$meta" \
  --group individual \
  --interaction age,sex \
  --first age,sex  \
  --out "$out_file"


  ########### donor level loop

  #!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320"
meta="/data/wzhougroup/cliu/saige_qtl_dynamic/power/B_all_meta.tsv"
script="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/003_make_interaction.R"

for rho_dir in "$base_dir"/rho_*; do
  [ -d "$rho_dir" ] || continue
  rho_name=$(basename "$rho_dir")   # e.g. rho_0, rho_0.5, rho_1

  for rep_dir in "$rho_dir"/rep_*; do
    [ -d "$rep_dir" ] || continue
    input_dir="$rep_dir/input"
    [ -d "$input_dir" ] || continue

    bed_file="$input_dir/${rho_name}.sorted.bed.gz"
    out_file="$input_dir/${rho_name}.interaction.tsv"

    if [ ! -f "$bed_file" ]; then
      echo "Skipping $(basename "$rep_dir"): missing $bed_file"
      continue
    fi

    echo "Processing $rho_name / $(basename "$rep_dir")"

    Rscript "$script" \
      --bed "$bed_file" \
      --meta "$meta" \
      --group individual \
      --interaction age,sex\
      --first age,sex \
      --out "$out_file"
  done
done

echo "Done."