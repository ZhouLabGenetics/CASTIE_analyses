#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320"
geno_prefix="/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/genotypes_sim_fromtruth"
sif="/data/wzhougroup/cliu/saige_qtl_dynamic/tensorqtl_latest.sif"

for rho_dir in "$base_dir"/rho_*; do
  [ -d "$rho_dir" ] || continue
  rho_name=$(basename "$rho_dir")

  for rep_dir in "$rho_dir"/rep_*; do
    [ -d "$rep_dir" ] || continue

    rep_name=$(basename "$rep_dir")
    input_dir="$rep_dir/input"
    output_dir="$rep_dir/output"

    [ -d "$input_dir" ] || continue
    mkdir -p "$output_dir"

    bed_file="$input_dir/${rho_name}.sorted.bed.gz"
    cov_file="$input_dir/${rho_name}.covariates.tsv"
    int_file="$input_dir/${rho_name}.interaction.tsv"

    if [ ! -f "$bed_file" ]; then
      echo "Skipping $rho_name / $rep_name : missing $bed_file"
      continue
    fi
    if [ ! -f "$cov_file" ]; then
      echo "Skipping $rho_name / $rep_name : missing $cov_file"
      continue
    fi
    if [ ! -f "$int_file" ]; then
      echo "Skipping $rho_name / $rep_name : missing $int_file"
      continue
    fi

    echo "Running TensorQTL for $rho_name / $rep_name"

    singularity exec --cleanenv \
      --bind /data/wzhougroup:/data/wzhougroup \
      "$sif" \
      python3 -m tensorqtl \
        "$geno_prefix" \
        "$bed_file" \
        "$rho_name" \
        --covariates "$cov_file" \
        --interaction "$int_file" \
        --mode cis_nominal \
        -o "$output_dir"
  done
done

echo "Done."

##################### for donor level test one rep
#!/usr/bin/env bash

base_dir="/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/"
geno_prefix="/data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/genotypes_sim_fromtruth"
sif="/data/wzhougroup/cliu/saige_qtl_dynamic/tensorqtl_latest.sif"

input_dir="$base_dir/input"
output_dir="$base_dir/output"
rho_name="rho_1"

bed_file="$input_dir/${rho_name}.sorted.bed.gz"
cov_file="$input_dir/${rho_name}.covariates.tsv"
int_file="$input_dir/${rho_name}.interaction.tsv"

mkdir -p "$output_dir"

singularity exec --cleanenv \
  --bind /data/wzhougroup:/data/wzhougroup \
  "$sif" \
  python3 -m tensorqtl \
    "$geno_prefix" \
    "$bed_file" \
    "$rho_name" \
    --covariates "$cov_file" \
    --interaction "$int_file" \
    --mode cis_nominal \
    -o "$output_dir"