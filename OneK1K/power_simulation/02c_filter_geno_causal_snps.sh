cd /data/wzhougroup/cliu/saige_qtl_dynamic/power

mkdir -p 1_prepared/tmp/bed_by_chr

for c in $(seq 1 22); do
  snpfile="1_prepared/tmp/causal_by_chr/chr${c}.snps"
  [ -s "$snpfile" ] || continue

  plink --bfile /data/wzhougroup/onek1k/genotype/maf_005/full_genome_chr${c}.maf \
    --extract "$snpfile" \
    --make-bed \
    --out 1_prepared/tmp/bed_by_chr/chr${c}.sim
done


######################step2

cd /data/wzhougroup/cliu/saige_qtl_dynamic/power

# pick the first subset as base
base=$(ls 1_prepared/tmp/bed_by_chr/chr*.sim.bed | head -n 1 | sed 's/\.bed$//')

# remaining subsets become a merge-list (prefixes only, no extension)
ls 1_prepared/tmp/bed_by_chr/chr*.sim.bed | sed '1d' | sed 's/\.bed$//' > 1_prepared/tmp/merge_list.txt

plink --bfile "$base" \
  --merge-list 1_prepared/tmp/merge_list.txt \
  --make-bed \
  --out 1_prepared/genotypes_sim_405
