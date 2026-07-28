#module load Plink/1.9

#make freq
mkdir -p 1_prepared/tmp/freq
for c in $(seq 1 22); do
  plink --bfile /data/wzhougroup/onek1k/genotype/maf_005/full_genome_chr${c}.maf \
    --freq --out 1_prepared/tmp/freq/chr${c}
done
# concat all .frq files (keep ONE header)
awk 'FNR==1 && NR!=1 {next} {print}' 1_prepared/tmp/freq/chr*.frq > 1_prepared/tmp/allchr.frq




#make all chr into one bim file
cat /data/wzhougroup/onek1k/genotype/maf_005/full_genome_chr{1..22}.maf.bim \
  > 1_prepared/tmp/allchr.bim