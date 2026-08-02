cd /humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc

# Step 1: CHR:BP -> rsID lookup
for chr in {1..22}; do
  awk -v c=$chr 'BEGIN{OFS="\t"} {print c":"$4, $2}' \
    GRCh38/plink_files/1000G.EUR.hg38.${chr}.bim
done > inputs/chrpos_to_rsid.tsv

wc -l inputs/chrpos_to_rsid.tsv

# Step 2: HM3 SNP list for --print-snps
for chr in {1..22}; do
  zcat GRCh38/weights/weights.hm3_noMHC.${chr}.l2.ldscore.gz | tail -n +2 | awk '{print $2}'
done > inputs/hm3_snplist.txt

wc -l inputs/hm3_snplist.txt
