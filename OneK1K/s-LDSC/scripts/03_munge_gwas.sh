cd /humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc
PYTHON=/broad/software/free/Linux/redhat_7_x86_64/pkgs/anaconda3_2022.10/bin/python
mkdir -p logs/munge

for trait in $(cat inputs/immune_blood_gwas_list.txt); do
  fmt_file=munged_gwas/formatted/${trait}.tsv
  if [ ! -f "$fmt_file" ]; then
    echo "SKIP (no formatted file): $trait"
    continue
  fi
  if [ -f munged_gwas/${trait}.sumstats.gz ]; then
    echo "Already done: $trait"
    continue
  fi
  echo "=== $trait ==="
  $PYTHON ldsc/munge_sumstats.py \
    --sumstats $fmt_file \
    --out munged_gwas/${trait} \
    --merge-alleles inputs/w_hm3.snplist \
    --a1 A1 --a2 A2 \
    --p P \
    --signed-sumstats BETA,0 \
    --N-col N \
    > logs/munge/${trait}.log 2>&1
done

echo "All done."
