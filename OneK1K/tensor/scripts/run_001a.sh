######## mean of raw values

Rscript /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/001_make_bed_from_saige.R \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/fitted/rho_0.25/rep_0001/rho_0.25_final.with_const1.tsv \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz \
  /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/test/rho_0.25/input/rho_0.25.mean.bed.gz \
  --agg mean

####### sum of raw values

Rscript /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/001_make_bed_from_saige.R \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/fitted/rho_0.25/rep_0001/rho_0.25_final.with_const1.tsv \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz \
  /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/test/rho_0.25/input/rho_0.25.sum.bed.gz \
  --agg sum

###### Donor mean of per-cell CPM

Rscript /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/scripts/001_make_bed_from_saige.R \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/sim_results_v8/fitted/rho_0.25/rep_0001/rho_0.25_final.with_const1.tsv \
  /data/wzhougroup/cliu/saige_qtl_dynamic/power/1_prepared/causal_snp_per_gene.tsv.gz \
  /data/wzhougroup/cliu/saige_qtl_dynamic/tensor/test/rho_0.25/input/rho_0.25.mean_cpm.bed.gz \
  --agg mean_cpm
