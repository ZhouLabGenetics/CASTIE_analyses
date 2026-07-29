in=/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/test/rho_0.25/input/rho_0.25.mean_cpm.bed.gz
out=/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/test/rho_0.25/input/rho_0.25.mean_cpm.sorted.bed.gz
# keep header as the first line, sort the rest, then gzip
( zcat "$in" | head -n 1
  zcat "$in" | tail -n +2 | sort -k1,1V -k2,2n -k3,3n
) | gzip -c > "$out"


in=/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/input/rho_1.bed.gz
out=/data/wzhougroup/cliu/saige_qtl_dynamic/tensor/0320/rho_1/rep_0001/input/rho_1.sorted.bed.gz
# keep header as the first line, sort the rest, then gzip
( zcat "$in" | head -n 1
  zcat "$in" | tail -n +2 | sort -k1,1V -k2,2n -k3,3n
) | gzip -c > "$out"