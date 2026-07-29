WORK=/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/rho_0/rep_0001
BASE=/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/rho_0/rep_0001
W=/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs/W_fixed.txt
C=/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/shared_inputs/C_2contexts.txt
SIF=/data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap_v0.0.3.sif

GENE=RPL37A

cd "$WORK"

/usr/bin/time -o "runtime_${GENE}.txt" -v \
  singularity exec \
    --bind "$WORK:/work" \
    --bind /data:/data \
    "$SIF" \
  bash -lc "cd /work && /usr/local/bin/python3.8 -u /data/wzhougroup/cliu/saige_qtl_dynamic/cellregmap/0322/scripts/003_run_one_gene_interaction.py \
    --gene '${GENE}' \
    --base '${BASE}' \
    --w '${W}' \
    --c '${C}' \
    --out 'result_${GENE}.tsv'"
