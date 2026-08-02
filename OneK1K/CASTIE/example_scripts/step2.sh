genename=$1
cellType=$2
traitType=count
windowsize=1000000

geneLocationFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/genelocationfile/GeneLocations.renamegene2.tsv
outpath=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/b_all/0507/step2/
i=$(awk -v gene=$genename '$1 == gene {print $3}' $geneLocationFile)
echo "$i"

groupFile=${outpath}Gene_${genename}_${windowsize}.grp
regionFilewithname=${outpath}Gene_${genename}_${windowsize}.region
regionFile=${outpath}Gene_${genename}_${windowsize}.region.noname

awk -v gene="$genename" -v windowsize="$windowsize" '
$1 == gene {print $3, $4 - windowsize, $5 + windowsize}
' $geneLocationFile > ${regionFilewithname}

awk '{print $1, $2, $3}' ${regionFilewithname} > ${regionFile}

step1output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/b_all/0507/step1/
step1prefix=${step1output}${genename}_${cellType}_${traitType}_0.2.5.8

step2output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/b_all/0507/step2/
step2prefix=${step2output}${genename}_${cellType}_${traitType}_saigeqtl_cis_window_${windowsize}.singleVar_ge_SAIGEQTL_0.2.5.8.txt

#cd /data/wzhougroup/cliu/saige_qtl_dynamic/
#export R_LIBS_USER=/app/.pixi/envs/default/lib/R/library

/home/unix/liuyijia/.pixi/bin/pixi run \
    --manifest-path=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/SAIGE_QTL_Dynamic_sandwich/pixi.toml \
    Rscript /humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/SAIGE_QTL_Dynamic_sandwich/extdata/step2_tests_qtl.R \
    --library=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/install \
    --bedFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.3/plink_files/full_genome_chr${i}.bed \
    --bimFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.3/plink_files/full_genome_chr${i}.bim \
    --famFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/0.2.3/plink_files/full_genome_chr${i}.fam  \
    --SAIGEOutputFile=${step2prefix} \
    --chrom=${i} \
    --minMAF=0.05 \
    --minMAC=5 \
    --LOCO=FALSE \
    --GMMATmodelFile=${step1prefix}.rda \
    --SPAcutoff=2 \
    --varianceRatioFile=${step1prefix}.varianceRatio.txt \
    --markers_per_chunk=1000 \
    --rangestoIncludeFile=${regionFile} \
    --pval_cutoff_for_gxe=1 \
    --is_permute_e=FALSE \
    --is_permute_ginge=FALSE \
    --pval_cutoff_for_fastTest=1 \
    --output_format=txt
    