genename=$1
cellType=$2
traitType=count
windowsize=1000000

#geneLocationFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/gene_location/adipogenic_gene_location_autosome_clean.tsv
geneLocationFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/gene_location/adipogenic_gene_location_autosome_clean2.tsv
outpath=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step2_output/

i=$(awk -v gene=$genename '$1 == gene {print $3}' $geneLocationFile)

echo "$i"

groupFile=${outpath}Gene_${genename}_${windowsize}.grp
regionFilewithname=${outpath}Gene_${genename}_${windowsize}.region
regionFile=${outpath}Gene_${genename}_${windowsize}.region.noname

#awk -v gene=$genename '$1 == gene {print $3, $4, $5}' $geneLocationFile > ${regionFilewithname} #christiana added this line for debug0123

awk -v gene="$genename" -v windowsize="$windowsize" '
$1 == gene {print $3, $4 - windowsize, $5 + windowsize}
' $geneLocationFile > ${regionFilewithname} #christiana added this line for debug 0211

#awk '{print $2" "$3" "$4}' ${regionFilewithname} > ${regionFile}
awk '{print $1, $2, $3}' ${regionFilewithname} > ${regionFile} #christiana added this line for debug0123

step1output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step1_output/
step1prefix=${step1output}${genename}_${cellType}_${traitType}_0.2.5

#regionFile=./test_region.txt

step2output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step2_output/
step2prefix=${step2output}${genename}_${cellType}_${traitType}_saigeqtl_cis_window_${windowsize}.singleVar.txt_ge_SAIGEQTL_0.2.5

step2_tests_qtl.R \
        --bedFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/genotype/raw/merged_plink_UUID_chr_filtered_donors_subset.bed \
        --bimFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/genotype/raw/merged_plink_UUID_chr_filtered_donors_subset.bim \
        --famFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/genotype/raw/merged_plink_UUID_chr_filtered_donors_subset.fam \
        --SAIGEOutputFile=${step2prefix} \
        --minMAF=0.01 \
        --minMAC=5 \
        --LOCO=FALSE \
        --GMMATmodelFile=${step1prefix}.rda \
        --SPAcutoff=2 \
        --varianceRatioFile=${step1prefix}.varianceRatio.txt \
        --markers_per_chunk=1000 \
	--rangestoIncludeFile=${regionFile} \
	--pval_cutoff_for_gxe=1 \
	--is_permute_e=FALSE \
        --is_permute_ginge=FALSE
	



	#--rangestoIncludeFile=./test_region.txt	\
        #--rangestoIncludeFile=${regionFile}	\
	#--groupFile=${groupFile}        \
        #--annotation_in_groupTest=null  \
        #--maxMAF_in_groupTest=0.5   \
        #--minMAF_in_groupTest_Exclude=0       \
        #--is_single_in_groupTest=FALSE  \
        #--is_equal_weight_in_groupTest=TRUE    \
        #--groups_per_chunk=1    \
        #--weights.beta="1;25"
