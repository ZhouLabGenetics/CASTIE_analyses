genename=$1
cellType=$2
traitType=count
windowsize=1000000

phenofile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/phenotype/adipogenic_pheno_clean.tsv
geneLocationFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/gene_location/adipogenic_gene_location_autosome_clean.tsv

outpath=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step1_output/
i=$(awk -v gene=$genename '$1 == gene {print $3}' $geneLocationFile)

echo "$i"

step1output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/adipogenic/step1_output/
step1prefix=${step1output}${genename}_${cellType}_${traitType}_0.2.5

step1_fitNULLGLMM_qtl.R \
	--useSparseGRMtoFitNULL=FALSE  \
        --useGRMtoFitNULL=FALSE \
        --phenoFile=${phenofile}        \
        --phenoCol=${genename}  \
        --sampleCovarColList=age,sex,genetic_PC1,genetic_PC2,genetic_PC3,genetic_PC4,genetic_PC5,village,cohort  \
        --qCovarColList=village,cohort \
        --sampleIDColinphenoFile=individual \
        --traitType=${traitType} \
        --outputPrefix=${step1prefix}   \
        --skipVarianceRatioEstimation=FALSE  \
        --isRemoveZerosinPheno=FALSE \
        --isCovariateOffset=FALSE  \
        --isCovariateTransform=TRUE  \
        --skipModelFitting=FALSE  \
        --tol=0.00001   \
        --plinkFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/melina_lab/Yi/genotype/pruned/pruned_3000_subset \
        --IsOverwriteVarianceRatioFile=TRUE	\
	--maxiterPCG=10000	\
	--isStoreSigma=TRUE	\
	--tauInit=1,0.1,0	\
	--maxiter=10000	\
	--nThreads=8	\
        --covarColList=age,sex,genetic_PC1,genetic_PC2,genetic_PC3,genetic_PC4,genetic_PC5,village,cohort,PC_1,PC_2,condition1_FFA,condition1_LongTermHypoxia,condition1_LowGlucose  \
	--dynamicCovarColList=age,sex,PC_1,PC_2,condition1_FFA,condition1_LongTermHypoxia,condition1_LowGlucose \
	--offsetCol=log_nCount_RNA

#--traceCVcutoff=0.001
