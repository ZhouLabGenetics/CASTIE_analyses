genename=$1
cellType=$2
traitType=count
windowsize=1000000


phenofile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/phenofile/0430/b_all_0417.tsv
geneLocationFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/genelocationfile/GeneLocations.renamegene2.tsv

i=$(awk -v gene=$genename '$1 == gene {print $3}' $geneLocationFile)

echo "$i"

step1output=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/b_all/0507/step1/
step1prefix=${step1output}${genename}_${cellType}_${traitType}_0.2.5.8

#Rscript /data/wzhougroup/saige_qtl_dynamic/cliu/b_all/step1_fitNULLGLMM_qtl_0.2.3_REtE_EtE_improveCostEff_gridSearch_time.R

/home/unix/liuyijia/.pixi/bin/pixi run \
        --manifest-path=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/SAIGE_QTL_Dynamic_sandwich/pixi.toml \
        Rscript /humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/SAIGE_QTL_Dynamic_sandwich/extdata/step1_fitNULLGLMM_qtl.R  \
        --library=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/methods/install \
	--useSparseGRMtoFitNULL=FALSE  \
        --useGRMtoFitNULL=FALSE \
        --phenoFile=${phenofile}        \
        --phenoCol=${genename}  \
        --sampleCovarColList=age,sex,pc1,pc2,pc3,pc4,pc5,pc6    \
        --sampleIDColinphenoFile=individual \
        --traitType=${traitType} \
        --outputPrefix=${step1prefix}   \
        --skipVarianceRatioEstimation=FALSE  \
        --isRemoveZerosinPheno=FALSE \
        --isCovariateOffset=FALSE  \
        --isCovariateTransform=TRUE  \
        --skipModelFitting=FALSE  \
        --tol=0.00001   \
        --plinkFile=/humgen/atgu1/fin/cliu/projects/dynamicqtl/saige-dynamic/b_all/OneK1K_AllChr_pruned_10k_randomMarkers_forVR_fullsamples \
        --IsOverwriteVarianceRatioFile=TRUE	\
	--maxiterPCG=500	\
	--isStoreSigma=TRUE	\
	--tauInit=1,0.1,0	\
	--maxiter=500	\
	--nThreads=4	\
        --covarColList=age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pf1,pf2,pseudotime,S.Score,G2M.Score \
	--dynamicCovarColList=age,sex,pseudotime,S.Score,G2M.Score \
	--offsetCol=log_cell_read_counts \
        --usePCG=FALSE \
        --isWriteReport=TRUE


rm -f "${step1prefix}_${genename}_subcols_temp"


#--traceCVcutoff=0.001
