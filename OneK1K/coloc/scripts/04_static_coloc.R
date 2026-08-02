#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table); library(coloc)
options(warn=1)

# STATIC (main-effect) coloc for the 264 dynamic-coloc loci.
# For each (gene, gwas, cell_type) where the *interaction* eQTL colocalized,
# run coloc on the MAIN-effect eQTL (context=main) in the same window.
# Deliverable: how many fail to colocalize statically (PP.H4_static < 0.8)
# or have no significant main eQTL -> recovered only via context-dependent eQTL.

BASE_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
ESD_ROOT  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/finngen_ukb_meta_results"
GWAS_DIRS <- list(finngen="/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/meta_cleaned",
                  blood_lipid="/humgen/atgu1/fin/cliu/projects/dynamicqtl/smr/results/gwas/blood_lipid_hg38")
MANIFESTS <- list(finngen=file.path(BASE_DIR,"inputs/static_manifest_finngen.tsv"),
                  blood_lipid=file.path(BASE_DIR,"inputs/static_manifest_blood_lipid.tsv"))
MANIFEST_FILE <- file.path(BASE_DIR,"inputs/FinnGen_R12_UKBB_meta_mapping.tsv")
EQTL_N <- 981L; WINDOW_KB <- 1000L; win <- WINDOW_KB*1000L
P1<-1e-4; P2<-1e-4; P12<-1e-5
TRAITS_PER_JOB <- 10L
PARTS_DIR <- file.path(BASE_DIR,"results/static_parts")
dir.create(PARTS_DIR, showWarnings=FALSE, recursive=TRUE)

# array-task handling: Rscript 04.R count | <k> | (SGE_TASK_ID)
.args <- commandArgs(trailingOnly=TRUE)
.env  <- suppressWarnings(as.integer(Sys.getenv("SGE_TASK_ID", unset="")))
.task <- NA_integer_
if (length(.args)>=1 && .args[1]!="count") .task <- as.integer(.args[1])
if (is.na(.task) && !is.na(.env)) .task <- .env

# trait-type lookup
manf <- fread(MANIFEST_FILE)
num0 <- function(x){x<-as.numeric(x); fifelse(is.na(x),0,x)}
manf[,tc:=num0(fg_n_cases)+num0(ukbb_n_cases)]; manf[,tk:=num0(fg_n_controls)+num0(ukbb_n_controls)]
manf[,trait_type:=fifelse(tk==0,"quant","cc")]
manf[,s_val:=fifelse(trait_type=="cc",tc/(tc+tk),NA_real_)]; manf[,n_quant:=fifelse(trait_type=="quant",tc,NA_real_)]
lu <- manf[,.(phenocode,trait_type,s_val,n_quant)]; setkey(lu,phenocode)

# Combine manifests, process in TRAIT order so each GWAS .ma is loaded once and
# we keep only the current trait's GWAS in memory (bounded RAM — avoids OOM).
tg_all <- rbindlist(lapply(names(MANIFESTS), function(ds){
  mf<-MANIFESTS[[ds]]; if(!file.exists(mf)){warning("no manifest ",mf);return(NULL)}
  t<-fread(mf); t[,dataset:=ds]; t
}), use.names=TRUE, fill=TRUE)
setorder(tg_all, dataset, gwas_trait)

# unique traits drive the array; each task handles a block of TRAITS_PER_JOB
traits <- unique(tg_all[, .(dataset, gwas_trait)])
setorder(traits, dataset, gwas_trait)
n_tasks <- ceiling(nrow(traits)/TRAITS_PER_JOB)
if (length(.args)>=1 && .args[1]=="count") { cat(n_tasks,"\n"); quit(save="no") }
if (!is.na(.task) && .task>=1 && .task<=n_tasks) {
  lo<-(.task-1L)*TRAITS_PER_JOB+1L; hi<-min(.task*TRAITS_PER_JOB,nrow(traits))
  mytr <- traits[lo:hi]
  tg_all <- tg_all[mytr, on=.(dataset,gwas_trait)]
  cat(sprintf("=== task %d/%d: traits %d-%d (%d loci) ===\n",.task,n_tasks,lo,hi,nrow(tg_all)))
} else {
  cat(sprintf("=== serial: all %d loci ===\n", nrow(tg_all)))
}

gcache <- list(); cur_trait <- ""; out <- list()
{
  for (i in seq_len(nrow(tg_all))) {
    r<-tg_all[i]; dataset<-r$dataset; gene<-r$eGene; gwas_id<-r$gwas_trait; cell<-r$cell_type; chr<-r$chr; bp<-r$topSNP_bp
    if (gwas_id != cur_trait) { gcache <- list(); cur_trait <- gwas_id }  # drop previous trait's GWAS
    rec <- list(gene=gene,gwas=gwas_id,cell_type=cell,dataset=dataset,
                main_esd=FALSE,min_p_eqtl=NA_real_,nsnp=NA_integer_,PP.H4_static=NA_real_,PP.H3_static=NA_real_,
                static_top_snp=NA_character_,static_top_pp=NA_real_)
    # main-effect esd
    esd <- file.path(ESD_ROOT,cell,"besd","main","esd",paste0(gene,".esd"))
    if(!file.exists(esd)){ warning("no main esd: ",esd); out[[length(out)+1]]<-rec; next }
    rec$main_esd<-TRUE
    eq<-fread(esd); eqw<-eq[Chr==chr & Bp>=(bp-win) & Bp<=(bp+win)]
    if(nrow(eqw)==0){ out[[length(out)+1]]<-rec; next }
    eqw[,snp_id:=SNP]; rec$min_p_eqtl<-min(eqw$p,na.rm=TRUE)
    # trait type
    if(dataset=="blood_lipid"){is_quant<-TRUE; s_val<-NA_real_; gwas_n<-NA_integer_}
    else{ x<-lu[gwas_id]; if(nrow(x)==0||is.na(x$trait_type)){out[[length(out)+1]]<-rec;next}
          is_quant<-x$trait_type=="quant"; s_val<-x$s_val; gwas_n<-if(is_quant)as.integer(x$n_quant) else NA_integer_ }
    # GWAS (cached)
    gf<-file.path(GWAS_DIRS[[dataset]],paste0(gwas_id,".ma")); if(!file.exists(gf)){out[[length(out)+1]]<-rec;next}
    ck<-paste(dataset,gwas_id,sep="__")
    if(is.null(gcache[[ck]])){ g<-fread(gf); if("SNP"%in%names(g))setnames(g,"SNP","snp")
      g[,c("g_chr","g_pos"):=tstrsplit(snp,":",type.convert=TRUE)]; g[,snp_id:=snp]; setkey(g,g_chr,g_pos); gcache[[ck]]<-g }
    g<-gcache[[ck]]; gw<-g[g_chr==chr & g_pos>=(bp-win) & g_pos<=(bp+win)]
    if(nrow(gw)==0){ out[[length(out)+1]]<-rec; next }
    mg<-merge(eqw,gw,by="snp_id",suffixes=c(".eqtl",".gwas"))
    mg[,am:=fcase(A1.eqtl==A1.gwas & A2.eqtl==A2.gwas,"match",A1.eqtl==A2.gwas & A2.eqtl==A1.gwas,"flip",default="amb")]
    mg[am=="flip",b:=-b]; mg<-mg[am!="amb"]
    dup<-mg$snp_id[duplicated(mg$snp_id)]; if(length(dup))mg<-mg[!(snp_id%in%dup)]
    if(nrow(mg)<50){ out[[length(out)+1]]<-rec; next }
    if(dataset=="blood_lipid")gwas_n<-as.integer(round(median(mg$n,na.rm=TRUE)))
    dg<- if(is_quant) list(beta=mg$b,varbeta=mg$se.gwas^2,snp=mg$snp_id,type="quant",N=gwas_n,sdY=1,MAF=mg$freq) else
                      list(beta=mg$b,varbeta=mg$se.gwas^2,snp=mg$snp_id,type="cc",s=s_val,MAF=mg$freq)
    de<-list(beta=mg$Beta,varbeta=mg$se.eqtl^2,snp=mg$snp_id,type="quant",N=EQTL_N,MAF=mg$Freq)
    res<-tryCatch(coloc.abf(dg,de,p1=P1,p2=P2,p12=P12),error=function(e){warning(gene,":",e$message);NULL})
    if(!is.null(res)){
      rec$nsnp<-res$summary["nsnps"];rec$PP.H4_static<-res$summary["PP.H4.abf"];rec$PP.H3_static<-res$summary["PP.H3.abf"]
      rr<-as.data.table(res$results); setorder(rr,-SNP.PP.H4)   # static credible-set lead
      rec$static_top_snp<-rr$snp[1]; rec$static_top_pp<-rr$SNP.PP.H4[1]
    }
    out[[length(out)+1]]<-rec
    cat(sprintf("[%s/%s/%s] minP_eQTL=%.1e PP.H4_static=%.3f\n",gene,cell,substr(gwas_id,1,18),
                rec$min_p_eqtl, ifelse(is.na(rec$PP.H4_static),-1,rec$PP.H4_static)))
  }
}
d<-rbindlist(out,fill=TRUE)
outfile <- if(!is.na(.task)) file.path(PARTS_DIR,sprintf("static_coloc.task%d.tsv",.task)) else
                            file.path(BASE_DIR,"results/static_coloc_results.tsv")
fwrite(d,outfile,sep="\t")
cat(sprintf("\nwrote %d loci -> %s\n", nrow(d), outfile))
