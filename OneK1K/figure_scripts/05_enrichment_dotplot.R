#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

# Enrichment dotplot (paper style): Enrichment +/- SD per trait,
# points coloured by annotation (Dynamic vs Main), significance stars,
# dashed line at enrichment = 1.
BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/s-ldsc"
H2_THRESHOLD <- 4
DYN_COL <- "#C0392B"; MAIN_COL <- "#5B8FB9"

# total-h2 reliability per trait
log_files <- list.files(file.path(BASE_DIR,"results"), pattern="^(all_dynamic|all_main)__.*\\.log$", full.names=TRUE)
h2 <- rbindlist(lapply(log_files, function(f){
  bn<-sub("\\.log$","",basename(f)); tr<-sub("^[^_]*_[^_]*__","",bn)
  ln<-readLines(f); hl<-grep("Total Observed scale h2:",ln,value=TRUE); if(!length(hl))return(NULL)
  m<-regmatches(hl,regexec("h2: ([-0-9.eE]+) \\(([-0-9.eE]+)\\)",hl))[[1]]; if(length(m)<3)return(NULL)
  data.table(gwas=tr,h2z=as.numeric(m[2])/as.numeric(m[3]))
}),fill=TRUE)
reliable <- h2[,.(h2z=median(h2z,na.rm=TRUE)),by=gwas][h2z>H2_THRESHOLD,gwas]

d <- fread(file.path(BASE_DIR,"summary_sldsc_dynamic_vs_main.tsv"))
d <- d[gwas %in% reliable]
d[, Annotation := factor(annot, levels=c("all_dynamic","all_main"), labels=c("Dynamic","Main"))]
d[, sig := fcase(Enrichment_p<0.001,"***", Enrichment_p<0.01,"**", Enrichment_p<0.05,"*", default="")]
d[, is_ctrl := gwas=="BMI"]

# order traits by Dynamic enrichment (desc)
ord <- d[Annotation=="Dynamic"][order(-Enrichment), gwas]
d[, gwas := factor(gwas, levels=ord)]

p <- ggplot(d, aes(gwas, Enrichment, color=Annotation)) +
  geom_hline(yintercept=1, linetype="dashed", color="grey55") +
  geom_errorbar(aes(ymin=Enrichment-Enrichment_se, ymax=Enrichment+Enrichment_se),
                width=0, position=position_dodge(width=0.6), linewidth=0.5) +
  geom_point(position=position_dodge(width=0.6), size=2.4) +
  geom_text(aes(label=sig, y=Enrichment+Enrichment_se+0.15),
            position=position_dodge(width=0.6), size=4, show.legend=FALSE) +
  scale_color_manual(values=c(Dynamic=DYN_COL, Main=MAIN_COL), name=NULL) +
  labs(title="S-LDSC heritability enrichment: dynamic vs main eGene regions",
       subtitle=sprintf("immune/blood traits (h2 z>%d) + BMI control | * p<0.05  ** p<0.01  *** p<0.001 (enrichment)", H2_THRESHOLD),
       x=NULL, y="Enrichment (± SE)") +
  theme_minimal(base_size=12) +
  theme(axis.text.x=element_text(angle=55, hjust=1, size=9),
        panel.grid.major.x=element_blank(),
        legend.position=c(0.92,0.92))

ggsave(file.path(BASE_DIR,"sldsc_enrichment_dotplot.pdf"), p, width=13, height=6, bg="white")
ggsave(file.path(BASE_DIR,"sldsc_enrichment_dotplot.png"), p, width=13, height=6, dpi=300, bg="white")
cat("saved sldsc_enrichment_dotplot.{pdf,png}\n")
