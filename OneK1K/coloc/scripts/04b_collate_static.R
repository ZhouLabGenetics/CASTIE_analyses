#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

BASE_DIR  <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"
PARTS_DIR <- file.path(BASE_DIR,"results/static_parts")

parts <- list.files(PARTS_DIR, pattern="^static_coloc\\.task.*\\.tsv$", full.names=TRUE)
d <- rbindlist(lapply(parts, fread), use.names=TRUE, fill=TRUE)

# dynamic credible-set lead SNP per (gene,gwas,cell_type) — use the best-PP.H4 context
cs <- fread(file.path(BASE_DIR,"results/coloc_credible_sets.tsv"))
setorder(cs, -PP.H4)
dyn <- cs[, .(dyn_top_snp=top_snp[1], dyn_PP.H4=PP.H4[1]), by=.(gene,gwas,cell_type)]
d <- merge(d, dyn, by=c("gene","gwas","cell_type"), all.x=TRUE)

bp <- function(s) as.integer(tstrsplit(s,":")[[2]])
d[, same_variant := !is.na(static_top_snp) & !is.na(dyn_top_snp) & static_top_snp==dyn_top_snp]
d[, variant_dist := fifelse(!is.na(static_top_snp)&!is.na(dyn_top_snp), abs(bp(static_top_snp)-bp(dyn_top_snp)), NA_integer_)]

# refined buckets
d[, bucket := fifelse(main_esd==FALSE | is.na(min_p_eqtl), "1_not_eGene",
                fifelse(is.na(PP.H4_static) | PP.H4_static<0.8, "2_main_no_coloc",
                  fifelse(same_variant, "3a_static_same_variant", "3b_static_diff_variant")))]
fwrite(d, file.path(BASE_DIR,"results/static_coloc_classified.tsv"), sep="\t")

cat(sprintf("Static loci: %d\n\n", nrow(d)))
print(d[, .N, by=bucket][order(bucket)])

dyn_only <- d[bucket %in% c("1_not_eGene","2_main_no_coloc","3b_static_diff_variant")]
cat(sprintf("\n>> DYNAMIC contribution (1 + 2 + 3b-different-variant): %d / %d (%.0f%%)\n",
            nrow(dyn_only), nrow(d), 100*nrow(dyn_only)/nrow(d)))
cat(sprintf("   1_not_eGene            (no main eQTL)            : %d\n", sum(d$bucket=="1_not_eGene")))
cat(sprintf("   2_main_no_coloc        (main eQTL, no coloc)     : %d\n", sum(d$bucket=="2_main_no_coloc")))
cat(sprintf("   3b_static_diff_variant (2nd, independent signal) : %d\n", sum(d$bucket=="3b_static_diff_variant")))
cat(sprintf(">> truly redundant (3a, same variant as static)     : %d\n", sum(d$bucket=="3a_static_same_variant")))

cat("\n=== 3b examples (main effect colocalizes at a DIFFERENT variant — independent dynamic signal) ===\n")
print(head(d[bucket=="3b_static_diff_variant",
     .(gene,gwas=substr(gwas,1,22),cell_type,dyn_top_snp,static_top_snp,variant_dist,PP.H4_static=round(PP.H4_static,2))][order(-variant_dist)],20))
