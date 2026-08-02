#!/usr/bin/env Rscript
.libPaths("/humgen/atgu1/fin/cliu/Rlibs")
library(data.table)

# Build STATIC (main-effect) manifests from the 368 dynamic coloc-positive hits.
# For each (gene, gwas, cell_type) that colocalized via interaction eQTL, make a
# row with context="main" so 04_static_coloc.R tests the main-effect eQTL in the
# same window. Dedup to unique (gene, gwas, cell_type).

BASE_DIR <- "/humgen/atgu1/fin/cliu/projects/dynamicqtl/coloc"

# 368 high-confidence dynamic coloc hits (from 03_coloc_credible_sets.R, PP.H4>=0.8)
cs <- fread(file.path(BASE_DIR, "results/coloc_credible_sets_high.tsv"))

# dynamic coloc manifests carry probeID / chr / gene_bp / topSNP_bp / etc.
dyn <- rbindlist(list(
  fread(file.path(BASE_DIR, "inputs/finngen_coloc_targets_all_gwas_anchored.tsv"))[, dataset:="finngen"],
  fread(file.path(BASE_DIR, "inputs/blood_lipid_coloc_targets_all_gwas_anchored.tsv"))[, dataset:="blood_lipid"]
), use.names=TRUE, fill=TRUE)

# join the 368 to the dynamic manifest rows to pull region/probe info
key <- cs[, .(gene, gwas, context, cell_type, PP_dyn=PP.H4)]
mer <- merge(key, dyn,
             by.x=c("gene","gwas","context","cell_type"),
             by.y=c("eGene","gwas_trait","context","cell_type"),
             all.x=TRUE)
cat(sprintf("matched %d of %d dynamic hits to manifest\n", sum(!is.na(mer$probeID)), nrow(key)))

# switch to main-effect context, dedup to unique (gene, gwas, cell_type)
mer[, context := "main"]
mer <- mer[!is.na(probeID)]
stat <- unique(mer, by=c("gene","gwas","cell_type"))
cat(sprintf("unique (gene,gwas,cell_type) static loci: %d\n", nrow(stat)))
print(stat[, .N, by=dataset])

# write manifests in the same column layout 04_static_coloc.R expects
cols <- c("eGene","probeID","chr","gene_bp","region_start","region_end","cell_type",
          "context","gwas_trait","topSNP","topSNP_bp","p_SMR","p_HEIDI","p_eQTL",
          "min_p_GWAS","heidi_pass")
setnames(stat, c("gene","gwas"), c("eGene","gwas_trait"))
for (ds in c("finngen","blood_lipid")) {
  sub <- stat[dataset==ds, ..cols]
  out <- file.path(BASE_DIR, sprintf("inputs/static_manifest_%s.tsv", ds))
  fwrite(sub, out, sep="\t")
  cat(sprintf("  wrote %d -> %s\n", nrow(sub), out))
}
