#!/usr/bin/env Rscript
# AMSC eGene landscape: static (main) vs stimulation-dependent vs context-dependent.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
DIR <- "/Users/liuyijia/Desktop/dynamic_saige/manuscript/yi/eGenes"
states <- c("AMSC","SWAT","adipogenic")
state_lab <- c(AMSC="AMSC", SWAT="SWAT", adipogenic="Adipocyte")

# classify a filename -> (label, category)
classify <- function(f){
  b0 <- sub("_egene\\.tsv$","", basename(f))
  if (grepl("^pval_main", b0)) return(list(lab="Static", cat="Static"))
  b <- sub("_main$","", b0)   # e.g. age_main -> age
  if (grepl("FFA", b))            return(list(lab="FFA",         cat="Stimulation"))
  if (grepl("LowGlucose", b))     return(list(lab="Low glucose", cat="Stimulation"))
  if (grepl("LongTermHypoxia",b)) return(list(lab="Hypoxia",     cat="Stimulation"))
  if (b == "PC1") return(list(lab="ePC1", cat="Context"))
  if (b == "PC2") return(list(lab="ePC2", cat="Context"))
  if (b == "age") return(list(lab="Age",  cat="Context"))
  if (b == "sex") return(list(lab="Sex",  cat="Context"))
  list(lab=b, cat="Context")
}

rows <- list(); genesets <- list()
for (s in states){
  for (f in list.files(file.path(DIR,s), pattern="_egene\\.tsv$", full.names=TRUE)){
    d <- fread(f); g <- unique(d$Gene)
    cl <- classify(f)
    rows[[length(rows)+1]] <- data.table(cell=state_lab[s], test=cl$lab, category=cl$cat, n=length(g))
    genesets[[paste(s,cl$lab)]] <- list(cell=state_lab[s], test=cl$lab, cat=cl$cat, genes=g)
  }
}
cnt <- rbindlist(rows)

# ---- per-cell-type summary: disjoint groups (static / stimulation-added / context-added) ----
summ <- rbindlist(lapply(states, function(s){
  sl <- state_lab[s]
  gs <- genesets[startsWith(names(genesets), paste0(s," "))]
  static <- unique(unlist(lapply(gs, function(x) if (x$cat=="Static") x$genes)))
  stim   <- unique(unlist(lapply(gs, function(x) if (x$cat=="Stimulation") x$genes)))
  other  <- unique(unlist(lapply(gs, function(x) if (x$cat=="Context") x$genes)))
  stim_added <- setdiff(stim, static)                       # not static, in a stimulus context
  ctx_added  <- setdiff(setdiff(other, static), stim)       # not static, not stim, in ePC/age/sex
  data.table(cell = sl, Static = length(static),
             `Stimulation-dependent` = length(stim_added),
             `Context-dependent`     = length(ctx_added))
}))
print(summ)

cell_lv <- c("AMSC","SWAT","Adipocyte")
cnt[, cell := factor(cell, levels=cell_lv)]
cnt[, category := factor(category, levels=c("Static","Stimulation","Context"))]
cat_cols <- c(Static="#9E9AA5", Stimulation="#E0A536", Context="#A8527E")

# ---- Plot 1: eGenes per test, faceted by cell state ----
test_ord <- c("Static","Low glucose","Hypoxia","FFA","ePC1","ePC2","Age","Sex")
cnt[, test := factor(test, levels=rev(test_ord))]
p1 <- ggplot(cnt, aes(test, n, fill=category)) +
  geom_col(width=0.72) +
  geom_text(aes(label=n), hjust=-0.15, size=2.8, colour="grey20") +
  coord_flip() +
  facet_wrap(~cell, ncol=1, scales="free") +
  scale_fill_manual(values=cat_cols, name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0,0.18))) +
  labs(x=NULL, y="eGenes (FDR < 5%)", title="eGenes by test and cell type") +
  theme_bw(base_size=11) +
  theme(panel.grid.major.y=element_blank(), panel.grid.minor=element_blank(),
        strip.background=element_rect(fill="#F2EEF4", colour=NA),
        strip.text=element_text(face="bold"), axis.text=element_text(colour="black"),
        legend.position="top")
# retired (redundant with the heatmap); uncomment to regenerate the by-test bars:
# ggsave(file.path(DIR,"amsc_egenes_by_test.png"), p1, width=6.4, height=7.2, dpi=300, bg="white")
# ggsave(file.path(DIR,"amsc_egenes_by_test.pdf"), p1, width=6.4, height=7.2, bg="white")

# ---- Plot 2: 3-segment discovery bar per cell type (static baseline -> stimulation -> context) ----
m <- melt(summ, id.vars="cell", variable.name="segment", value.name="n")
m[, cell := factor(cell, levels=rev(cell_lv))]
m[, segment := factor(segment, levels=c("Static","Stimulation-dependent","Context-dependent"))]
tot <- summ[, .(cell, total = Static + `Stimulation-dependent` + `Context-dependent`)]
tot[, cell := factor(cell, levels=rev(cell_lv))]
seg_cols <- c("Static"="#E4D7E1","Stimulation-dependent"="#E0A536","Context-dependent"="#A8527E")
p2 <- ggplot(m, aes(n, cell, fill=segment)) +
  geom_col(width=0.66, colour="white", linewidth=0.5, position=position_stack(reverse=TRUE)) +
  geom_text(data=tot, aes(x=total, y=cell, label=format(total, big.mark=",")),
            inherit.aes=FALSE, hjust=-0.15, size=3.2, colour="grey20") +
  scale_fill_manual(values=seg_cols, name=NULL) +
  scale_x_continuous(expand=expansion(mult=c(0,0.14))) +
  labs(x="Unique eGenes", y=NULL,
       title="eGene discovery by cell type",
       subtitle="Static baseline (main effect) + eGenes added by stimulation- and context-dependent mapping") +
  theme_classic(base_size=11) +
  theme(axis.text=element_text(colour="black"), legend.position="top",
        plot.title=element_text(size=12.5), plot.subtitle=element_text(size=9, colour="grey35"))
ggsave(file.path(DIR,"amsc_egenes_gain.png"), p2, width=7.4, height=3.2, dpi=300, bg="white")
ggsave(file.path(DIR,"amsc_egenes_gain.pdf"), p2, width=7.4, height=3.2, bg="white")
# ---- Plot 3: compact heatmap of context/stimulation eGenes (static dropped; it's in Plot 2) ----
h <- cnt[category != "Static"]
h[, category := factor(category, levels=c("Stimulation","Context"))]
test_ord2 <- c("FFA","Low glucose","Hypoxia","ePC1","ePC2","Age","Sex")
h[, test := factor(test, levels=rev(test_ord2))]
h[, cell := factor(cell, levels=cell_lv)]
make_heat <- function(low, high, suffix){
  p <- ggplot(h, aes(cell, test, fill=n)) +
    geom_tile(colour="white", linewidth=1.1) +
    geom_text(aes(label=n, colour=n > 250), size=3.1, show.legend=FALSE) +
    scale_fill_gradient(low=low, high=high, trans="sqrt", name="eGenes",
                        breaks=c(50,200,500,1000)) +
    scale_colour_manual(values=c(`TRUE`="white", `FALSE`="grey25")) +
    facet_grid(category ~ ., scales="free_y", space="free_y", switch="y") +
    scale_x_discrete(position="top") +
    labs(x=NULL, y=NULL, title="Context-dependent eGenes by cell type",
         subtitle="Static (main-effect) eGenes shown separately") +
    theme_minimal(base_size=11) +
    theme(panel.grid=element_blank(), axis.text=element_text(colour="black"),
          axis.text.x.top=element_text(face="bold"),
          strip.text.y.left=element_text(angle=0, face="bold", colour="grey30"),
          strip.placement="outside",
          plot.title=element_text(size=12.5), plot.subtitle=element_text(size=9, colour="grey35"),
          legend.position="right", legend.key.width=unit(0.35,"cm"))
  ggsave(file.path(DIR, sprintf("amsc_egenes_heatmap_%s.png", suffix)), p, width=5.6, height=4.2, dpi=300, bg="white")
  ggsave(file.path(DIR, sprintf("amsc_egenes_heatmap_%s.pdf", suffix)), p, width=5.6, height=4.2, bg="white")
}
make_heat("#E6F0FA", "#1C4E80", "blue")     # blue
make_heat("#EEEBF8", "#3C3489", "purple")   # purple

# ---- Combined figure: vertical 2-segment gain bar on TOP of the heatmap ----
# Shared cell-type x-axis (AMSC / SWAT / Adipocyte) so the columns line up.

# 2-segment discovery: static baseline + everything added by context-dependent mapping.
summ2 <- copy(summ)
summ2[, `Context-dependent only` := `Stimulation-dependent` + `Context-dependent`]
summ2[, pct := round(100 * `Context-dependent only` / Static)]
summ2[, total := Static + `Context-dependent only`]
mb <- melt(summ2[, .(cell, Static, `Context-dependent only`)], id.vars="cell",
           variable.name="segment", value.name="n")
mb[, cell := factor(cell, levels=cell_lv)]
mb[, segment := factor(segment, levels=c("Static","Context-dependent only"))]
lab2 <- summ2[, .(cell=factor(cell, levels=cell_lv), total, pct)]

# bar_static / bar_ctx = the two stacked-bar fills; heat_low/high = heatmap ramp;
# accent = colour for the +% labels.
make_combined <- function(bar_static, bar_ctx, heat_low, heat_high, accent, suffix){
  bar_cols <- c("Static"=bar_static, "Context-dependent only"=bar_ctx)
  p_top <- ggplot(mb, aes(cell, n, fill=segment)) +
    geom_col(width=0.68, colour="white", linewidth=0.4, position=position_stack(reverse=TRUE)) +
    geom_text(data=lab2, aes(x=cell, y=total, label=sprintf("+%d%%", pct)),
              inherit.aes=FALSE, vjust=-0.5, size=3.2, colour=accent, fontface="bold") +
    scale_fill_manual(values=bar_cols, name=NULL) +
    scale_y_continuous(expand=expansion(mult=c(0,0.16))) +
    labs(x=NULL, y="Unique eGenes", title="Additional eGenes recovered\nby context-dependent mapping") +
    theme_classic(base_size=11) +
    theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), axis.line.x=element_blank(),
          axis.text.y=element_text(colour="black"), legend.position="top",
          plot.title=element_text(size=11, lineheight=0.95), plot.margin=margin(4,4,2,4))
  p_heat_c <- ggplot(h, aes(cell, test, fill=n)) +
    geom_tile(colour="white", linewidth=1.1) +
    geom_text(aes(label=n, colour=n > 250), size=3.1, show.legend=FALSE) +
    scale_fill_gradient(low=heat_low, high=heat_high, trans="sqrt", name="eGenes",
                        breaks=c(50,200,500,1000)) +
    scale_colour_manual(values=c(`TRUE`="white", `FALSE`="grey25")) +
    facet_grid(category ~ ., scales="free_y", space="free_y", switch="y") +
    labs(x=NULL, y=NULL) +
    theme_minimal(base_size=11) +
    theme(panel.grid=element_blank(), axis.text=element_text(colour="black"),
          axis.text.x=element_text(face="bold"),
          strip.text.y.left=element_text(angle=0, face="bold", colour="grey30"),
          strip.placement="outside",
          legend.position="right", legend.key.width=unit(0.35,"cm"),
          plot.margin=margin(2,4,4,4))
  combined <- p_top / p_heat_c + plot_layout(heights=c(1, 2.3))
  ggsave(file.path(DIR, sprintf("amsc_egenes_combined_%s.png", suffix)), combined, width=6.6, height=6.6, dpi=300, bg="white")
  ggsave(file.path(DIR, sprintf("amsc_egenes_combined_%s.pdf", suffix)), combined, width=6.6, height=6.6, bg="white")
}

make_combined("#E4D7E1", "#A8527E", "#F3E6EC", "#7C2E56", "#7C2E56", "mauve")    # all-mauve (reference)
make_combined("#DCD6EC", "#5B4B9E", "#EEEBF8", "#3C3489", "#3C3489", "purple")  # all-purple
# requested: static-vs-context bar in the two OneK1K Fig 2f pinks, heatmap in purple
make_combined("#E4D7E1", "#A8527E", "#EEEBF8", "#3C3489", "#A8527E", "pinkbar_purpleheat")
# alternative purple heatmap (warmer amethyst)
make_combined("#E4D7E1", "#A8527E", "#F3EAF7", "#6A1B9A", "#A8527E", "pinkbar_purpleheat2")

# =====================================================================
# Horizontal layout (mauve): bar on the LEFT, heatmap on the RIGHT,
# sharing the cell-type axis on y (AMSC top -> Adipocyte bottom).
# Also saved as two standalone panels.
# =====================================================================
seg_cols_h <- c("Static"="#E4D7E1", "Context-dependent only"="#A8527E")
heat_low_h <- "#F3E6EC"; heat_high_h <- "#7C2E56"; accent_h <- "#7C2E56"
cell_rev <- rev(cell_lv)   # AMSC on top

mbh  <- copy(mb);   mbh[,  cell := factor(as.character(cell), levels=cell_rev)]
labh <- copy(lab2); labh[, cell := factor(as.character(cell), levels=cell_rev)]
hh   <- copy(h);    hh[, cell := factor(as.character(cell), levels=cell_rev)]
hh[, test := factor(as.character(test), levels=test_ord2)]   # FFA..Sex left->right

# --- horizontal 2-segment bar (cell on y) ---
p_bar_h <- ggplot(mbh, aes(n, cell, fill=segment)) +
  geom_col(width=0.68, colour="white", linewidth=0.4, position=position_stack(reverse=TRUE)) +
  geom_text(data=labh, aes(x=total, y=cell, label=sprintf("+%d%%", pct)),
            inherit.aes=FALSE, hjust=-0.15, size=3.2, colour=accent_h, fontface="bold") +
  scale_fill_manual(values=seg_cols_h, name=NULL) +
  scale_x_continuous(expand=expansion(mult=c(0,0.30))) +
  labs(x="Unique eGenes", y=NULL, title="Additional eGenes recovered\nby context-dependent mapping") +
  theme_classic(base_size=11) +
  theme(axis.text=element_text(colour="black"), legend.position="top",
        plot.title=element_text(size=11, lineheight=0.95), plot.margin=margin(4,6,4,4))

# --- horizontal heatmap (cell on y, tests as columns, faceted by category) ---
heat_h_base <- function(show_y){
  ggplot(hh, aes(test, cell, fill=n)) +
    geom_tile(colour="white", linewidth=1.1) +
    geom_text(aes(label=n, colour=n > 250), size=3.0, show.legend=FALSE) +
    scale_fill_gradient(low=heat_low_h, high=heat_high_h, trans="sqrt", name="eGenes",
                        breaks=c(50,200,500,1000)) +
    scale_colour_manual(values=c(`TRUE`="white", `FALSE`="grey25")) +
    labs(x=NULL, y=NULL) +
    theme_minimal(base_size=11) +
    theme(panel.grid=element_blank(),
          axis.text.x=element_text(colour="black", angle=35, hjust=1),
          axis.text.y=if (show_y) element_text(colour="black") else element_blank(),
          axis.ticks.y=element_blank(),
          legend.position="right", legend.key.width=unit(0.35,"cm"),
          plot.margin=margin(4,4,4,4))
}
p_heat_h_solo <- heat_h_base(TRUE)     # standalone keeps its own y labels
p_heat_h_comb <- heat_h_base(FALSE)    # in the combo, bar carries the y labels

combined_h <- p_bar_h + p_heat_h_comb + plot_layout(widths=c(1, 1.9))

ggsave(file.path(DIR,"amsc_egenes_combined_horizontal.png"), combined_h, width=6.4, height=3.2, dpi=300, bg="white")
ggsave(file.path(DIR,"amsc_egenes_combined_horizontal.pdf"), combined_h, width=6.4, height=3.2, bg="white")
ggsave(file.path(DIR,"amsc_egenes_bar_horizontal.png"), p_bar_h, width=5.0, height=2.9, dpi=300, bg="white")
ggsave(file.path(DIR,"amsc_egenes_bar_horizontal.pdf"), p_bar_h, width=5.0, height=2.9, bg="white")
ggsave(file.path(DIR,"amsc_egenes_heatmap_horizontal.png"), p_heat_h_solo, width=6.2, height=3.0, dpi=300, bg="white")
ggsave(file.path(DIR,"amsc_egenes_heatmap_horizontal.pdf"), p_heat_h_solo, width=6.2, height=3.0, bg="white")
cat("done\n")
