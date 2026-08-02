#!/usr/bin/env Rscript
# =============================================================================
# Fig 3c — cell-state -> disease colocalization chord (semicircular)
# Cell-state contexts on the LEFT arc, disease categories on the RIGHT arc.
# Ribbon WIDTH = # colocalizations; ribbon COLOR = originating cell state
# (categorical — coloc has no sign, so NO diverging scale here).
#
# Input: long counts table with columns  cell_state  disease  n
#   cell_state   disease            n
#   Cytotoxic    Autoimmune         30
#   Cytotoxic    Lipid/metabolic    22
#   CD4.Naive    Autoimmune         28
#   ...
# (build this from the coloc results that carry the *dynamic context* and the
#  trait->category map; see fig3c_build_counts.R companion.)
#
# Usage:  Rscript fig3c_coloc_chord.R  coloc_state_disease_counts.tsv  out_prefix
# =============================================================================

## On the cluster, uncomment:
# .libPaths("/humgen/atgu1/fin/cliu/Rlibs")
suppressPackageStartupMessages({ library(data.table); library(circlize); library(grid) })

args   <- commandArgs(trailingOnly = TRUE)
INPUT  <- if (length(args) >= 1) args[1] else "coloc_state_disease_counts.tsv"
OUTPRE <- if (length(args) >= 2) args[2] else "fig3c_coloc_chord"

d <- fread(INPUT)
stopifnot(all(c("cell_state", "disease", "n") %in% names(d)))
d <- d[n > 0]

# ---- order: states by total count (desc) on the left; diseases by total on right
state_order <- d[, .(tot = sum(n)), by = cell_state][order(-tot), cell_state]
dis_order   <- d[, .(tot = sum(n)), by = disease   ][order(-tot), disease]

# ---- cell-state context -> functional group -> color (user T-group palette)
t_group <- c(
  CD4.Naive="CD4 state", CD4.CM="CD4 state",
  Tfh.1="CD4 helper state", Tfh.2="CD4 helper state", Th1.Like="CD4 helper state",
  Th2.Activated="CD4 helper state", Th2.Resting="CD4 helper state",
  Th17.Activated="CD4 helper state", Th22="CD4 helper state", Tph="CD4 helper state",
  CD8.EM="CD8 state", CD8.Trm="CD8 state", TEMRA="CD8 state", Exhaustion="CD8 state",
  Cytotoxic="Innate-like/cytotoxic T", MAIT="Innate-like/cytotoxic T")
t_group_colors <- c("Demographic"="#B085B8", "Cell cycle"="#D8CDEA", "CD4 state"="#8FA4D8",
  "CD4 helper state"="#B3A6D8", "CD8 state"="#9CC3DE", "Innate-like/cytotoxic T"="#C0D5E8")
cell_type_colors <- c(b_all="#7b8cc9", t_all="#9ab7d3", plasma="#c7bfd9", mono="#d9a6c4",
  dc="#d8b2a6", nk="#b7dce8", nk_r="#b76aa5")
ct_label <- c(Monocyte="mono", "B cell"="b_all", DC="dc", NK="nk", Plasma="plasma")
state_col_of <- function(s) {
  if (s %in% names(t_group))   return(unname(t_group_colors[t_group[[s]]]))
  if (s %in% names(ct_label))  return(unname(cell_type_colors[ct_label[[s]]]))
  "#B6B6B6"
}
state_cols <- setNames(sapply(state_order, state_col_of), state_order)

# ---- disease (GWAS) category palette (user)
gwas_pal <- c("Immune-mediated"="#E270AD", "Lipid/metabolic"="#FDC978", "Anthropometric"="#BCBB43",
  "Cardiovascular"="#9F7ACC", "Cancer"="#D7E8D0", "Musculoskeletal"="#A8D7E7", "Other"="#B6B6B6")
dis_cols <- setNames(ifelse(dis_order %in% names(gwas_pal), gwas_pal[dis_order], "#FBE6C8"), dis_order)
grid.col <- c(state_cols, dis_cols)

# ---- legend groups present (for the cell-state-group legend)
grp_of <- function(s) if (s %in% names(t_group)) t_group[[s]] else if (s %in% names(ct_label)) s else "other"
present_grps <- unique(unname(sapply(state_order, grp_of)))
grp_cols <- sapply(present_grps, function(g) if (g %in% names(t_group_colors)) unname(t_group_colors[g]) else state_col_of(g))

# ---- adjacency matrix [state x disease]
W <- matrix(0, length(state_order), length(dis_order),
            dimnames = list(state_order, dis_order))
for (i in seq_len(nrow(d))) W[d$cell_state[i], d$disease[i]] <- d$n[i]

# ---- per-sector total coloc count (for arc labels)
sector_tot <- c(rowSums(W), colSums(W))

# ---- color ribbons by DISEASE category (target); transparent where empty
col_mat <- matrix("#00000000", nrow(W), ncol(W), dimnames = dimnames(W))
for (dz in dis_order) col_mat[, dz] <- paste0(dis_cols[dz], "C0")  # ~75% opacity
col_mat[W == 0] <- "#00000000"

draw_chord <- function() {
  circos.clear()
  big <- 12; small <- 1.5
  circos.par(gap.after = c(rep(small, length(state_order) - 1), big,
                           rep(small, length(dis_order) - 1), big),
             start.degree = 90, points.overflow.warning = FALSE)
  chordDiagram(
    W,
    order            = c(state_order, rev(dis_order)),   # states left, diseases right
    grid.col         = grid.col,
    col              = col_mat,
    directional      = 1,
    direction.type   = c("diffHeight", "arrows"),
    link.arr.type    = "big.arrow",
    diffHeight       = mm_h(1.5),
    annotationTrack  = "grid",
    preAllocateTracks = list(track.height = 0.22),
    link.sort = TRUE, link.decreasing = TRUE
  )
  circos.track(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
    s <- CELL_META$sector.index
    circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(2),
                paste0(s, " (", sector_tot[s], ")"),
                facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.6)
  })
  legend("topleft", legend = names(dis_cols), fill = unname(dis_cols),
         title = "GWAS category", title.adj = 0, bty = "n", cex = 0.62,
         border = NA, inset = c(0.01, 0.01), xpd = TRUE)
  legend("bottomleft", legend = present_grps, fill = unname(grp_cols),
         title = "Cell-state group", title.adj = 0, bty = "n", cex = 0.62,
         border = NA, inset = c(0.01, 0.01), xpd = TRUE)
  circos.clear()
}

for (dev in c("pdf", "png")) {
  if (dev == "pdf") pdf(paste0(OUTPRE, ".pdf"), width = 8, height = 7)
  else              png(paste0(OUTPRE, ".png"), width = 8, height = 7, units = "in", res = 300)
  draw_chord()
  dev.off()
}
cat(sprintf("Saved %s.pdf/.png  (%d states x %d diseases, %d colocalizations)\n",
            OUTPRE, length(state_order), length(dis_order), sum(W)))
