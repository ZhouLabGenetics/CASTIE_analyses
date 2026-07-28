#!/usr/bin/env Rscript

# =============================================================================
# T-cell ORA: static vs context-dependent eGenes
#
# MODE ("exclusive"  -> Section 2 / supplementary):
#   Static-only:              significant pval_main; NOT significant for any context
#   Context-dependent-only:   significant for >=1 context; NOT significant for pval_main
#   Shared genes excluded from both sets.
#
# MODE ("inclusive"  -> Section 1 / main alluvial):
#   Main effect:              all significant pval_main eGenes (shared included)
#   Context-dependent:        all significant context eGenes (shared included)
#   Sets overlap (shared genes counted in both).
#
# ORA background (BOTH modes): ALL TESTED GENES (step3_longformat), not eGenes.
#
# Outputs land in <eGenes>/ORA_<MODE>/ so the two runs never clobber each other.
# =============================================================================

MODE <- Sys.getenv("ORA_MODE", "exclusive")     # "exclusive" or "inclusive"
stopifnot(MODE %in% c("exclusive", "inclusive"))


# =============================================================================
# Libraries
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(scales)
  library(grid)
  library(ggalluvial)
  library(ggnewscale)
})


# =============================================================================
# Input
# =============================================================================

egene_file <- paste0(
  "/Users/liuyijia/Desktop/dynamic_saige/",
  "manuscript/results/t_all/eGenes/all_egenes_combined.tsv"
)

# Full tested-gene table -> ORA universe (16,636 genes)
tested_file <- paste0(
  "/Users/liuyijia/Desktop/dynamic_saige/",
  "manuscript/results/t_all/eGenes/step3_longformat.txt"
)

out_dir <- file.path(
  dirname(egene_file),
  paste0("ORA_", MODE)
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# Gene-set labels (drive titles, colours, factor levels everywhere)
# =============================================================================

if (MODE == "exclusive") {
  SET1 <- "Static-only"
  SET2 <- "Context-dependent-only"
} else {
  SET1 <- "Static effect"
  SET2 <- "Context-dependent"
}


# =============================================================================
# Output files
# =============================================================================

out_gene_summary <- file.path(
  out_dir,
  "tcell_static_only_context_only_gene_summary.tsv"
)

out_gene_overlap <- file.path(
  out_dir,
  "tcell_main_context_gene_overlap_summary.tsv"
)

out_gene_membership <- file.path(
  out_dir,
  "tcell_static_context_gene_membership.tsv"
)

out_context_count <- file.path(
  out_dir,
  "tcell_egene_counts_by_context.tsv"
)

out_reactome_static <- file.path(
  out_dir,
  "tcell_ORA_reactome_STATIC_ONLY_egenes.csv"
)

out_reactome_context <- file.path(
  out_dir,
  "tcell_ORA_reactome_CONTEXT_ONLY_egenes.csv"
)

out_gobp_static <- file.path(
  out_dir,
  "tcell_ORA_gobp_STATIC_ONLY_egenes.csv"
)

out_gobp_context <- file.path(
  out_dir,
  "tcell_ORA_gobp_CONTEXT_ONLY_egenes.csv"
)

out_kegg_static <- file.path(
  out_dir,
  "tcell_ORA_kegg_STATIC_ONLY_egenes.csv"
)

out_kegg_context <- file.path(
  out_dir,
  "tcell_ORA_kegg_CONTEXT_ONLY_egenes.csv"
)

out_combined_pdf <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_faceted_dotplot.pdf"
)

out_combined_png <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_faceted_dotplot.png"
)

out_reactome_pdf <- file.path(
  out_dir,
  "tcell_ORA_reactome_static_only_vs_context_only_dotplot.pdf"
)

out_reactome_png <- file.path(
  out_dir,
  "tcell_ORA_reactome_static_only_vs_context_only_dotplot.png"
)

out_gobp_pdf <- file.path(
  out_dir,
  "tcell_ORA_gobp_static_only_vs_context_only_dotplot.pdf"
)

out_gobp_png <- file.path(
  out_dir,
  "tcell_ORA_gobp_static_only_vs_context_only_dotplot.png"
)

out_kegg_pdf <- file.path(
  out_dir,
  "tcell_ORA_kegg_static_only_vs_context_only_dotplot.pdf"
)

out_kegg_png <- file.path(
  out_dir,
  "tcell_ORA_kegg_static_only_vs_context_only_dotplot.png"
)

out_program_pdf <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_program_summary.pdf"
)

out_program_png <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_program_summary.png"
)

out_program_tsv <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_program_summary.tsv"
)

out_alluvial_pdf <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_alluvial.pdf"
)

out_alluvial_png <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_alluvial.png"
)

out_alluvial_tsv <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_alluvial_data.tsv"
)

out_alluvial_selected_terms <- file.path(
  out_dir,
  "tcell_ORA_static_only_vs_context_only_selected_terms.tsv"
)


# =============================================================================
# Settings
# =============================================================================

qv_cutoff <- 0.05

# Number of top terms shown per gene set within each database.
show_n_per_panel <- 12

# Columns excluded from the context-dependent set.
exclude_cols <- c(
  "pval_main",
  "pval_ge_CCT"
)

# Minimum number of mapped genes needed to run ORA.
minimum_genes_for_ora <- 5

# Alluvial settings.
alluvial_fdr_cutoff <- 0.05
alluvial_min_gene_count <- 3
# one representative pathway per program keeps the right axis readable
alluvial_terms_per_program <- as.integer(Sys.getenv("ALLUVIAL_TERMS_PER_PROGRAM", "1"))

# Main alluvial and program-summary plots use Reactome + GO:BP by default.
include_kegg_in_alluvial <- FALSE
include_kegg_in_program_plot <- FALSE


# =============================================================================
# Colors
# =============================================================================

static_only_color <- "#D7E0EA"
dynamic_only_color <- "#C989AE"

gene_set_colors <- setNames(
  c(static_only_color, dynamic_only_color),
  c(SET1, SET2)
)

# Biological-program palette.
# The original grey #828282 is lightened here.
biological_program_colors <- c(
  "T-cell activation / cytokine signaling" = "#FBE6C8",
  "Antigen presentation / interferon"       = "#FDC978",
  "Leukocyte migration / chemotaxis"        = "#BCBB43",
  "Cell adhesion / immune synapse"           = "#E270AD",
  "Translation / ribosome"                   = "#9F7ACC",
  "RNA processing / surveillance"            = "#D7E8D0",
  "Cell cycle / DNA replication"             = "#A8D7E7",
  "Metabolic / mitochondrial response"       = "#FDC978"
)

# Dot-plot FDR colors.
fdr_low_color <- "#D8CDEA"
fdr_high_color <- "#C96B63"

# Neutral pathway-node color.
pathway_node_color <- "#F3F3F3"


# =============================================================================
# General helper functions
# =============================================================================

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}


safe_enrich <- function(expr) {

  tryCatch(
    expr,
    error = function(e) {
      message("Enrichment failed: ", e$message)
      NULL
    }
  )
}


save_enrich_table <- function(x, file) {

  if (is.null(x)) {
    fwrite(data.table(), file)
    return(invisible(NULL))
  }

  df <- as.data.frame(x)

  if (nrow(df) == 0) {
    fwrite(data.table(), file)
  } else {
    write.csv(
      df,
      file,
      row.names = FALSE
    )
  }

  invisible(NULL)
}


convert_to_entrez <- function(genes, label) {

  genes <- unique(as.character(genes))

  genes <- genes[
    !is.na(genes) &
      genes != ""
  ]

  if (length(genes) == 0) {

    message(label, " has 0 genes.")

    return(
      data.frame(
        SYMBOL = character(),
        ENTREZID = character()
      )
    )
  }

  mapped <- suppressMessages(
    bitr(
      genes,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
  )

  mapped <- unique(mapped)

  cat(
    label,
    " mapped:",
    uniqueN(mapped$SYMBOL),
    "of",
    length(genes),
    "genes; Entrez mappings:",
    nrow(mapped),
    "\n"
  )

  mapped
}


run_ora <- function(
    entrez_ids,
    background_entrez,
    label
) {

  ids <- unique(as.character(entrez_ids))

  ids <- ids[
    !is.na(ids) &
      ids != ""
  ]

  universe_ids <- unique(as.character(background_entrez))

  universe_ids <- universe_ids[
    !is.na(universe_ids) &
      universe_ids != ""
  ]

  # Ensure every query gene is contained in the supplied universe.
  ids <- intersect(
    ids,
    universe_ids
  )

  cat(
    "\nRunning ORA for",
    label,
    "\n"
  )

  cat(
    "Query Entrez IDs:",
    length(ids),
    "\n"
  )

  cat(
    "Background Entrez IDs:",
    length(universe_ids),
    "\n"
  )

  if (length(ids) < minimum_genes_for_ora) {

    message(
      "Too few mapped genes for ORA: ",
      label
    )

    return(
      list(
        reactome = NULL,
        gobp = NULL,
        kegg = NULL
      )
    )
  }

  reactome <- safe_enrich(
    enrichPathway(
      gene = ids,
      universe = universe_ids,
      organism = "human",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      readable = TRUE
    )
  )

  gobp <- safe_enrich(
    enrichGO(
      gene = ids,
      universe = universe_ids,
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      readable = TRUE
    )
  )

  kegg <- safe_enrich(
    enrichKEGG(
      gene = ids,
      universe = universe_ids,
      organism = "hsa",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH"
    )
  )

  list(
    reactome = reactome,
    gobp = gobp,
    kegg = kegg
  )
}


parse_gene_ratio <- function(x) {

  vapply(
    as.character(x),
    function(xx) {

      parts <- strsplit(
        xx,
        "/",
        fixed = TRUE
      )[[1]]

      if (length(parts) != 2) {
        return(NA_real_)
      }

      numerator <- safe_numeric(parts[1])
      denominator <- safe_numeric(parts[2])

      if (
        !is.finite(numerator) ||
        !is.finite(denominator) ||
        denominator == 0
      ) {
        return(NA_real_)
      }

      numerator / denominator
    },
    numeric(1)
  )
}


split_gene_ids <- function(x) {

  x <- as.character(x)

  x <- x[
    !is.na(x) &
      x != ""
  ]

  if (length(x) == 0) {
    return(character())
  }

  genes <- unlist(
    strsplit(
      x,
      "/",
      fixed = TRUE
    ),
    use.names = FALSE
  )

  genes <- trimws(genes)

  unique(
    genes[
      !is.na(genes) &
        genes != ""
    ]
  )
}


count_unique_gene_ids <- function(x) {
  length(split_gene_ids(x))
}


clean_term_label <- function(x) {

  x <- as.character(x)

  x <- gsub(
    "Nonsense Mediated Decay \\(NMD\\)",
    "NMD",
    x,
    ignore.case = TRUE
  )

  x <- gsub(
    "Nonsense Mediated Decay",
    "NMD",
    x,
    ignore.case = TRUE
  )

  x <- gsub(
    "Eukaryotic Translation",
    "Eukaryotic translation",
    x,
    ignore.case = TRUE
  )

  x <- gsub(
    paste0(
      "SRP-dependent cotranslational protein ",
      "targeting to membrane"
    ),
    "SRP-dependent protein targeting",
    x,
    ignore.case = TRUE
  )

  x <- gsub(
    paste0(
      "Immunoregulatory interactions between ",
      "a Lymphoid and a non-Lymphoid cell"
    ),
    "Immunoregulatory cell interactions",
    x,
    ignore.case = TRUE
  )

  x <- gsub(
    paste0(
      "Response of EIF2AK4 \\(GCN2\\) ",
      "to amino acid deficiency"
    ),
    "EIF2AK4/GCN2 amino acid response",
    x,
    ignore.case = TRUE
  )

  x
}


# =============================================================================
# Assign detailed biological programs
#
# Ordering matters. More specific patterns are evaluated before broad patterns.
# =============================================================================

assign_biological_program <- function(description) {

  term <- tolower(as.character(description))

  fifelse(

    # -------------------------------------------------------------------------
    # Migration and chemotaxis
    # -------------------------------------------------------------------------

    grepl(
      paste0(
        "chemotaxis|chemokine|cell migration|",
        "leukocyte migration|lymphocyte migration|",
        "taxis|cell motility|locomotion"
      ),
      term
    ),
    "Leukocyte migration / chemotaxis",

    fifelse(

      # -----------------------------------------------------------------------
      # Adhesion and immune synapse
      # -----------------------------------------------------------------------

      grepl(
        paste0(
          "cell adhesion|cell-cell adhesion|",
          "leukocyte adhesion|integrin|",
          "immune synapse|immunological synapse|",
          "extracellular matrix|collagen|",
          "cytoskeleton|actin filament"
        ),
        term
      ),
      "Cell adhesion / immune synapse",

      fifelse(

        # ---------------------------------------------------------------------
        # Antigen presentation and interferon
        # ---------------------------------------------------------------------

        grepl(
          paste0(
            "antigen processing|antigen presentation|",
            "mhc class|major histocompatibility|",
            "interferon|viral defense|viral response|",
            "response to virus|defense response to virus|",
            "innate antiviral"
          ),
          term
        ),
        "Antigen presentation / interferon",

        fifelse(

          # -------------------------------------------------------------------
          # T-cell activation, immune signaling and cytokines
          # -------------------------------------------------------------------

          grepl(
            paste0(
              "t cell activation|t-cell activation|",
              "t cell differentiation|t-cell differentiation|",
              "lymphocyte activation|lymphocyte differentiation|",
              "cytokine|interleukin|immune signaling|",
              "immunoregulatory|costimulatory|",
              "t cell receptor|t-cell receptor|",
              "adaptive immune|leukocyte activation|",
              "humoral immune|immune response"
            ),
            term
          ),
          "T-cell activation / cytokine signaling",

          fifelse(

            # -----------------------------------------------------------------
            # Translation
            # -----------------------------------------------------------------

            grepl(
              paste0(
                "translation|ribosome|ribosomal|",
                "peptide chain|protein targeting|",
                "srp-dependent|selenocysteine|",
                "aminoacyl-trna|translation initiation|",
                "translation elongation|translation termination"
              ),
              term
            ),
            "Translation / ribosome",

            fifelse(

              # ---------------------------------------------------------------
              # RNA processing and surveillance
              # ---------------------------------------------------------------

              grepl(
                paste0(
                  "rna processing|rna metabolism|",
                  "metabolism of rna|mrna processing|",
                  "rna splicing|mrna splicing|",
                  "nonsense-mediated|nmd|",
                  "rna surveillance|rna stability|",
                  "rna degradation|rna catabolic|",
                  "mrna transport|rna transport"
                ),
                term
              ),
              "RNA processing / surveillance",

              fifelse(

                # -------------------------------------------------------------
                # Cell cycle, DNA and nucleotide biology
                # -------------------------------------------------------------

                grepl(
                  paste0(
                    "cell cycle|mitotic|mitosis|",
                    "nuclear division|chromosome segregation|",
                    "sister chromatid|dna replication|",
                    "dna repair|dna damage|chromatin|",
                    "nucleotide|purine|pyrimidine|",
                    "ribonucleotide|nucleoside"
                  ),
                  term
                ),
                "Cell cycle / DNA replication",

                fifelse(

                  # -----------------------------------------------------------
                  # Metabolic, lipid and mitochondrial biology
                  # -----------------------------------------------------------

                  grepl(
                    paste0(
                      "mitochond|oxidative phosphorylation|",
                      "respiratory chain|electron transport|",
                      "lipid|fatty acid|cholesterol|",
                      "metabolism|metabolic|catabolic|",
                      "biosynthesis|amino acid|cofactor|",
                      "response to lipid|cellular respiration"
                    ),
                    term
                  ),
                  "Metabolic / mitochondrial response",

                  "Other"
                )
              )
            )
          )
        )
      )
    )
  )
}


# =============================================================================
# Collapse redundant terms to representative pathway labels
# =============================================================================

make_representative_label <- function(description) {

  term <- clean_term_label(description)
  lower <- tolower(term)

  fifelse(
    grepl(
      "cell-cell adhesion|cell adhesion",
      lower
    ),
    "Cell adhesion",

    fifelse(
      grepl(
        "regulation of cell migration|cell migration",
        lower
      ),
      "Cell migration",

      fifelse(
        grepl(
          "chemotaxis|chemokine",
          lower
        ),
        "Chemotaxis and chemokine signaling",

        fifelse(
          grepl(
            "mitotic nuclear division|nuclear division|mitosis",
            lower
          ),
          "Mitotic cell division",

          fifelse(
            grepl(
              "dna replication",
              lower
            ),
            "DNA replication",

            fifelse(
              grepl(
                "dna repair|dna damage",
                lower
              ),
              "DNA damage and repair",

              fifelse(
                grepl(
                  "metabolism of rna|rna metabolism",
                  lower
                ),
                "RNA metabolism",

                fifelse(
                  grepl(
                    "rna splicing|mrna splicing",
                    lower
                  ),
                  "RNA splicing",

                  fifelse(
                    grepl(
                      "nonsense-mediated|nmd",
                      lower
                    ),
                    "Nonsense-mediated RNA decay",

                    fifelse(
                      grepl(
                        "translation|ribosome|ribosomal",
                        lower
                      ),
                      "Translation and ribosome",

                      fifelse(
                        grepl(
                          "antigen processing|antigen presentation",
                          lower
                        ),
                        "Antigen processing and presentation",

                        fifelse(
                          grepl(
                            "interferon",
                            lower
                          ),
                          "Interferon signaling",

                          fifelse(
                            grepl(
                              "t cell activation|t-cell activation",
                              lower
                            ),
                            "T-cell activation",

                            fifelse(
                              grepl(
                                "t cell receptor|t-cell receptor",
                                lower
                              ),
                              "T-cell receptor signaling",

                              fifelse(
                                grepl(
                                  "cytokine|interleukin",
                                  lower
                                ),
                                "Cytokine signaling",

                                fifelse(
                                  grepl(
                                    "cellular response to lipid|response to lipid",
                                    lower
                                  ),
                                  "Cellular response to lipid",

                                  fifelse(
                                    grepl(
                                      "oxidative phosphorylation|respiratory chain",
                                      lower
                                    ),
                                    "Mitochondrial respiration",

                                    term
                                  )
                                )
                              )
                            )
                          )
                        )
                      )
                    )
                  )
                )
              )
            )
          )
        )
      )
    )
  )
}


# =============================================================================
# Convert enrichment result object to a standard table
# =============================================================================

make_enrichment_table <- function(
    enrich_obj,
    database_name,
    gene_set_name
) {

  if (is.null(enrich_obj)) {
    return(data.table())
  }

  df <- as.data.frame(enrich_obj)

  if (nrow(df) == 0) {
    return(data.table())
  }

  dt_out <- as.data.table(df)

  required_columns <- c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust",
    "geneID"
  )

  missing_columns <- setdiff(
    required_columns,
    names(dt_out)
  )

  if (length(missing_columns) > 0) {

    warning(
      "Missing enrichment columns for ",
      database_name,
      " / ",
      gene_set_name,
      ": ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )

    return(data.table())
  }

  dt_out[, Database := database_name]
  dt_out[, gene_set := gene_set_name]

  dt_out[, GeneRatio_num := parse_gene_ratio(GeneRatio)]

  dt_out[, neglog10_FDR := -log10(p.adjust)]

  dt_out[
    is.infinite(neglog10_FDR),
    neglog10_FDR := NA_real_
  ]

  dt_out[, Description_clean := clean_term_label(Description)]

  dt_out[, biological_program := assign_biological_program(
    Description_clean
  )]

  dt_out[, representative_pathway := make_representative_label(
    Description_clean
  )]

  dt_out[, unique_gene_count := vapply(
    geneID,
    count_unique_gene_ids,
    integer(1)
  )]

  dt_out
}


# =============================================================================
# Prepare supplementary dot-plot data for one database
# =============================================================================

prep_one_database <- function(
    static_enrich,
    context_enrich,
    database_name,
    top_n = 12
) {

  static_dt <- make_enrichment_table(
    static_enrich,
    database_name,
    SET1
  )

  context_dt <- make_enrichment_table(
    context_enrich,
    database_name,
    SET2
  )

  dtp <- rbindlist(
    list(
      static_dt,
      context_dt
    ),
    fill = TRUE
  )

  if (nrow(dtp) == 0) {
    return(data.table())
  }

  dtp <- dtp[
    !is.na(Description_clean) &
      !is.na(p.adjust) &
      !is.na(GeneRatio_num)
  ]

  if (nrow(dtp) == 0) {
    return(data.table())
  }

  finite_values <- dtp[
    is.finite(neglog10_FDR),
    neglog10_FDR
  ]

  finite_max <- if (length(finite_values) > 0) {
    max(finite_values, na.rm = TRUE)
  } else {
    10
  }

  dtp[
    !is.finite(neglog10_FDR),
    neglog10_FDR := finite_max + 1
  ]

  top_terms <- dtp[
    order(
      p.adjust,
      -GeneRatio_num
    ),
    .SD[
      seq_len(
        min(.N, top_n)
      )
    ],
    by = gene_set
  ]

  keep_terms <- unique(top_terms$Description_clean)

  dtp <- dtp[
    Description_clean %in% keep_terms
  ]

  dtp[, gene_set := factor(
    gene_set,
    levels = c(
      SET1,
      SET2
    )
  )]

  dtp
}


make_y_factor <- function(plot_dt) {

  if (nrow(plot_dt) == 0) {
    return(plot_dt)
  }

  plot_dt[, y_id := paste(
    Database,
    gene_set,
    Description_clean,
    sep = "___"
  )]

  level_dt <- plot_dt[
    ,
    .(
      best_fdr = min(
        p.adjust,
        na.rm = TRUE
      ),

      max_ratio = max(
        GeneRatio_num,
        na.rm = TRUE
      )
    ),
    by = .(
      Database,
      gene_set,
      y_id
    )
  ]

  level_dt <- level_dt[
    order(
      Database,
      gene_set,
      -best_fdr,
      max_ratio
    )
  ]

  plot_dt[, y_id := factor(
    y_id,
    levels = level_dt$y_id
  )]

  plot_dt
}


label_y <- function(x) {
  sub("^.*___.*___", "", x)
}


make_ora_dotplot <- function(
    plot_dt,
    title,
    subtitle,
    n_database = NULL
) {

  if (nrow(plot_dt) == 0) {

    return(
      ggplot() +
        annotate(
          "text",
          x = 0,
          y = 0,
          label = "No significant terms",
          size = 6
        ) +
        theme_void() +
        labs(
          title = title,
          subtitle = subtitle
        )
    )
  }

  p <- ggplot(
    plot_dt,
    aes(
      x = GeneRatio_num,
      y = y_id,
      size = Count,
      fill = neglog10_FDR
    )
  ) +

    geom_point(
      shape = 21,
      alpha = 0.92,
      color = "gray30",
      stroke = 0.35
    ) +

    scale_y_discrete(
      labels = label_y
    ) +

    scale_fill_gradient(
      low = fdr_low_color,
      high = fdr_high_color,
      name = expression(-log[10]("FDR"))
    ) +

    scale_size_continuous(
      range = c(
        2.5,
        8.5
      ),
      name = "Count"
    ) +

    scale_x_continuous(
      labels = function(x) sprintf("%.2f", x),
      expand = expansion(
        mult = c(
          0.02,
          0.08
        )
      )
    ) +

    labs(
      title = title,
      subtitle = subtitle,
      x = "Gene ratio",
      y = NULL
    ) +

    theme_minimal(
      base_size = 14
    ) +

    theme(
      plot.title = element_text(
        size = 22,
        face = "bold",
        margin = margin(b = 5)
      ),

      plot.subtitle = element_text(
        size = 12.5,
        color = "gray35",
        margin = margin(b = 14)
      ),

      strip.text = element_text(
        size = 13,
        face = "bold",
        color = "gray20"
      ),

      strip.background = element_rect(
        fill = "#F3F3F3",
        color = NA
      ),

      axis.title.x = element_text(
        size = 15,
        face = "bold",
        margin = margin(t = 10)
      ),

      axis.text.x = element_text(
        size = 11.5,
        color = "gray25"
      ),

      axis.text.y = element_text(
        size = 10.2,
        color = "gray20"
      ),

      panel.grid.major.y = element_line(
        color = "#EAEAEA",
        linewidth = 0.35
      ),

      panel.grid.major.x = element_line(
        color = "#EFEFEF",
        linewidth = 0.35
      ),

      panel.grid.minor = element_blank(),

      legend.title = element_text(
        size = 11,
        face = "bold"
      ),

      legend.text = element_text(
        size = 10
      ),

      plot.margin = margin(
        18,
        22,
        18,
        18
      )
    )

  if (
    !is.null(n_database) &&
    n_database == 1
  ) {

    p <- p +
      facet_grid(
        . ~ gene_set,
        scales = "free_y",
        space = "free_y"
      )

  } else {

    p <- p +
      facet_grid(
        Database ~ gene_set,
        scales = "free_y",
        space = "free_y"
      )
  }

  p
}


print_top <- function(x, label) {

  cat(
    "\n===",
    label,
    "===\n"
  )

  if (is.null(x)) {
    cat("No result object.\n")
    return(invisible(NULL))
  }

  df <- as.data.frame(x)

  if (nrow(df) == 0) {
    cat("No significant terms.\n")
    return(invisible(NULL))
  }

  keep_cols <- intersect(
    c(
      "Description",
      "GeneRatio",
      "Count",
      "p.adjust",
      "geneID"
    ),
    names(df)
  )

  print(
    head(
      df[
        ,
        keep_cols,
        drop = FALSE
      ],
      10
    )
  )
}


# =============================================================================
# Read input table
# =============================================================================

dt <- fread(
  egene_file
)

required_cols <- c(
  "Gene",
  "pval_column",
  "ACAT_p",
  "top_MarkerID",
  "top_pval",
  "qv"
)

missing_cols <- setdiff(
  required_cols,
  names(dt)
)

if (length(missing_cols) > 0) {

  stop(
    "Missing columns in input file: ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}

dt <- dt[
  !is.na(Gene) &
    Gene != "" &
    !is.na(pval_column) &
    pval_column != ""
]

dt[, Gene := as.character(Gene)]
dt[, pval_column := as.character(pval_column)]

dt_sig <- dt[
  !is.na(qv) &
    qv < qv_cutoff
]

cat(
  "Input file:",
  egene_file,
  "\n"
)

cat(
  "Total rows:",
  nrow(dt),
  "\n"
)

cat(
  "Significant rows with qv <",
  qv_cutoff,
  ":",
  nrow(dt_sig),
  "\n"
)


# =============================================================================
# Define background universe = ALL TESTED GENES (step3_longformat)
# =============================================================================

tested_dt <- fread(
  tested_file,
  select = "Gene"
)

background_genes <- unique(
  as.character(tested_dt$Gene)
)

background_genes <- background_genes[
  !is.na(background_genes) &
    background_genes != ""
]


# =============================================================================
# Define main-effect and context-dependent gene sets
# =============================================================================

main_genes <- unique(
  dt_sig[
    pval_column == "pval_main",
    Gene
  ]
)

context_genes <- unique(
  dt_sig[
    !(pval_column %in% exclude_cols),
    Gene
  ]
)

shared_genes <- intersect(
  main_genes,
  context_genes
)

static_only_genes <- setdiff(
  main_genes,
  context_genes
)

context_only_genes <- setdiff(
  context_genes,
  main_genes
)

context_columns <- sort(
  unique(
    dt_sig[
      !(pval_column %in% exclude_cols),
      pval_column
    ]
  )
)


# =============================================================================
# Choose the two ORA sets by MODE
#   exclusive -> static-only vs context-only (shared removed)
#   inclusive -> main (all) vs context (all), overlapping
# =============================================================================

if (MODE == "exclusive") {
  set1_genes <- static_only_genes
  set2_genes <- context_only_genes
} else {
  set1_genes <- main_genes
  set2_genes <- context_genes
}


# =============================================================================
# Verify exclusivity (exclusive mode only)
# =============================================================================

if (MODE == "exclusive") {

  exclusive_overlap <- intersect(
    set1_genes,
    set2_genes
  )

  if (length(exclusive_overlap) > 0) {

    stop(
      "Static-only and context-dependent-only gene sets overlap unexpectedly."
    )
  }

} else {
  exclusive_overlap <- character()
}


# =============================================================================
# Print gene-set counts
# =============================================================================

cat("\n")
cat("MODE:", MODE, "\n")
cat("Main-effect eGenes:", length(main_genes), "\n")
cat("Context-dependent eGenes:", length(context_genes), "\n")
cat("Shared eGenes:", length(shared_genes), "\n")
cat("Static-only eGenes:", length(static_only_genes), "\n")
cat("Context-dependent-only eGenes:", length(context_only_genes), "\n")
cat(SET1, "set N:", length(set1_genes), "\n")
cat(SET2, "set N:", length(set2_genes), "\n")
cat("Background tested genes:", length(background_genes), "\n")

cat(
  "Context-dependent columns:",
  length(context_columns),
  "\n"
)

cat(
  paste(
    context_columns,
    collapse = ", "
  ),
  "\n"
)


# =============================================================================
# Save gene membership tables
# =============================================================================

gene_summary <- data.table(
  gene_set = c(
    SET1,
    SET2
  ),

  definition = c(
    paste0(
      "Significant pval_main eGene; not significant for any ",
      "context-dependent column"
    ),
    paste0(
      "Significant for >=1 context-dependent column; ",
      "not significant for pval_main"
    )
  ),

  n_genes = c(
    length(set1_genes),
    length(set2_genes)
  )
)

fwrite(
  gene_summary,
  out_gene_summary,
  sep = "\t"
)

gene_overlap_summary <- data.table(
  category = c(
    "Static-only",
    "Shared",
    "Context-dependent-only"
  ),

  n_genes = c(
    length(static_only_genes),
    length(shared_genes),
    length(context_only_genes)
  )
)

fwrite(
  gene_overlap_summary,
  out_gene_overlap,
  sep = "\t"
)

gene_membership <- data.table(
  Gene = sort(
    unique(
      c(
        main_genes,
        context_genes
      )
    )
  )
)

gene_membership[
  ,
  significant_main := Gene %in% main_genes
]

gene_membership[
  ,
  significant_context := Gene %in% context_genes
]

gene_membership[
  ,
  gene_set := fcase(
    significant_main & !significant_context,
    "Static-only",

    significant_main & significant_context,
    "Shared",

    !significant_main & significant_context,
    "Context-dependent-only",

    default = "Neither"
  )
]

fwrite(
  gene_membership,
  out_gene_membership,
  sep = "\t"
)

context_count <- dt_sig[
  !(pval_column %in% exclude_cols),
  .(
    n_egenes = uniqueN(Gene)
  ),
  by = pval_column
][
  order(-n_egenes)
]

fwrite(
  context_count,
  out_context_count,
  sep = "\t"
)


# =============================================================================
# Convert gene sets to Entrez IDs
# =============================================================================

entrez_background <- convert_to_entrez(
  background_genes,
  "Background"
)

entrez_static_only <- convert_to_entrez(
  set1_genes,
  SET1
)

entrez_context_only <- convert_to_entrez(
  set2_genes,
  SET2
)


# =============================================================================
# Run ORA
# =============================================================================

ora_static_only <- run_ora(
  entrez_ids = entrez_static_only$ENTREZID,
  background_entrez = entrez_background$ENTREZID,
  label = SET1
)

ora_context_only <- run_ora(
  entrez_ids = entrez_context_only$ENTREZID,
  background_entrez = entrez_background$ENTREZID,
  label = SET2
)


# =============================================================================
# Save enrichment tables
# =============================================================================

save_enrich_table(
  ora_static_only$reactome,
  out_reactome_static
)

save_enrich_table(
  ora_context_only$reactome,
  out_reactome_context
)

save_enrich_table(
  ora_static_only$gobp,
  out_gobp_static
)

save_enrich_table(
  ora_context_only$gobp,
  out_gobp_context
)

save_enrich_table(
  ora_static_only$kegg,
  out_kegg_static
)

save_enrich_table(
  ora_context_only$kegg,
  out_kegg_context
)


# =============================================================================
# Prepare supplementary dot-plot data
# =============================================================================

reactome_plot_dt <- prep_one_database(
  ora_static_only$reactome,
  ora_context_only$reactome,
  "Reactome",
  top_n = show_n_per_panel
)

gobp_plot_dt <- prep_one_database(
  ora_static_only$gobp,
  ora_context_only$gobp,
  "GO:BP",
  top_n = show_n_per_panel
)

kegg_plot_dt <- prep_one_database(
  ora_static_only$kegg,
  ora_context_only$kegg,
  "KEGG",
  top_n = show_n_per_panel
)

plot_all_dt <- rbindlist(
  list(
    reactome_plot_dt,
    gobp_plot_dt,
    kegg_plot_dt
  ),
  fill = TRUE
)

plot_all_dt <- make_y_factor(
  plot_all_dt
)

subtitle_text <- paste0(
  SET1, " N = ",
  length(set1_genes),
  " | ", SET2, " N = ",
  length(set2_genes),
  " | Shared genes: ",
  length(shared_genes),
  if (MODE == "exclusive") " (excluded)" else " (in both)",
  " | Background N = ",
  uniqueN(entrez_background$ENTREZID)
)


# =============================================================================
# Full supplementary dot plot
# =============================================================================

p_all <- make_ora_dotplot(
  plot_all_dt,
  paste0(
    "ORA: ", SET1, " versus ", SET2, " T-cell eGenes"
  ),
  subtitle_text,
  n_database = 3
)

ggsave(
  out_combined_pdf,
  p_all,
  width = 12.5,
  height = 13.5,
  bg = "white"
)

ggsave(
  out_combined_png,
  p_all,
  width = 12.5,
  height = 13.5,
  dpi = 450,
  bg = "white"
)


# =============================================================================
# Individual database plots
# =============================================================================

reactome_plot_dt <- make_y_factor(
  reactome_plot_dt
)

gobp_plot_dt <- make_y_factor(
  gobp_plot_dt
)

kegg_plot_dt <- make_y_factor(
  kegg_plot_dt
)

p_reactome <- make_ora_dotplot(
  reactome_plot_dt,
  paste0(
    "Reactome ORA: ", SET1, " versus ", SET2, " T-cell eGenes"
  ),
  subtitle_text,
  n_database = 1
)

p_gobp <- make_ora_dotplot(
  gobp_plot_dt,
  paste0(
    "GO:BP ORA: ", SET1, " versus ", SET2, " T-cell eGenes"
  ),
  subtitle_text,
  n_database = 1
)

p_kegg <- make_ora_dotplot(
  kegg_plot_dt,
  paste0(
    "KEGG ORA: ", SET1, " versus ", SET2, " T-cell eGenes"
  ),
  subtitle_text,
  n_database = 1
)

ggsave(
  out_reactome_pdf,
  p_reactome,
  width = 11.5,
  height = 7.8,
  bg = "white"
)

ggsave(
  out_reactome_png,
  p_reactome,
  width = 11.5,
  height = 7.8,
  dpi = 450,
  bg = "white"
)

ggsave(
  out_gobp_pdf,
  p_gobp,
  width = 11.5,
  height = 8.5,
  bg = "white"
)

ggsave(
  out_gobp_png,
  p_gobp,
  width = 11.5,
  height = 8.5,
  dpi = 450,
  bg = "white"
)

ggsave(
  out_kegg_pdf,
  p_kegg,
  width = 11.5,
  height = 7.8,
  bg = "white"
)

ggsave(
  out_kegg_png,
  p_kegg,
  width = 11.5,
  height = 7.8,
  dpi = 450,
  bg = "white"
)


# =============================================================================
# Build biological-program source table
# =============================================================================

program_source_dt <- rbindlist(
  list(
    make_enrichment_table(
      ora_static_only$reactome,
      "Reactome",
      SET1
    ),

    make_enrichment_table(
      ora_context_only$reactome,
      "Reactome",
      SET2
    ),

    make_enrichment_table(
      ora_static_only$gobp,
      "GO:BP",
      SET1
    ),

    make_enrichment_table(
      ora_context_only$gobp,
      "GO:BP",
      SET2
    ),

    if (include_kegg_in_program_plot) {
      make_enrichment_table(
        ora_static_only$kegg,
        "KEGG",
        SET1
      )
    } else {
      data.table()
    },

    if (include_kegg_in_program_plot) {
      make_enrichment_table(
        ora_context_only$kegg,
        "KEGG",
        SET2
      )
    } else {
      data.table()
    }
  ),
  fill = TRUE
)

program_source_dt <- program_source_dt[
  !is.na(p.adjust) &
    is.finite(p.adjust) &
    biological_program != "Other"
]


# =============================================================================
# Biological-program summary
# =============================================================================

if (nrow(program_source_dt) == 0) {

  warning(
    "No enriched terms available for the biological-program summary."
  )

} else {

  program_summary <- program_source_dt[
    ,
    .(
      n_terms = uniqueN(
        paste(
          Database,
          Description_clean,
          sep = "___"
        )
      ),

      best_fdr = min(
        p.adjust,
        na.rm = TRUE
      ),

      best_neglog10_FDR = max(
        -log10(p.adjust),
        na.rm = TRUE
      ),

      median_gene_ratio = median(
        GeneRatio_num,
        na.rm = TRUE
      ),

      contributing_gene_ids = paste(
        geneID,
        collapse = "/"
      )
    ),
    by = .(
      gene_set,
      biological_program
    )
  ]

  program_summary[
    ,
    unique_contributing_genes := vapply(
      contributing_gene_ids,
      count_unique_gene_ids,
      integer(1)
    )
  ]

  program_summary[
    ,
    contributing_gene_ids := NULL
  ]

  program_summary[
    ,
    gene_set := factor(
      gene_set,
      levels = c(
        SET1,
        SET2
      )
    )
  ]

  program_summary[
    ,
    biological_program := factor(
      biological_program,
      levels = rev(
        names(biological_program_colors)
      )
    )
  ]

  fwrite(
    program_summary,
    out_program_tsv,
    sep = "\t"
  )

  p_program <- ggplot(
    program_summary,
    aes(
      x = gene_set,
      y = biological_program,
      size = unique_contributing_genes,
      fill = best_neglog10_FDR
    )
  ) +

    geom_point(
      shape = 21,
      alpha = 0.93,
      color = "#444444",
      stroke = 0.4
    ) +

    scale_fill_gradient(
      low = fdr_low_color,
      high = fdr_high_color,
      name = expression(
        "Best " * -log[10]("FDR")
      )
    ) +

    scale_size_continuous(
      range = c(
        3.5,
        10
      ),
      name = "Unique genes"
    ) +

    labs(
      title = paste0(
        "Biological programs enriched among ", SET1, " and ",
        SET2, " T-cell eGenes"
      ),

      subtitle = paste0(
        "Reactome + GO:BP; ",
        if (MODE == "exclusive") "shared eGenes excluded; " else "shared eGenes in both sets; ",
        "tested-gene ORA background"
      ),

      x = NULL,
      y = NULL
    ) +

    theme_minimal(
      base_size = 14
    ) +

    theme(
      plot.title = element_text(
        size = 20,
        face = "bold",
        color = "#222222",
        margin = margin(b = 5)
      ),

      plot.subtitle = element_text(
        size = 12,
        color = "#555555",
        margin = margin(b = 13)
      ),

      axis.text.x = element_text(
        size = 12.5,
        face = "bold",
        color = "#222222"
      ),

      axis.text.y = element_text(
        size = 11.5,
        color = "#222222"
      ),

      panel.grid.major.y = element_line(
        color = "#EAEAEA",
        linewidth = 0.35
      ),

      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),

      legend.title = element_text(
        size = 10.5,
        face = "bold"
      ),

      legend.text = element_text(
        size = 9.5
      ),

      plot.margin = margin(
        18,
        22,
        18,
        18
      )
    )

  ggsave(
    out_program_pdf,
    p_program,
    width = 9.2,
    height = 6.2,
    bg = "white"
  )

  ggsave(
    out_program_png,
    p_program,
    width = 9.2,
    height = 6.2,
    dpi = 450,
    bg = "white"
  )
}


# =============================================================================
# Main alluvial plot
#
# Gene set -> biological program -> representative pathway
# =============================================================================

alluvial_source_dt <- rbindlist(
  list(
    make_enrichment_table(
      ora_static_only$reactome,
      "Reactome",
      SET1
    ),

    make_enrichment_table(
      ora_context_only$reactome,
      "Reactome",
      SET2
    ),

    make_enrichment_table(
      ora_static_only$gobp,
      "GO:BP",
      SET1
    ),

    make_enrichment_table(
      ora_context_only$gobp,
      "GO:BP",
      SET2
    ),

    if (include_kegg_in_alluvial) {
      make_enrichment_table(
        ora_static_only$kegg,
        "KEGG",
        SET1
      )
    } else {
      data.table()
    },

    if (include_kegg_in_alluvial) {
      make_enrichment_table(
        ora_context_only$kegg,
        "KEGG",
        SET2
      )
    } else {
      data.table()
    }
  ),
  fill = TRUE
)

alluvial_source_dt <- alluvial_source_dt[
  !is.na(p.adjust) &
    is.finite(p.adjust) &
    p.adjust < alluvial_fdr_cutoff &
    biological_program != "Other" &
    unique_gene_count >= alluvial_min_gene_count
]


# =============================================================================
# Create alluvial plot if terms pass filters
# =============================================================================

if (nrow(alluvial_source_dt) == 0) {

  warning(
    paste0(
      "No pathways passed the alluvial filters. ",
      "Consider reducing alluvial_min_gene_count or increasing ",
      "alluvial_fdr_cutoff."
    )
  )

} else {

  # ---------------------------------------------------------------------------
  # Collapse redundant raw terms within each database
  # ---------------------------------------------------------------------------

  collapsed_dt <- alluvial_source_dt[
    ,
    .(
      p.adjust = min(
        p.adjust,
        na.rm = TRUE
      ),

      neglog10_FDR = max(
        -log10(p.adjust),
        na.rm = TRUE
      ),

      combined_gene_ids = paste(
        geneID,
        collapse = "/"
      )
    ),
    by = .(
      gene_set,
      biological_program,
      representative_pathway,
      Database
    )
  ]

  collapsed_dt[
    ,
    unique_gene_count := vapply(
      combined_gene_ids,
      count_unique_gene_ids,
      integer(1)
    )
  ]

  collapsed_dt <- collapsed_dt[
    unique_gene_count >= alluvial_min_gene_count
  ]

  # ---------------------------------------------------------------------------
  # Select representative pathways independently within each program
  #
  # Ranking is based on the best FDR observed across either exclusive gene set.
  # ---------------------------------------------------------------------------

  pathway_rank_dt <- collapsed_dt[
    ,
    .(
      best_fdr = min(
        p.adjust,
        na.rm = TRUE
      ),

      max_gene_count = max(
        unique_gene_count,
        na.rm = TRUE
      )
    ),
    by = .(
      biological_program,
      representative_pathway
    )
  ]

  pathway_rank_dt <- pathway_rank_dt[
    order(
      biological_program,
      best_fdr,
      -max_gene_count
    )
  ]

  selected_pathway_dt <- pathway_rank_dt[
    ,
    .SD[
      seq_len(
        min(
          .N,
          alluvial_terms_per_program
        )
      )
    ],
    by = biological_program
  ]

  fwrite(
    selected_pathway_dt,
    out_alluvial_selected_terms,
    sep = "\t"
  )

  selected_pathway_dt[
    ,
    selection_key := paste(
      biological_program,
      representative_pathway,
      sep = "___"
    )
  ]

  collapsed_dt[
    ,
    selection_key := paste(
      biological_program,
      representative_pathway,
      sep = "___"
    )
  ]

  alluvial_dt <- collapsed_dt[
    selection_key %in% selected_pathway_dt$selection_key
  ]

  # ---------------------------------------------------------------------------
  # Combine the same representative pathway across databases
  # ---------------------------------------------------------------------------

  alluvial_dt <- alluvial_dt[
    ,
    .(
      p.adjust = min(
        p.adjust,
        na.rm = TRUE
      ),

      neglog10_FDR = max(
        neglog10_FDR,
        na.rm = TRUE
      ),

      combined_gene_ids = paste(
        combined_gene_ids,
        collapse = "/"
      ),

      databases = paste(
        sort(unique(Database)),
        collapse = " + "
      )
    ),
    by = .(
      gene_set,
      biological_program,
      representative_pathway
    )
  ]

  alluvial_dt[
    ,
    unique_gene_count := vapply(
      combined_gene_ids,
      count_unique_gene_ids,
      integer(1)
    )
  ]

  alluvial_dt <- alluvial_dt[
    unique_gene_count >= alluvial_min_gene_count
  ]

  alluvial_dt[
    ,
    pathway_label := paste0(
      str_wrap(
        representative_pathway,
        width = 22
      ),
      "\n(",
      databases,
      ")"
    )
  ]

  alluvial_dt[
    ,
    gene_set := factor(
      gene_set,
      levels = c(
        SET1,
        SET2
      )
    )
  ]

  alluvial_dt[
    ,
    biological_program := factor(
      biological_program,
      levels = names(
        biological_program_colors
      )
    )
  ]

  alluvial_dt <- alluvial_dt[
    !is.na(biological_program)
  ]

  fwrite(
    alluvial_dt,
    out_alluvial_tsv,
    sep = "\t"
  )

  # ---------------------------------------------------------------------------
  # Node colors
  # ---------------------------------------------------------------------------

  pathway_node_colors <- setNames(
    rep(
      pathway_node_color,
      uniqueN(alluvial_dt$pathway_label)
    ),
    unique(alluvial_dt$pathway_label)
  )

  all_node_colors <- c(
    gene_set_colors,
    biological_program_colors,
    pathway_node_colors
  )

  # ---------------------------------------------------------------------------
  # Alluvial plot
  # ---------------------------------------------------------------------------

  p_alluvial <- ggplot(
    alluvial_dt,
    aes(
      axis1 = gene_set,
      axis2 = biological_program,
      axis3 = pathway_label,
      y = unique_gene_count
    )
  ) +

    geom_alluvium(
      aes(
        fill = gene_set
      ),
      width = 0.17,
      alpha = 0.78,
      knot.pos = 0.44,
      color = NA
    ) +

    scale_fill_manual(
      values = gene_set_colors,
      name = "Gene set",
      drop = FALSE
    ) +

    ggnewscale::new_scale_fill() +

    geom_stratum(
      aes(
        fill = after_stat(stratum)
      ),
      width = 0.19,
      color = "#5A5A5A",
      linewidth = 0.35,
      alpha = 0.98
    ) +

    scale_fill_manual(
      values = all_node_colors,
      guide = "none"
    ) +

    geom_text(
      stat = "stratum",
      aes(
        label = after_stat(stratum)
      ),
      size = 5.1,
      color = "#000000",
      lineheight = 0.95,
      check_overlap = FALSE
    ) +

    scale_x_discrete(
      limits = c(
        "Gene set",
        "Biological program",
        "Representative pathway"
      ),
      expand = c(
        0.08,
        0.08
      )
    ) +

    scale_y_continuous(
      expand = expansion(
        mult = c(
          0.01,
          0.04
        )
      )
    ) +

    labs(
      title = paste0(
        "Biological programs enriched among ", SET1, " and ",
        SET2, " T-cell eGenes"
      ),

      subtitle = paste0(
        if (MODE == "exclusive") "Mutually exclusive eGene sets; " else "Overlapping eGene sets; ",
        "Reactome + GO:BP; ",
        "ribbon width represents unique contributing genes | FDR < ",
        alluvial_fdr_cutoff
      ),

      x = NULL,
      y = "Cumulative gene-pathway overlap"
    ) +

    theme_minimal(
      base_size = 12
    ) +

    theme(
      plot.title = element_text(
        size = 18,
        face = "bold",
        color = "#222222",
        margin = margin(b = 5)
      ),

      plot.subtitle = element_text(
        size = 10.7,
        color = "#555555",
        margin = margin(b = 12)
      ),

      axis.text.x = element_text(
        size = 14.5,
        face = "bold",
        color = "#000000",
        margin = margin(t = 8)
      ),

      axis.text.y = element_blank(),

      axis.ticks = element_blank(),

      axis.title.y = element_text(
        size = 14.5,
        color = "#000000",
        margin = margin(r = 7)
      ),

      panel.grid = element_blank(),

      legend.position = "bottom",

      legend.title = element_text(
        size = 12.5,
        face = "bold"
      ),

      legend.text = element_text(
        size = 12
      ),

      legend.key.width = unit(
        1.7,
        "cm"
      ),

      plot.margin = margin(
        16,
        30,
        16,
        30
      )
    )

  ggsave(
    out_alluvial_pdf,
    p_alluvial,
    width = 16.5,
    height = 10.5,
    bg = "white"
  )

  ggsave(
    out_alluvial_png,
    p_alluvial,
    width = 16.5,
    height = 10.5,
    dpi = 500,
    bg = "white"
  )
}


# =============================================================================
# Print top terms
# =============================================================================

print_top(
  ora_static_only$reactome,
  paste(SET1, "Reactome top terms")
)

print_top(
  ora_context_only$reactome,
  paste(SET2, "Reactome top terms")
)

print_top(
  ora_static_only$gobp,
  paste(SET1, "GO:BP top terms")
)

print_top(
  ora_context_only$gobp,
  paste(SET2, "GO:BP top terms")
)

print_top(
  ora_static_only$kegg,
  paste(SET1, "KEGG top terms")
)

print_top(
  ora_context_only$kegg,
  paste(SET2, "KEGG top terms")
)


# =============================================================================
# Completion summary
# =============================================================================

cat("\n")
cat("============================================================\n")
cat("DONE  (MODE =", MODE, ")\n")
cat("Output dir:", out_dir, "\n")
cat("============================================================\n")
