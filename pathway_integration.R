#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Gene–metabolite KEGG pathway integration
#
# Inputs are analysis tables, not raw data:
#   genes.csv       : EntrezID, log2FoldChange, optionally padj
#   metabolites.csv : KEGG, and either log2FC or log2.FC.; optionally p_value
#                     or significant
#
# The metabolite table must already contain KEGG compound IDs. ID annotation
# is intentionally kept outside this script because mapping provenance should
# be documented for each dataset.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(pathview)
  library(KEGGREST)
  library(clusterProfiler)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
})

option_list <- list(
  make_option("--genes", type = "character",
              help = "CSV with EntrezID, log2FoldChange, optionally padj"),
  make_option("--metabolites", type = "character",
              help = "Annotated CSV with KEGG compound IDs and log2 fold change"),
  make_option("--outdir", type = "character", default = "results/08_integration"),
  make_option("--organism", type = "character", default = NULL,
              help = "KEGG organism code for the gene IDs (required)"),
  make_option("--gene-limit", type = "double", default = 1.0),
  make_option("--metabolite-limit", type = "double", default = 0.5),
  make_option("--pvalue-cutoff", type = "double", default = 0.05),
  make_option("--qvalue-cutoff", type = "double", default = 0.2)
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$genes) || is.null(opt$metabolites) || is.null(opt$organism)) {
  stop("--genes, --metabolites, and --organism are required. Use --help for usage.",
       call. = FALSE)
}
if (!file.exists(opt$genes)) stop("Gene table not found: ", opt$genes, call. = FALSE)
if (!file.exists(opt$metabolites)) stop("Metabolite table not found: ", opt$metabolites, call. = FALSE)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

PATHWAYS_OF_INTEREST <- c(
  "Vitamin B6 metabolism"                       = "00750",
  "Galactose metabolism"                        = "00052",
  "Starch and sucrose metabolism"               = "00500",
  "Alanine, aspartate and glutamate metabolism" = "00250",
  "Glycerophospholipid metabolism"              = "00564",
  "Phenylpropanoid biosynthesis"                = "00940",
  "Plant hormone signal transduction"           = "04075"
)

GENE_LIMITS       <- c(-opt$`gene-limit`, opt$`gene-limit`)
METABOLITE_LIMITS <- c(-opt$`metabolite-limit`, opt$`metabolite-limit`)

# --- Gene input -------------------------------------------------------------
genes_raw <- read_csv(opt$genes, show_col_types = FALSE)
required_gene_cols <- c("EntrezID", "log2FoldChange")
missing_gene_cols <- setdiff(required_gene_cols, names(genes_raw))
if (length(missing_gene_cols)) {
  stop("Gene table is missing required columns: ", paste(missing_gene_cols, collapse = ", "),
       call. = FALSE)
}

gene_df <- genes_raw %>%
  filter(!is.na(EntrezID), EntrezID != "", EntrezID != "None",
         !is.na(log2FoldChange)) %>%
  mutate(EntrezID = as.character(EntrezID)) %>%
  group_by(EntrezID) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = if ("padj" %in% names(genes_raw)) min(padj, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

gene_df$padj[is.infinite(gene_df$padj)] <- NA_real_
gene_vector <- setNames(gene_df$log2FoldChange, gene_df$EntrezID)

if ("padj" %in% names(genes_raw)) {
  sig_gene_df <- gene_df %>%
    filter(!is.na(padj), padj < opt$`pvalue-cutoff`,
           abs(log2FoldChange) >= opt$`gene-limit`)
} else {
  warning("Gene table has no padj column; KEGG enrichment will use fold-change threshold only.")
  sig_gene_df <- gene_df %>% filter(abs(log2FoldChange) >= opt$`gene-limit`)
}
significant_genes <- sig_gene_df$EntrezID
message("Genes: ", length(gene_vector), " mapped; ", length(significant_genes),
        " selected for enrichment")

# --- Metabolite input -------------------------------------------------------
met_raw <- read_csv(opt$metabolites, show_col_types = FALSE)
if (!"KEGG" %in% names(met_raw)) {
  stop("Metabolite table must contain a KEGG compound-ID column named KEGG.", call. = FALSE)
}
fc_col <- if ("log2FC" %in% names(met_raw)) {
  "log2FC"
} else if ("log2.FC." %in% names(met_raw)) {
  "log2.FC."
} else {
  stop("Metabolite table must contain log2FC or log2.FC.", call. = FALSE)
}

met_df <- met_raw %>%
  transmute(
    KEGG = sub("^cpd:", "", as.character(KEGG)),
    log2FC = .data[[fc_col]],
    p_value = if ("p_value" %in% names(met_raw)) p_value else NA_real_,
    significant_input = if ("significant" %in% names(met_raw)) as.logical(significant) else NA
  ) %>%
  filter(!is.na(KEGG), KEGG != "", KEGG != "NA", !is.na(log2FC)) %>%
  group_by(KEGG) %>%
  summarise(
    log2FC = mean(log2FC, na.rm = TRUE),
    p_value = suppressWarnings(min(p_value, na.rm = TRUE)),
    significant_input = if (all(is.na(significant_input))) NA else any(significant_input, na.rm = TRUE),
    .groups = "drop"
  )
met_df$p_value[is.infinite(met_df$p_value)] <- NA_real_

met_df <- met_df %>%
  mutate(
    significant = case_when(
      !is.na(significant_input) ~ significant_input,
      !is.na(p_value) ~ p_value < opt$`pvalue-cutoff` & abs(log2FC) >= opt$`metabolite-limit`,
      TRUE ~ abs(log2FC) >= opt$`metabolite-limit`
    )
  )
metabolite_vector <- setNames(met_df$log2FC, met_df$KEGG)
message("Metabolites: ", length(metabolite_vector), " mapped KEGG compounds")

# --- Pathway rendering ------------------------------------------------------
render_pathway <- function(pathway_id) {
  pathview(
    gene.data   = gene_vector,
    cpd.data    = metabolite_vector,
    pathway.id  = pathway_id,
    species     = opt$organism,
    gene.idtype = "entrez",
    limit       = list(gene = GENE_LIMITS, cpd = METABOLITE_LIMITS),
    kegg.native = TRUE,
    same.layer  = FALSE,
    out.suffix  = paste0("gene_metabolite_", pathway_id)
  )
}

old_wd <- getwd()
setwd(opt$outdir)
on.exit(setwd(old_wd), add = TRUE)
for (pathway_name in names(PATHWAYS_OF_INTEREST)) {
  pathway_id <- PATHWAYS_OF_INTEREST[[pathway_name]]
  message("Rendering: ", pathway_name, " (", pathway_id, ")")
  tryCatch(render_pathway(pathway_id),
           error = function(e) warning("  failed for ", pathway_id, ": ", conditionMessage(e)))
}
setwd(old_wd)

# --- KEGG over-representation ----------------------------------------------
message("Running KEGG enrichment")
kegg_enrich <- if (length(significant_genes)) {
  tryCatch(
    enrichKEGG(
      gene = significant_genes,
      universe = names(gene_vector),
      organism = opt$organism,
      keyType = "ncbi-geneid",
      pvalueCutoff = opt$`pvalue-cutoff`,
      qvalueCutoff = opt$`qvalue-cutoff`
    ),
    error = function(e) { warning("enrichKEGG failed: ", conditionMessage(e)); NULL }
  )
} else NULL

if (!is.null(kegg_enrich) && nrow(as.data.frame(kegg_enrich)) > 0) {
  ggsave(file.path(opt$outdir, "kegg_enrichment_barplot.pdf"),
         barplot(kegg_enrich, showCategory = 15), width = 10, height = 8)
  ggsave(file.path(opt$outdir, "kegg_enrichment_dotplot.pdf"),
         dotplot(kegg_enrich, showCategory = 15), width = 10, height = 8)
  write_csv(as.data.frame(kegg_enrich),
            file.path(opt$outdir, "kegg_enrichment_summary.csv"))
} else {
  message("No enriched pathways at the current cutoffs (or enrichment unavailable).")
}

# --- Per-pathway feature summary -------------------------------------------
summarise_pathways <- function() {
  rows <- lapply(names(PATHWAYS_OF_INTEREST), function(pathway_name) {
    pathway_id <- PATHWAYS_OF_INTEREST[[pathway_name]]
    resource <- paste0("path:", opt$organism, pathway_id)
    entry <- tryCatch(keggGet(resource)[[1]],
                      error = function(e) { warning("KEGG lookup failed: ", resource); NULL })
    if (is.null(entry)) return(NULL)

    pathway_genes <- if ("GENE" %in% names(entry)) names(entry$GENE) else character(0)
    pathway_compounds <- if ("COMPOUND" %in% names(entry)) names(entry$COMPOUND) else character(0)

    data.frame(
      pathway = pathway_name,
      total_genes = sum(gene_df$EntrezID %in% pathway_genes),
      sig_genes_up = sum(sig_gene_df$EntrezID[sig_gene_df$log2FoldChange > 0] %in% pathway_genes),
      sig_genes_down = sum(sig_gene_df$EntrezID[sig_gene_df$log2FoldChange < 0] %in% pathway_genes),
      total_metabolites = sum(met_df$KEGG %in% pathway_compounds),
      sig_metabolites_up = sum(met_df$KEGG[met_df$significant & met_df$log2FC > 0] %in% pathway_compounds),
      sig_metabolites_down = sum(met_df$KEGG[met_df$significant & met_df$log2FC < 0] %in% pathway_compounds),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

summary_data <- summarise_pathways()
if (nrow(summary_data) > 0) {
  write_csv(summary_data, file.path(opt$outdir, "pathway_summary.csv"))
  summary_long <- pivot_longer(summary_data, -pathway,
                               names_to = "category", values_to = "count")
  p <- ggplot(summary_long, aes(x = pathway, y = count, fill = category)) +
    geom_col(position = "dodge") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Gene and metabolite changes by pathway",
         x = "Pathway", y = "Count", fill = "Category")
  ggsave(file.path(opt$outdir, "pathway_summary_plot.pdf"), p, width = 12, height = 8)
}

message("Integration complete. Outputs in: ", opt$outdir)
