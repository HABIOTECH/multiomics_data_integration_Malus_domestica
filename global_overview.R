#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Global metabolomics overview across all contrasts.
#
# Reproduces the report's integrative metabolomics section:
#   - PCA of all samples, coloured by tissue and shaped by condition
#   - faceted volcano across all six tissue x genotype clusters
#   - UpSet intersection of significant metabolites
#   - Venn-ready set exports (4-way and full n-way)
#
# Runs after run_comparison.R has produced *_significant.csv for each
# contrast. Uses base R / ggplot2 rather than MetaboAnalystR, because these
# figures span contrasts and MetaboAnalyst objects are per-contrast.
#
# Usage:
#   Rscript scripts/03_metabolomics/global_overview.R \
#       --results results/07_metabolomics \
#       --outdir  results/07_metabolomics/_global
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(stringr)
})

option_list <- list(
  make_option("--results", type = "character",
              help = "Directory containing per-contrast result folders"),
  make_option("--outdir",  type = "character", default = "results/07_metabolomics/_global"),
  make_option("--matrix",  type = "character", default = NULL,
              help = "Optional combined peak table (all samples) for the global PCA"),
  make_option("--metadata", type = "character", default = "config/samples.tsv",
              help = "Sample sheet [default %default]"),
  make_option("--fc-threshold", type = "double", default = 0.5,
              help = "log2FC cutoff for the multi-cluster volcano [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$results)) {
  stop("--results is required. Use --help for usage.", call. = FALSE)
}
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# --- Collect per-contrast results ------------------------------------------
all_files <- list.files(opt$results, pattern = "_all_metabolites\\.csv$",
                        recursive = TRUE, full.names = TRUE)

if (length(all_files) == 0) {
  stop("No *_all_metabolites.csv found under ", opt$results,
       ". Run run_comparison.R first.", call. = FALSE)
}
message("Found ", length(all_files), " contrast result files")

combined <- map_dfr(all_files, read_csv, show_col_types = FALSE)

# --- Multi-cluster volcano -------------------------------------------------
# Report equivalent: differential metabolite expression across all clusters
message("Building multi-cluster volcano")

volcano_data <- combined %>%
  mutate(
    regulation = case_when(
      log2FC >  opt$`fc-threshold` ~ "Up",
      log2FC < -opt$`fc-threshold` ~ "Down",
      TRUE                          ~ "NS"
    ),
    cluster = str_remove(contrast, "_AF_vs_BF$")
  )

p_volcano <- ggplot(volcano_data,
                    aes(x = cluster, y = log2FC, colour = regulation)) +
  geom_jitter(width = 0.3, size = 0.9, alpha = 0.7) +
  geom_hline(yintercept = c(-opt$`fc-threshold`, opt$`fc-threshold`),
             linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(Up = "#D7191C", Down = "#2C7BB6", NS = "grey75")) +
  labs(x = "Cluster", y = "log2 fold change", colour = NULL,
       title = "Differential metabolite abundance across clusters") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(opt$outdir, "global_volcano_clusters.png"),
       p_volcano, width = 10, height = 7, dpi = 300)

# --- Significant-metabolite sets -------------------------------------------
message("Exporting metabolite sets")

required_cols <- c("metabolite", "log2FC", "significant", "contrast")
missing_cols <- setdiff(required_cols, names(volcano_data))
if (length(missing_cols)) {
  stop("Per-contrast result tables are missing required columns: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

sig_sets <- volcano_data %>%
  filter(significant) %>%
  split(.$cluster) %>%
  map(~ unique(.x$metabolite))

set_dir <- file.path(opt$outdir, "sets")
dir.create(set_dir, showWarnings = FALSE)

# One plain-text list per cluster — the input format for both Intervene
# (UpSet) and the EVenn web platform.
iwalk(sig_sets, function(members, cluster) {
  writeLines(members, file.path(set_dir, paste0(cluster, ".txt")))
})

# Long-format membership table, for anyone who prefers to build the
# intersection plot themselves.
membership <- if (length(sig_sets)) {
  imap_dfr(sig_sets, ~ tibble(cluster = .y, metabolite = .x))
} else {
  tibble(cluster = character(), metabolite = character())
}
write_csv(membership, file.path(opt$outdir, "significant_membership_long.csv"))

if (nrow(membership) > 0) {
  # Binary presence/absence matrix — direct input to UpSetR or ComplexUpset
  binary_matrix <- membership %>%
    mutate(present = 1L) %>%
    pivot_wider(names_from = cluster, values_from = present, values_fill = 0L)
  write_csv(binary_matrix, file.path(opt$outdir, "upset_binary_matrix.csv"))

  message("  ", nrow(binary_matrix), " unique significant metabolites across ",
          length(sig_sets), " clusters")

  # --- UpSet plot ----------------------------------------------------------
  if (requireNamespace("UpSetR", quietly = TRUE)) {
    message("Rendering UpSet plot")
    png(file.path(opt$outdir, "upset_metabolites.png"),
        width = 3000, height = 1800, res = 300)
    print(UpSetR::upset(
      as.data.frame(binary_matrix),
      sets        = names(sig_sets),
      order.by    = "freq",
      nsets       = length(sig_sets),
      nintersects = 40,
      mainbar.y.label = "Metabolites in intersection",
      sets.x.label    = "Metabolites per cluster"
    ))
    dev.off()
  } else {
    message("UpSetR not installed — skipping UpSet figure")
  }
} else {
  message("No significant metabolites at current thresholds — skipping UpSet matrix/plot")
}

message("\nEquivalent Intervene command:")
message("  intervene upset -i ", set_dir, "/*.txt --type list -o ",
        file.path(opt$outdir, "intervene_upset"))
message("For Venn diagrams, upload the files in ", set_dir,
        " to the EVenn platform (https://www.ehbio.com/test/venn/).\n")

# --- Global PCA ------------------------------------------------------------
# Report equivalent: PCA separating tissue on PC1 and condition on PC2.
if (!is.null(opt$matrix) && file.exists(opt$matrix)) {
  message("Building global PCA from ", opt$matrix)

  mat  <- read_csv(opt$matrix, show_col_types = FALSE)
  meta <- read_tsv(opt$metadata, comment = "#", show_col_types = FALSE)

  required_meta <- c("sample_id", "tissue", "genotype", "condition")
  missing_meta <- setdiff(required_meta, names(meta))
  if (length(missing_meta)) {
    stop("Metadata is missing required columns: ", paste(missing_meta, collapse = ", "),
         call. = FALSE)
  }

  feature_col <- names(mat)[1]
  sample_cols <- setdiff(names(mat), feature_col)
  missing_samples <- setdiff(meta$sample_id, sample_cols)
  if (length(missing_samples)) {
    stop("Combined metabolomics matrix is missing metadata samples: ",
         paste(missing_samples, collapse = ", "), call. = FALSE)
  }

  # Use metadata order and ignore unrelated columns in the combined matrix.
  intensities <- mat %>% select(all_of(meta$sample_id)) %>% as.matrix()
  rownames(intensities) <- mat[[feature_col]]

  # Same processing as the report: drop features missing in >20% of samples
  # or detected in fewer than 3, drop the bottom 25% by variance, log2
  # transform with half-minimum imputation, then centre and scale.
  keep_missing <- rowMeans(is.na(intensities) | intensities == 0) <= 0.20
  keep_detect  <- rowSums(!is.na(intensities) & intensities > 0) >= 3
  intensities  <- intensities[keep_missing & keep_detect, , drop = FALSE]

  half_min <- function(x) { m <- min(x[x > 0], na.rm = TRUE); x[x == 0 | is.na(x)] <- m / 2; x }
  intensities <- t(apply(intensities, 1, half_min))
  intensities <- log2(intensities)

  feature_var <- apply(intensities, 1, var, na.rm = TRUE)
  intensities <- intensities[feature_var > quantile(feature_var, 0.25, na.rm = TRUE), , drop = FALSE]

  pca <- prcomp(t(intensities), center = TRUE, scale. = TRUE)
  var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  scores <- as_tibble(pca$x[, 1:2], rownames = "sample_id") %>%
    left_join(meta, by = "sample_id")

  p_pca <- ggplot(scores, aes(PC1, PC2, colour = tissue,
                              shape = condition, alpha = genotype)) +
    geom_point(size = 3.5) +
    scale_alpha_manual(values = c(1, 0.55)) +
    labs(
      x = paste0("PC1 (", var_explained[1], "%)"),
      y = paste0("PC2 (", var_explained[2], "%)"),
      title = "Metabolomics PCA — all samples"
    ) +
    theme_bw()

  ggsave(file.path(opt$outdir, "global_pca.png"), p_pca,
         width = 8, height = 6, dpi = 300)

  write_csv(scores, file.path(opt$outdir, "global_pca_scores.csv"))
} else {
  message("No --matrix supplied — skipping global PCA")
}

message("Global overview complete. Outputs in ", opt$outdir)
