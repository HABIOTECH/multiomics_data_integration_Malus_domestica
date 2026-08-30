#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Metabolomics step library — MetaboAnalystR
#
# Each function below reproduces one figure block from the study report. The
# functions are sourced by run_comparison.R and are not intended to be called
# directly.
#
# Tested with MetaboAnalystR 3.3.0. Argument lists for several plotting
# functions changed in the 4.x series; if you upgrade, check
# PlotHeatMap(), PlotVolcano() and PlotCorrHeatMap() first — those three
# carry the most positional arguments.
#
# Every function takes and returns the mSet object, following MetaboAnalystR
# convention, so steps chain cleanly.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MetaboAnalystR)
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# --- Analysis constants ----------------------------------------------------
# These reproduce the thresholds used in the study report.
P_THRESHOLD      <- 0.05     # raw p-value, two-sample t-test
FC_THRESHOLD     <- 1.5      # fold change (linear), not log2
VIP_THRESHOLD    <- 1.5      # interpretive VIP threshold from the study report
VAR_FILTER_PCT   <- 25       # bottom % of low-variance features removed
MISSING_MAX_PCT  <- 20       # features with more missing values are dropped
N_TOP_METABOLITES <- 10      # top up/down metabolites plotted individually
PERMUTATIONS     <- 100      # PLS-DA permutation test
IMG_DPI          <- 300
IMG_FORMAT       <- "png"

# ---------------------------------------------------------------------------
# Step 1 — Load, sanity check, filter, normalise
#
# Reproduces: normalisation QC panels (report Figure 1)
#
# Scripted workflow:
#   - MetaboAnalystR sanity checks
#   - remaining zeros/missing replaced with half the feature minimum
#   - bottom 25% low-variance features filtered out (IQR)
#   - median normalisation across samples
#   - log2 transformation
#
# Note: the original study report also describes an explicit >20% missingness /
# <3-sample detection filter. That threshold is implemented explicitly in the
# cross-sample PCA in global_overview.R, but is not reimplemented here because
# MetaboAnalystR input/sanity handling is version-sensitive.
# ---------------------------------------------------------------------------
step_preprocess <- function(data_file, out_prefix) {
  message("  [1/6] Preprocessing and normalisation")

  mSet <- InitDataObjects("pktable", "stat", FALSE)
  mSet <- Read.TextData(mSet, data_file, "colu", "disc")
  mSet <- SanityCheckData(mSet)

  # Half-minimum imputation of missing/zero values
  mSet <- ReplaceMin(mSet)

  # Remove near-constant and low-variance features
  mSet <- FilterVariable(mSet, "iqr", VAR_FILTER_PCT, "F", 0, TRUE)

  mSet <- PreparePrenormData(mSet)

  # Median normalisation + log2 transformation, no scaling at this stage
  mSet <- Normalization(mSet, "MedianNorm", "LogNorm", "NULL",
                        ratio = FALSE, ratioNum = 20)

  # QC panels: feature-wise and sample-wise, before vs after normalisation
  mSet <- PlotNormSummary(mSet, paste0(out_prefix, "norm_feature_"),
                          IMG_FORMAT, IMG_DPI, width = NA)
  mSet <- PlotSampleNormSummary(mSet, paste0(out_prefix, "norm_sample_"),
                                IMG_FORMAT, IMG_DPI, width = NA)

  mSet
}

# ---------------------------------------------------------------------------
# Step 2 — Principal Component Analysis (unsupervised)
#
# Reproduces, per contrast: PCA biplot with metabolite loading arrows,
# pairwise component distribution panels, and the 2D scores plot with
# 95% confidence ellipses. (Report Figures 2-4 and their equivalents.)
# ---------------------------------------------------------------------------
step_pca <- function(mSet, out_prefix) {
  message("  [2/6] PCA")

  mSet <- PCA.Anal(mSet)

  # Pairwise distribution across the first 5 components
  mSet <- PlotPCAPairSummary(mSet, paste0(out_prefix, "pca_pair_"),
                             IMG_FORMAT, IMG_DPI, width = NA, 5)

  # Scree plot — how much variance each component carries
  mSet <- PlotPCAScree(mSet, paste0(out_prefix, "pca_scree_"),
                       IMG_FORMAT, IMG_DPI, width = NA, 5)

  # Scores plot, PC1 vs PC2, 95% confidence ellipses, group names shown
  mSet <- PlotPCA2DScore(mSet, paste0(out_prefix, "pca_scores_"),
                         IMG_FORMAT, IMG_DPI, width = NA,
                         pcx = 1, pcy = 2, reg = 0.95, show = 1, grey.scale = 0)

  # Biplot — samples and metabolite loading vectors on the same axes
  mSet <- PlotPCABiplot(mSet, paste0(out_prefix, "pca_biplot_"),
                        IMG_FORMAT, IMG_DPI, width = NA, inx1 = 1, inx2 = 2)

  mSet <- PlotPCALoading(mSet, paste0(out_prefix, "pca_loading_"),
                         IMG_FORMAT, IMG_DPI, width = NA, inx1 = 1, inx2 = 2)

  mSet
}

# ---------------------------------------------------------------------------
# Step 3 — PLS-DA (supervised)
#
# Reproduces: VIP score plot with abundance heatmap strip, component
# distribution panels, scores plot with 95% ellipses, cross-validation
# performance, and the permutation test.
# (Report Figures 5-7 and their equivalents.)
#
# The permutation test is NOT in the original report but is included here
# deliberately: PLS-DA will separate two groups even when no real signal
# exists, and a supervised separation without a permutation p-value is not
# publishable evidence. It costs a few seconds to run.
# ---------------------------------------------------------------------------
step_plsda <- function(mSet, out_prefix) {
  message("  [3/6] PLS-DA")

  mSet <- PLSR.Anal(mSet, reg = TRUE)

  mSet <- PlotPLSPairSummary(mSet, paste0(out_prefix, "pls_pair_"),
                             IMG_FORMAT, IMG_DPI, width = NA, 5)

  mSet <- PlotPLS2DScore(mSet, paste0(out_prefix, "pls_scores_"),
                         IMG_FORMAT, IMG_DPI, width = NA,
                         inx1 = 1, inx2 = 2, reg = 0.95, show = 1, grey.scale = 0)

  # Cross-validation: Q2 / R2 across components
  mSet <- PLSDA.CV(mSet, methodName = "L", compNum = 5, choice = "Q2")
  mSet <- PlotPLS.Classification(mSet, paste0(out_prefix, "pls_cv_"),
                                 IMG_FORMAT, IMG_DPI, width = NA)

  # VIP scores for component 1, top 15 features, with abundance heatmap strip
  mSet <- PlotPLS.Imp(mSet, paste0(out_prefix, "pls_vip_"),
                      IMG_FORMAT, IMG_DPI, width = NA,
                      type = "vip", feat.nm = "Comp. 1",
                      feat.num = 15, color.BW = FALSE)

  # Permutation test — is the observed separation better than chance?
  mSet <- PLSDA.Permut(mSet, num = PERMUTATIONS, type = "accu")
  mSet <- PlotPLS.Permutation(mSet, paste0(out_prefix, "pls_permutation_"),
                              IMG_FORMAT, IMG_DPI, width = NA)

  mSet
}

# ---------------------------------------------------------------------------
# Step 4 — Univariate statistics
#
# Reproduces: two-sample t-test plot, fold-change plot, volcano plot.
# (Report Figures 8, 9, 12 and their equivalents.)
#
# The report used unadjusted p-values. FDR correction is available by
# switching the `nonpar`/adjustment argument below; see PIPELINE_SOP.md
# for the rationale on when to switch.
# ---------------------------------------------------------------------------
step_univariate <- function(mSet, out_prefix) {
  message("  [4/6] t-test, fold change, volcano")

  # Unpaired two-sample t-test, equal variance assumed, raw p-values
  mSet <- Ttests.Anal(mSet, nonpar = FALSE, threshp = P_THRESHOLD,
                      paired = FALSE, equal.var = TRUE,
                      pvalType = "raw", all_results = TRUE)
  mSet <- PlotTT(mSet, paste0(out_prefix, "ttest_"),
                 IMG_FORMAT, IMG_DPI, width = NA)

  # Fold change between the two conditions
  mSet <- FC.Anal(mSet, fc.thresh = FC_THRESHOLD, cmp.type = 0, paired = FALSE)
  mSet <- PlotFC(mSet, paste0(out_prefix, "foldchange_"),
                 IMG_FORMAT, IMG_DPI, width = NA)

  # Volcano: combines the two above
  mSet <- Volcano.Anal(mSet, paired = FALSE,
                       fcthresh = FC_THRESHOLD, cmpType = 0,
                       nonpar = FALSE, threshp = P_THRESHOLD,
                       equal.var = TRUE, pval.type = "raw")
  mSet <- PlotVolcano(mSet, paste0(out_prefix, "volcano_"),
                      plotLbl = 1, plotTheme = 0,
                      IMG_FORMAT, IMG_DPI, width = NA)

  mSet
}

# ---------------------------------------------------------------------------
# Step 5 — Top regulated metabolites
#
# Reproduces: the individual box plots for the top 10 up- and top 10
# down-regulated metabolites shown in the report for each contrast
# (e.g. Figures 10-11), plus a CSV of the ranked table behind them.
# ---------------------------------------------------------------------------
step_top_metabolites <- function(mSet, out_prefix, out_dir) {
  message("  [5/6] Top significant up/down metabolites")

  tt <- mSet$analSet$tt
  fc <- mSet$analSet$fc
  if (is.null(tt) || is.null(fc) || is.null(tt$p.value) || is.null(fc$fc.log)) {
    warning("    univariate results absent — run step_univariate first")
    return(mSet)
  }

  ranked <- tibble(
    metabolite = names(tt$p.value),
    p_value    = as.numeric(tt$p.value),
    log2FC     = as.numeric(fc$fc.log[names(tt$p.value)])
  ) %>%
    filter(!is.na(log2FC), p_value < P_THRESHOLD, abs(log2FC) >= log2(FC_THRESHOLD))

  top_up <- ranked %>%
    filter(log2FC > 0) %>%
    arrange(desc(log2FC)) %>%
    head(N_TOP_METABOLITES)

  top_down <- ranked %>%
    filter(log2FC < 0) %>%
    arrange(log2FC) %>%
    head(N_TOP_METABOLITES)

  write_csv(bind_rows(
    mutate(top_up, direction = "up"),
    mutate(top_down, direction = "down")
  ), file.path(out_dir, "top_regulated_metabolites.csv"))

  # One box plot per selected metabolite. Keep the last valid mSet even if one
  # compound plot fails.
  for (cmpd in c(top_up$metabolite, top_down$metabolite)) {
    safe <- gsub("[^A-Za-z0-9._-]", "_", cmpd)
    mSet <- tryCatch(
      PlotCmpdSummary(mSet, cmpd,
                      paste0(out_prefix, "cmpd_", safe, "_"),
                      "NA", 1, IMG_FORMAT, IMG_DPI),
      error = function(e) {
        warning("    plot failed for ", cmpd, ": ", conditionMessage(e))
        mSet
      }
    )
  }

  mSet
}

# ---------------------------------------------------------------------------
# Step 6 — Clustering and correlation structure
#
# Reproduces: MetaboAnalystR heatmap, hierarchical clustering dendrogram,
# and pairwise Pearson correlation matrix on the processed data object.
# (Report Figures 13-15 and their equivalents.)
# ---------------------------------------------------------------------------
step_clustering <- function(mSet, out_prefix) {
  message("  [6/6] Heatmap, dendrogram, correlation matrix")

  mSet <- PlotHeatMap(mSet, paste0(out_prefix, "heatmap_"),
                      IMG_FORMAT, IMG_DPI, width = NA,
                      dataOpt   = "norm",
                      scaleOpt  = "row",
                      smplDist  = "euclidean",
                      clstDist  = "ward.D",
                      palette   = "bwm",
                      viewOpt   = "overview",
                      rowV      = TRUE,
                      colV      = TRUE,
                      border    = TRUE)

  mSet <- PlotHCTree(mSet, paste0(out_prefix, "dendrogram_"),
                     IMG_FORMAT, IMG_DPI, width = NA,
                     smplDist = "euclidean", clstDist = "ward.D")

  mSet <- PlotCorrHeatMap(mSet, paste0(out_prefix, "correlation_"),
                          IMG_FORMAT, IMG_DPI, width = NA,
                          target  = "col",
                          cor.method = "pearson",
                          colors  = "bwm",
                          viewOpt = "overview",
                          fix.col = FALSE,
                          no.clst = FALSE,
                          top     = FALSE,
                          topNum  = 999)

  mSet
}

# ---------------------------------------------------------------------------
# Export the significant-feature list for downstream set analysis
#
# The UpSet and Venn figures in the report are built from these per-contrast
# lists. Writing them here keeps global_overview.R free of MetaboAnalyst
# internals.
# ---------------------------------------------------------------------------
export_significant <- function(mSet, contrast_id, out_dir) {
  tt  <- mSet$analSet$tt
  fc  <- mSet$analSet$fc

  if (is.null(tt) || is.null(fc)) {
    warning("  no univariate results to export for ", contrast_id)
    return(invisible(NULL))
  }

  results <- tibble(
    metabolite = names(tt$p.value),
    p_value    = as.numeric(tt$p.value),
    log2FC     = as.numeric(fc$fc.log[names(tt$p.value)])
  ) %>%
    mutate(
      significant = p_value < P_THRESHOLD & abs(log2FC) >= log2(FC_THRESHOLD),
      direction   = case_when(
        significant & log2FC > 0 ~ "up",
        significant & log2FC < 0 ~ "down",
        TRUE                     ~ "ns"
      ),
      contrast = contrast_id
    ) %>%
    arrange(p_value)

  write_csv(results, file.path(out_dir, paste0(contrast_id, "_all_metabolites.csv")))
  write_csv(filter(results, significant),
            file.path(out_dir, paste0(contrast_id, "_significant.csv")))

  invisible(results)
}
