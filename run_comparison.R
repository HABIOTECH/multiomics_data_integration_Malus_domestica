#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Run the full metabolomics workflow for one contrast.
#
# Reproduces every per-contrast figure block in the study report:
#   normalisation QC -> PCA -> PLS-DA -> t-test / fold change / volcano
#   -> top regulated metabolites -> heatmap / dendrogram / correlation
#
# Usage:
#   Rscript scripts/03_metabolomics/run_comparison.R \
#       --data data/metabolomics/SL_G1_peak_table.csv \
#       --contrast SL_G1_AF_vs_BF \
#       --outdir results/07_metabolomics/SL_G1
#
# Input format (MetaboAnalyst "samples in columns", two-group discrete):
#   row 1  Sample   S1     S2     S3     S4     S5     S6
#   row 2  Label    BF     BF     BF     AF     AF     AF
#   row 3+ <metabolite name>  <values...>
#
# MetaboAnalystR writes images to the working directory, so this script
# switches into --outdir and restores the original directory on exit.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--data",     type = "character",
              help = "Peak intensity table (CSV, MetaboAnalyst format)"),
  make_option("--contrast", type = "character",
              help = "Contrast identifier, e.g. SL_G1_AF_vs_BF"),
  make_option("--outdir",   type = "character", default = "results/07_metabolomics",
              help = "Output directory [default %default]"),
  make_option("--skip-plsda", action = "store_true", default = FALSE,
              help = "Skip PLS-DA (useful for very small feature sets)")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$data) || is.null(opt$contrast)) {
  stop("Both --data and --contrast are required. Use --help for usage.", call. = FALSE)
}
if (!file.exists(opt$data)) {
  stop("Input file not found: ", opt$data, call. = FALSE)
}

repo_root <- normalizePath(file.path(dirname(sub("--file=", "",
                grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])), "../.."))
source(file.path(repo_root, "scripts", "03_metabolomics", "metabolomics_steps.R"))

data_file <- normalizePath(opt$data)
out_dir   <- opt$outdir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir   <- normalizePath(out_dir)

old_wd <- setwd(out_dir)
on.exit(setwd(old_wd), add = TRUE)

prefix <- paste0(opt$contrast, "_")

message("========================================================")
message("Contrast: ", opt$contrast)
message("Input:    ", data_file)
message("Output:   ", out_dir)
message("========================================================")

mSet <- step_preprocess(data_file, prefix)
mSet <- step_pca(mSet, prefix)

if (!opt$`skip-plsda`) {
  mSet <- step_plsda(mSet, prefix)
} else {
  message("  [3/6] PLS-DA skipped by request")
}

mSet <- step_univariate(mSet, prefix)
mSet <- step_top_metabolites(mSet, prefix, out_dir)
mSet <- step_clustering(mSet, prefix)

export_significant(mSet, opt$contrast, out_dir)

# Persist the analysis object so figures can be regenerated without rerunning
saveRDS(mSet, file.path(out_dir, paste0(opt$contrast, "_mSet.rds")))

message("Done. Figures and tables written to ", out_dir)
