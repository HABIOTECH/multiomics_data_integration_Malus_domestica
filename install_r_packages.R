#!/usr/bin/env Rscript
# Install R/Bioconductor dependencies used by the downstream modules.
# Tested code comments target R 4.3 and MetaboAnalystR 3.3.0.

cran_packages <- c(
  "optparse", "ggplot2", "dplyr", "tidyr", "readr", "readxl",
  "openxlsx", "ggrepel", "pheatmap", "RColorBrewer", "XML",
  "purrr", "stringr", "UpSetR"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

installed <- rownames(installed.packages())
to_install <- setdiff(cran_packages, installed)
if (length(to_install)) {
  install.packages(to_install, repos = "https://cloud.r-project.org")
}

bioc_packages <- c(
  "DESeq2", "clusterProfiler", "goseq", "pathview", "KEGGREST",
  "ComplexHeatmap", "AnnotationDbi", "enrichplot"
)

installed <- rownames(installed.packages())
to_install <- setdiff(bioc_packages, installed)
if (length(to_install)) {
  BiocManager::install(to_install, ask = FALSE, update = FALSE)
}

if (!requireNamespace("MetaboAnalystR", quietly = TRUE)) {
  message("")
  message("ACTION REQUIRED: MetaboAnalystR is not installed.")
  message("The metabolomics scripts were written against MetaboAnalystR 3.3.0.")
  message("Install a compatible source release before running scripts/03_metabolomics/.")
  message("Project source: https://github.com/xia-lab/MetaboAnalystR")
}

message("R dependency check complete.")
