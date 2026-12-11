# Project setup
# Dataset: GSE110746
# Purpose: Prepare the computational environment


# Required R packages
required_packages <- c(
  "Seurat",
  "dplyr",
  "ggplot2",
  "patchwork",
  "SingleR",
  "celldex",
  "RColorBrewer",
  "tidyr",
  "scDblFinder",        #> packageVersion("xgboost")[1] ‘1.7.11.1’> packageVersion("scDblFinder")[1] ‘1.20.2’
  "SingleCellExperiment",
  "BiocParallel",
  "edgeR"
)

# Check whether all required packages are installed
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace,
          logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

# Create project directories if they do not already exist
directories <- c(
  "data",
  "checkpoints",
  "results/tables",
  "results/figures",
  "docs"
)

for (directory in directories) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Set random seed for reproducibility
set.seed(1234)
