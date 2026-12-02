#!/usr/bin/env Rscript

# ==============================
# SCRIPT: 10b_export_h5ad.R
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Export merged Seurat object (output of script 10) to h5ad
#              for use by scripts 11+ (Python benchmark).
#              Run AFTER script 10, with deconv_gc_py activated:
#                conda activate deconv_gc_py
#                Rscript 10b_export_h5ad.R <config_integration.R>
# Input:  all_datasets_merged_pca.rds (output of script 10)
# Output: all_datasets_merged_pca.h5ad
# Author: Juliana Pinto
# Date:   2026
# ==============================

suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(reticulate))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  stop("Usage: Rscript 10b_export_h5ad.R <config_integration_path>")
}

config_path <- normalizePath(args[1])
source(config_path)

# Reticulate uses whichever Python is active in the shell.
# This script must be run with deconv_gc_py activated:
#   conda activate deconv_gc_py
py_path <- Sys.which("python")
cat("Using Python:", py_path, "\n")

cat("\n=============================\n")
cat("Loading merged Seurat object...\n")
cat("Path:", merged_integration_path, "\n")

merged <- readRDS(merged_integration_path)
cat(sprintf("Loaded: %d cells × %d genes\n", ncol(merged), nrow(merged)))

cat("\n=============================\n")
cat("Exporting to h5ad...\n")
cat("Path:", h5ad_integration_path, "\n")

ad <- import("anndata")
np <- import("numpy")

# r_to_py() converts dgCMatrix → scipy.sparse.csc_matrix (genes × cells)
# .T.tocsr() transposes to cells × genes and converts to CSR
to_csr <- function(mat) {
  r_to_py(mat)$T$tocsr()
}

cat("  Converting count matrix...\n")
raw_csr  <- to_csr(GetAssayData(merged, layer = "counts", assay = "RNA"))
cat("  Converting normalized matrix...\n")
norm_csr <- to_csr(GetAssayData(merged, layer = "data",   assay = "RNA"))

# Cell metadata
annot_cols <- grep("singler|celltypist", colnames(merged@meta.data), value = TRUE)
meta_cols  <- unique(c(
  "dataset_id", "orig.ident", "disease_group", "condition", "patient_id",
  annot_cols
))
meta_cols <- intersect(meta_cols, colnames(merged@meta.data))
obs_df    <- merged@meta.data[, meta_cols, drop = FALSE]

# Gene metadata
hvg_features <- VariableFeatures(merged)
var_df <- data.frame(
  highly_variable = rownames(merged) %in% hvg_features,
  row.names       = rownames(merged)
)

cat("  Building AnnData...\n")
pca_matrix <- np$array(Embeddings(merged, "pca"))

adata <- ad$AnnData(
  X      = norm_csr,
  obs    = obs_df,
  var    = var_df,
  layers = list(counts = raw_csr),
  obsm   = list(X_pca = pca_matrix)
)

dir.create(dirname(h5ad_integration_path), recursive = TRUE, showWarnings = FALSE)
adata$write_h5ad(h5ad_integration_path)

cat(sprintf("\nh5ad saved: %s\n", h5ad_integration_path))
cat(sprintf("File size:  %.1f MB\n", file.size(h5ad_integration_path) / 1e6))
cat("Done! Next: run 11_integration_benchmark.py\n")
