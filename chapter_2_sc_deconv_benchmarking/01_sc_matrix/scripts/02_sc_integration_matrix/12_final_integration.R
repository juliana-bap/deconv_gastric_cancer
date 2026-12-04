# ============================================================================
# SCRIPT: 12_final_integration.R
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Final integration with Harmony. Runs RunHarmony() on the merged
#              Seurat object (output of script 10), computes UMAP, finds neighbors
#              and clusters at multiple resolutions for exploration.
# Input:  all_datasets_merged_pca.rds (script 10)
# Output: all_datasets_harmony.rds
#         plots/umap_harmony_dataset.png
#         plots/umap_harmony_singler.png         (labels, no legend)
#         plots/umap_harmony_singler_legend.png  (legend, no labels)
#         plots/umap_harmony_clusters_res*.png
# Usage:  Rscript 12_final_integration.R <config_integration.R>
# Author: Juliana Pinto
# Date:   2026
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

set.seed(42)

# ============================================================================
# Config
# ============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 12_final_integration.R <config_integration.R>")
source(args[1])

cat("\n", strrep("=", 60), "\n")
cat("Script: 12_final_integration.R\n")
cat("  Input:  ", merged_integration_path, "\n")
cat("  Output: ", integrated_seurat_path, "\n")

# ============================================================================
# Directories
# ============================================================================
plots_dir <- file.path(dirname(integrated_seurat_path), "plots")
dir.create(dirname(integrated_seurat_path), recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Load merged object
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Loading merged object...\n")
seurat <- readRDS(merged_integration_path)
cat("  Cells:", ncol(seurat), "\n")
cat("  Genes:", nrow(seurat), "\n")
cat("  Batches:", paste(sort(unique(seurat$dataset_id)), collapse = ", "), "\n")

# ============================================================================
# Harmony integration
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Running Harmony (batch =", harmony_batch_var, ")...\n")
t0 <- proc.time()

seurat <- RunHarmony(
  seurat,
  group.by.vars  = harmony_batch_var,
  reduction      = "pca",
  dims.use       = dims_integration,
  theta          = harmony_theta,
  lambda         = harmony_lambda,
  max_iter       = harmony_max_iter,
  reduction.save = "harmony",
  verbose        = FALSE
)

elapsed <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("  Done in %.0fs\n", elapsed))
cat("  Harmony reduction dims:", ncol(seurat[["harmony"]]), "\n")

# ============================================================================
# Neighbors + UMAP on Harmony embedding
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Computing neighbors and UMAP...\n")

seurat <- FindNeighbors(
  seurat,
  reduction = "harmony",
  dims      = dims_integration,
  verbose   = FALSE
)

seurat <- RunUMAP(
  seurat,
  reduction      = "harmony",
  dims           = dims_integration,
  reduction.name = "umap_harmony",
  reduction.key  = "UMAPHARMONY_",
  seed.use       = 42,
  verbose        = FALSE
)

# ============================================================================
# Clustering at multiple resolutions
# ============================================================================
cat("\n", strrep("=", 60), "\n")
resolutions <- c(0.3, 0.5, 0.8, 1.0)
cat("Finding clusters at resolutions:", paste(resolutions, collapse = ", "), "\n")

for (res in resolutions) {
  seurat <- FindClusters(seurat, resolution = res, verbose = FALSE)
  col_name <- paste0("harmony_clusters_res", res)
  seurat[[col_name]] <- seurat$seurat_clusters
  cat(sprintf("  res %.1f: %d clusters\n", res,
              length(unique(seurat[[col_name, drop = TRUE]]))))
}

# ============================================================================
# Plots
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Saving plots...\n")

save_plot <- function(p, filename, width = 12, height = 6) {
  path <- file.path(plots_dir, filename)
  ggsave(path, p, width = width, height = height, dpi = 300, bg = "white")
  cat("  Saved:", path, "\n")
}

# Saturated color palette for datasets (readable even with many overlapping points)
dataset_colors <- c(
  "GSE163558" = "#E63946",
  "GSE201347" = "#2A9D8F",
  "GSE249874" = "#E9C46A",
  "GSE275648" = "#457B9D",
  "GSE308231" = "#9B2226"
)

# UMAP by dataset
p_dataset <- DimPlot(
  seurat,
  reduction = "umap_harmony",
  group.by  = "dataset_id",
  cols      = dataset_colors,
  pt.size   = 0.3,
  alpha     = 0.6,
  label     = FALSE
) + ggtitle("Harmony — dataset_id") +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
save_plot(p_dataset, "umap_harmony_dataset.png")

# UMAP by singler_hpca (provisional labels)
if ("singler_hpca" %in% colnames(seurat@meta.data)) {
  n_labels <- length(unique(seurat$singler_hpca))
  singler_cols <- DiscretePalette(n_labels, palette = "polychrome")

  # Version with in-plot labels only (no legend — cleaner for presentations)
  p_labels <- DimPlot(
    seurat,
    reduction  = "umap_harmony",
    group.by   = "singler_hpca",
    cols       = singler_cols,
    pt.size    = 0.3,
    label      = TRUE,
    label.size = 2.5,
    repel      = TRUE
  ) + ggtitle("Harmony — singler_hpca (provisional)") +
    theme(legend.position = "none")
  save_plot(p_labels, "umap_harmony_singler.png", width = 10, height = 8)

  # Version with compact legend (right side) — no in-plot labels
  p_labels_legend <- DimPlot(
    seurat,
    reduction  = "umap_harmony",
    group.by   = "singler_hpca",
    cols       = singler_cols,
    pt.size    = 0.3,
    label      = FALSE
  ) + ggtitle("Harmony — singler_hpca (provisional)") +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 6),
          legend.key.size  = unit(0.3, "cm"),
          legend.spacing.y = unit(0.1, "cm")) +
    guides(color = guide_legend(override.aes = list(size = 2), ncol = 2))
  save_plot(p_labels_legend, "umap_harmony_singler_legend.png",
            width = 13, height = 8)
}

# UMAP by cluster resolution
for (res in resolutions) {
  col_name <- paste0("harmony_clusters_res", res)
  n_clusters <- length(unique(seurat[[col_name, drop = TRUE]]))
  cluster_cols <- DiscretePalette(n_clusters, palette = "polychrome")
  p_clust <- DimPlot(
    seurat,
    reduction  = "umap_harmony",
    group.by   = col_name,
    cols       = cluster_cols,
    pt.size    = 0.3,
    label      = TRUE,
    label.size = 3
  ) + ggtitle(sprintf("Harmony clusters — res %.1f (%d clusters)", res, n_clusters)) +
    theme(legend.position = "none")
  save_plot(p_clust, sprintf("umap_harmony_clusters_res%.1f.png", res))
}

# ============================================================================
# Save
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Saving integrated object...\n")
saveRDS(seurat, integrated_seurat_path)
cat("  Saved:", integrated_seurat_path, "\n")

cat("\n", strrep("=", 60), "\n")
cat("Done! Next steps:\n")
cat("  1. Inspect plots in:", plots_dir, "\n")
cat("  2. Choose clustering resolution for annotation\n")
cat("  3. Run script 13 (cell type annotation)\n")
