# ============================================================================
# SCRIPT: 13_rogue.R
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Cluster purity evaluation with ROGUE (Liu et al. 2020,
#              Nat Commun). Runs per-dataset ROGUE for each cluster resolution
#              from script 12. High scores (→1) = pure; low scores = mixed.
# Input:  all_datasets_harmony.rds (script 12)
# Output: rogue/rogue_scores_res*.csv   — cluster × dataset score matrix
#         rogue/rogue_summary_res*.csv  — mean score per cluster
#         rogue/plots/rogue_heatmap_res*.png
#         rogue/plots/rogue_barplot_res*.png
# Usage:  Rscript 13_rogue.R <config_integration.R>
# Author: Juliana Pinto
# Date:   2026
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ROGUE)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

set.seed(42)

# ============================================================================
# Config
# ============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 13_rogue.R <config_integration.R>")
source(args[1])

cat("\n", strrep("=", 60), "\n")
cat("Script: 13_rogue.R\n")
cat("  Input: ", integrated_seurat_path, "\n")
cat("  Output:", rogue_output_dir, "\n")

rogue_plots_dir <- file.path(rogue_output_dir, "plots")
dir.create(rogue_plots_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Load object + extract counts
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Loading integrated object...\n")
seurat <- readRDS(integrated_seurat_path)
cat("  Cells:", ncol(seurat), "\n")
cat("  Genes:", nrow(seurat), "\n")

cat("Extracting raw counts...\n")
counts <- GetAssayData(seurat, assay = "RNA", layer = "counts")
cat("  Matrix:", nrow(counts), "genes x", ncol(counts), "cells\n")

samples  <- as.character(seurat$dataset_id)
datasets <- sort(unique(samples))
cat("  Datasets:", paste(datasets, collapse = ", "), "\n")

# ============================================================================
# Helper: save plot
# ============================================================================
save_plot <- function(p, filename, width = 10, height = 6) {
  path <- file.path(rogue_plots_dir, filename)
  ggsave(path, p, width = width, height = height, dpi = 300)
  cat("  Saved:", path, "\n")
}

# ============================================================================
# ROGUE per resolution
# ============================================================================
resolutions <- c(0.3, 0.5, 0.8, 1.0)

for (res in resolutions) {
  col_name    <- paste0("harmony_clusters_res", res)
  csv_summary <- file.path(rogue_output_dir, sprintf("rogue_summary_res%.1f.csv", res))

  if (file.exists(csv_summary)) {
    cat(sprintf("\nRes %.1f — output already exists, skipping. (delete to re-run)\n", res))
    next
  }

  if (!col_name %in% colnames(seurat@meta.data)) {
    cat(sprintf("\nRes %.1f — column '%s' not found, skipping.\n", res, col_name))
    next
  }

  clusters   <- as.character(seurat[[col_name, drop = TRUE]])
  n_clusters <- length(unique(clusters))
  cat(sprintf("\n%s\nRes %.1f — %d clusters\n", strrep("=", 60), res, n_clusters))

  # --- Run ROGUE ---
  t0 <- proc.time()
  rogue_res <- tryCatch(
    rogue(
      expr     = counts,
      labels   = clusters,
      samples  = samples,
      platform = "UMI",
      span     = 0.6,
      min.cells = 10   # skip cluster×dataset combos with <10 cells
    ),
    error = function(e) {
      cat("  ERROR:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(rogue_res)) next

  elapsed <- (proc.time() - t0)[["elapsed"]]
  cat(sprintf("  Done in %.0fs\n", elapsed))

  # --- Save full matrix ---
  csv_full <- file.path(rogue_output_dir,
                        sprintf("rogue_scores_res%.1f.csv", res))
  write.csv(rogue_res, csv_full)
  cat("  Saved:", csv_full, "\n")

  # --- Summary: mean per cluster ---
  # rogue_res: tibble, first col = cluster label, rest = datasets
  score_cols  <- setdiff(colnames(rogue_res), colnames(rogue_res)[1])
  cluster_col <- colnames(rogue_res)[1]

  summary_df <- rogue_res %>%
    rename(cluster = all_of(cluster_col)) %>%
    rowwise() %>%
    mutate(mean_rogue = mean(c_across(all_of(score_cols)), na.rm = TRUE)) %>%
    ungroup() %>%
    select(cluster, mean_rogue, all_of(score_cols)) %>%
    arrange(desc(mean_rogue))

  write.csv(summary_df, csv_summary, row.names = FALSE)
  cat("  Saved:", csv_summary, "\n")

  # --- Plot: barplot (mean ROGUE per cluster) ---
  p_bar <- summary_df %>%
    mutate(cluster = factor(cluster, levels = cluster)) %>%  # ordered by score
    ggplot(aes(x = cluster, y = mean_rogue, fill = mean_rogue)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0.9, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    scale_fill_gradient(low = "#d73027", high = "#1a9850",
                        limits = c(0, 1), name = "ROGUE") +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title    = sprintf("ROGUE per cluster — res %.1f", res),
      subtitle = "Mean across datasets. Dashed line: threshold 0.9",
      x = "Cluster", y = "Mean ROGUE"
    ) +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")

  save_plot(p_bar, sprintf("rogue_barplot_res%.1f.png", res),
            width = max(8, n_clusters * 0.4 + 2), height = 5)

  # --- Plot: heatmap (cluster × dataset) ---
  heatmap_df <- rogue_res %>%
    rename(cluster = all_of(cluster_col)) %>%
    pivot_longer(cols = all_of(score_cols),
                 names_to = "dataset", values_to = "rogue") %>%
    mutate(
      cluster = factor(cluster,
                       levels = summary_df$cluster),  # ordered by mean score
      rogue   = ifelse(is.na(rogue), NA_real_, rogue)
    )

  p_heat <- ggplot(heatmap_df, aes(x = dataset, y = cluster, fill = rogue)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(is.na(rogue), "NA",
                                 sprintf("%.2f", rogue))),
              size = 2.8, colour = "white") +
    scale_fill_gradient(low = "#d73027", high = "#1a9850",
                        limits = c(0, 1), na.value = "grey80",
                        name = "ROGUE") +
    labs(
      title = sprintf("ROGUE heatmap (cluster x dataset) — res %.1f", res),
      x = "Dataset", y = "Cluster"
    ) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_plot(p_heat, sprintf("rogue_heatmap_res%.1f.png", res),
            width = length(datasets) * 1.5 + 3,
            height = max(6, n_clusters * 0.35 + 2))
}

# ============================================================================
# Done
# ============================================================================
cat("\n", strrep("=", 60), "\n")
cat("Done!\n")
cat("  Results in:", rogue_output_dir, "\n")
cat("  Next: open explore_harmony_clusters.qmd to review ROGUE scores\n")
cat("        and choose the clustering resolution for annotation.\n")
