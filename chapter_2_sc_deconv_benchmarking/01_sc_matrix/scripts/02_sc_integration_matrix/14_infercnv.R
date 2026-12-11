# ============================================================================
# Script 14 — InferCNV: copy-number inference on epithelial suspect clusters
#
# Purpose:
#   Distinguish tumor cells from normal epithelium in clusters flagged as
#   epithelial suspects by running InferCNV with confirmed immune/stromal
#   clusters as reference (normal baseline).
#
# Input:
#   - integrated_seurat_path  : Harmony-integrated Seurat object (script 12)
#   - cluster_decisions_path  : cluster decisions CSV (filled after cluster_qc)
#   - epithelial_suspect_clusters : from config (excludes cluster 19)
#
# Output:
#   - infercnv_output_dir/gene_order_file.tsv  : genomic coordinates per gene
#   - infercnv_output_dir/infercnv_input.tsv   : raw counts matrix (obs x genes)
#   - infercnv_output_dir/cell_annotations.tsv : cell → group annotations
#   - infercnv_output_dir/<run>/               : InferCNV output per run
# ============================================================================

library(Seurat)
library(infercnv)
library(AnnotationHub)
library(ensembldb)
library(dplyr)
library(Matrix)

source("config_integration.R")

set.seed(42)

# ============================================================================
# 1. Load integrated Seurat object
# ============================================================================

cat("Loading integrated Seurat object...\n")
seurat <- readRDS(integrated_seurat_path)

res_col <- paste0("RNA_snn_res.", resolution_annotation)
Idents(seurat) <- res_col
cat(sprintf("Using resolution %.1f — %d clusters\n",
            resolution_annotation, length(unique(Idents(seurat)))))


# ============================================================================
# 2. Define epithelial (observation) and reference clusters
# ============================================================================

# Clusters to test: epithelial suspects minus cluster 19 (excluded, high MT)
epithelial_test_clusters <- setdiff(epithelial_suspect_clusters, "19")

# Reference clusters: confirmed non-epithelial populations
# (T/NK, B/Plasma, Myeloid, Endothelial, Mast, Monocyte)
reference_clusters <- c(
  plasma_cell_clusters,       # 3, 4, 20, 21
  mast_cell_clusters,         # 14
  qc_reference_clusters,      # 0, 1, 9, 12, 17
  discordant_clusters[discordant_clusters != "23"],  # 15 (monocyte)
  "2", "5"                    # additional confirmed T/NK clusters
)
reference_clusters <- unique(reference_clusters)

cat("Epithelial clusters to test:", paste(epithelial_test_clusters, collapse = ", "), "\n")
cat("Reference clusters:", paste(reference_clusters, collapse = ", "), "\n")


# ============================================================================
# 3. Subset to relevant clusters only
# ============================================================================

clusters_to_use <- c(epithelial_test_clusters, reference_clusters)
seurat_sub <- subset(seurat, idents = clusters_to_use)

cat(sprintf("Cells after subsetting: %d\n", ncol(seurat_sub)))


# ============================================================================
# 4. Build gene order file via BioMart (hg38 / Ensembl 109)
# ============================================================================

gene_order_path <- file.path(infercnv_output_dir, "gene_order_file.tsv")
dir.create(infercnv_output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(gene_order_path)) {
  cat("Fetching genomic coordinates from AnnotationHub (Ensembl 109, hg38)...\n")

  ah  <- AnnotationHub()
  edb <- ah[["AH109606"]]  # Ensembl 109, Homo sapiens, GRCh38

  genes_gr <- genes(edb)
  coords   <- as.data.frame(genes_gr)

  # Keep standard chromosomes only
  coords <- coords[coords$seqnames %in% c(as.character(1:22), "X", "Y"), ]

  # Remove genes with no symbol or duplicated symbols
  coords <- coords[coords$gene_name != "", ]
  coords <- coords[!duplicated(coords$gene_name), ]

  # Format: gene_symbol  chr  start  end
  gene_order <- data.frame(
    gene  = coords$gene_name,
    chr   = paste0("chr", coords$seqnames),
    start = coords$start,
    end   = coords$end,
    stringsAsFactors = FALSE
  )
  gene_order <- gene_order[order(gene_order$chr, gene_order$start), ]

  write.table(gene_order, gene_order_path,
              sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  cat("Gene order file saved to:", gene_order_path, "\n")
} else {
  cat("Gene order file already exists, loading...\n")
  gene_order <- read.table(gene_order_path, sep = "\t", header = FALSE,
                           col.names = c("gene", "chr", "start", "end"))
}


# ============================================================================
# 5. Prepare counts matrix with gene symbols as rownames
# ============================================================================

cat("Preparing counts matrix with gene symbols...\n")

# Load mapping table (ensembl_gene_id <-> hgnc_symbol)
mapping_table_path <- file.path(
  project_root,
  "chapter_2_sc_deconv_benchmarking", "01_sc_matrix",
  "annotation", "ensembl109_full_mapping.rds"
)
mapping <- readRDS(mapping_table_path)
mapping$ensembl_gene_id <- sub("\\..*", "", mapping$ensembl_gene_id)
ens_to_sym <- setNames(mapping$hgnc_symbol, mapping$ensembl_gene_id)

# Get raw counts
counts <- GetAssayData(seurat_sub, assay = "RNA", layer = "counts")
rownames(counts) <- sub("\\..*", "", rownames(counts))

# Map to gene symbols
sym <- ens_to_sym[rownames(counts)]
keep <- !is.na(sym) & sym != "" & sym %in% gene_order$gene
counts <- counts[keep, ]
rownames(counts) <- unname(sym[keep])

# Remove duplicated gene symbols
counts <- counts[!duplicated(rownames(counts)), ]

cat(sprintf("Genes retained after symbol mapping: %d\n", nrow(counts)))


# ============================================================================
# 6. Build cell annotations file
# ============================================================================

cat("Building cell annotations...\n")

cluster_ids <- as.character(seurat_sub@meta.data[[res_col]])

cell_annotations <- data.frame(
  cell    = colnames(seurat_sub),
  group   = ifelse(cluster_ids %in% epithelial_test_clusters,
                   paste0("Epithelial_cl", cluster_ids),
                   "Reference"),
  stringsAsFactors = FALSE
)

annotations_path <- file.path(infercnv_output_dir, "cell_annotations.tsv")
write.table(cell_annotations[, c("cell", "group")], annotations_path,
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

cat("Unique groups:\n")
print(table(cell_annotations$group))


# ============================================================================
# 7. Create and run InferCNV object
# ============================================================================

run_dir <- file.path(infercnv_output_dir, sprintf("run_res%.1f", resolution_annotation))
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

cat("Creating InferCNV object...\n")

infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix    = counts,
  annotations_file     = annotations_path,
  delim                = "\t",
  gene_order_file      = gene_order_path,
  ref_group_names      = "Reference"
)

cat("Running InferCNV (this may take several hours)...\n")

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff                  = 0.1,   # min mean expression to include a gene
  out_dir                 = run_dir,
  cluster_by_groups       = TRUE,  # cluster obs cells by their group label
  denoise                 = TRUE,
  HMM                     = FALSE,  # disabled: SNN clustering fails on large datasets; use continuous CNV scores
  num_threads             = 4,
  output_format           = "png"
)

cat("InferCNV run complete. Results in:", run_dir, "\n")


# ============================================================================
# 8. Save CNV scores per cell for downstream use
# ============================================================================

cat("Extracting CNV scores per cell...\n")

# CNV signal = mean absolute deviation from 1 across genomic bins
cnv_matrix <- infercnv_obj@expr.data
cnv_score  <- colMeans(abs(cnv_matrix - 1), na.rm = TRUE)

cnv_df <- data.frame(
  cell      = names(cnv_score),
  cnv_score = cnv_score,
  group     = cell_annotations$group[match(names(cnv_score), cell_annotations$cell)],
  stringsAsFactors = FALSE
)

scores_path <- file.path(run_dir, "cnv_scores_per_cell.csv")
write.csv(cnv_df, scores_path, row.names = FALSE)
cat("CNV scores saved to:", scores_path, "\n")
