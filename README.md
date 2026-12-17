# Deconvolution Project — Immune Signature of Gastric Cancer Patients from the Amazon Region

> **⚠️ Work in progress.** The single-cell preprocessing pipeline is actively running on multiple datasets. Integration, benchmarking, and clinical analyses are planned for subsequent phases. Scripts and notebooks are shared for transparency and reproducibility, not as a finished product.

This repository contains the code and notebooks for a PhD project that builds a gastric cancer immune reference matrix from public scRNA-seq data and uses it to deconvolve bulk RNA-seq samples from Amazon region patients.

---

## PhD Structure

The project is organized in three chapters, each corresponding to a publication:

| Chapter | Goal | Status |
|---------|------|--------|
| `chapter_1_review/` | Review of the immune landscape of gastric cancer | ✍️ Writing |
| `chapter_2_sc_deconv_benchmarking/` | scRNA-seq reference matrix + deconvolution benchmarking | 🔬 In progress — preprocessing done, integration underway |
| `chapter_3_clinical/` | Clinical deconvolution of Amazon patient samples | 🗓️ Planned |

---

## Repository Structure

```
deconv_gastric_cancer/
│
├── chapter_1_review/                    # Review article (manuscript not versioned)
│
├── chapter_2_sc_deconv_benchmarking/
│   ├── 01_sc_matrix/                    # Etapa 1: scRNA-seq preprocessing → reference matrix
│   │   ├── annotation/                  # Ensembl 109 mapping tables (not versioned)
│   │   ├── metadata/
│   │   │   └── sample_sheet.csv         # Clinical metadata for all 5 datasets
│   │   ├── scripts/
│   │   │   ├── 01_sc_pre_proc/          # Pipeline scripts 01–09
│   │   │   │   ├── pipeline/            # Numbered scripts
│   │   │   │   │   └── 01_import/       # Dataset-specific import scripts
│   │   │   │   └── configs/             # config_TEMPLATE.R (dataset configs are local only)
│   │   │   └── 02_sc_integration_matrix/ # Multi-dataset integration (scripts 10–16)
│   │   │       ├── config_integration_TEMPLATE.R
│   │   │       ├── 10_merge_prepare.R        # Merge 5 datasets, batch-aware HVG, PCA baseline
│   │   │       ├── 10b_export_h5ad.R         # Export merged object to h5ad (Python input)
│   │   │       ├── 11_integration_benchmark.py  # Monolithic benchmark (all methods, single run)
│   │   │       ├── 11a_harmony.py            # Harmony embedding — Server/HPC (CPU)
│   │   │       ├── 11b_scanorama.py          # Scanorama embedding — Server/HPC (CPU)
│   │   │       ├── 11b_scvi_benchmark.py     # scVI embedding — Colab (GPU required)
│   │   │       ├── 11c_scvi_colab.ipynb      # scVI training notebook (Colab)
│   │   │       ├── 11d_scib_metrics.py       # scib-metrics scoring — Colab (GPU required)
│   │   │       ├── 12_final_integration.R    # Harmony final integration + clustering
│   │   │       ├── 13_rogue.R                # ROGUE cluster purity (all resolutions)
│   │   │       ├── 14_infercnv.R             # InferCNV — tumor vs normal epithelium (run from this dir)
│   │   │       └── utils/
│   │   │           └── mapping_biomart.R     # Generate gene_order_file.tsv for InferCNV
│   │   └── notebooks/                   # Quarto exploration notebooks
│   │       ├── datasets/
│   │       ├── qc_exploration/
│   │       ├── normalization/
│   │       ├── clustering/
│   │       ├── rogue/
│   │       ├── annotation/
│   │       └── integration/
│   │           ├── 00_benchmark_results_template.qmd     # scib-metrics results + method choice
│   │           ├── 00_explore_integration_template.qmd   # Post-integration UMAPs + ROGUE
│   │           ├── 00_cluster_qc_template.qmd            # Cluster QC + annotation decisions
│   │           ├── 00_post_integration_template.qmd      # Deep cluster exploration
│   │           ├── 00_cell_annotation_template.qmd       # Final cell type annotation
│   │           └── 11c_scvi_colab.ipynb                  # scVI training notebook (Colab)
│   └── 02_deconv_benchmarking/          # Etapa 2: tool benchmarking (planned)
│
├── chapter_3_clinical/                  # Clinical application (planned)
│
├── data/                                # NOT versioned — all raw and processed data
│   └── sc_reference/
│       ├── raw/                         # Raw scRNA-seq datasets
│       ├── processed/                   # Processed Seurat objects (.rds)
│       └── metadata/                    # GEO metadata
│
├── results/                             # NOT versioned — figures and tables
├── docs/                                # Project documentation
├── setup/                               # Environment setup scripts
├── environment.yml                      # Conda environment (Python/CellTypist)
└── deconv_gastric_cancer.Rproj
```

---

## Datasets

Public gastric cancer scRNA-seq datasets from GEO. The final set of datasets included in the reference matrix is still being defined — datasets are curated progressively as processing is completed.

| GEO ID | Condition | Status |
|--------|-----------|--------|
| [GSE163558] | Gastric cancer + normal | ✅ Preprocessed |
| [GSE275648] | Gastric cancer + normal | ✅ Preprocessed |
| [GSE308231] | Gastric cancer + normal | ✅ Preprocessed |
| [GSE201347] | Gastric cancer + normal | ✅ Preprocessed |
| [GSE249874] | Gastric cancer + intestinal metaplasia + normal | ✅ Preprocessed (IM filtered at integration) |

---

## Dataset-Specific Adaptations

The standard pipeline (scripts 01–09) expects each dataset-specific import script (`01_import/<DATASET>.R`) to output a sparse count matrix with **Ensembl IDs as rownames and original cell barcodes as column names**. Scripts 02 onward are generic.

However, public datasets differ substantially in how they are deposited on GEO, and some require adaptations beyond the import script. These are documented here so that analysts reproducing the pipeline do not have to rediscover them.

### GSE275648 — Seurat objects with MT genes removed

**GEO format:** per-sample `.rds.gz` files, each a pre-processed Seurat object with gene symbols as rownames.

**Adaptations required (beyond standard pipeline):**

1. **MT filtering at import (`01_import_GSE275648.R`).**  
   The authors removed all mitochondrial genes (`MT-*`) from the count matrix before GEO deposit, but pre-computed `percent.mt` is available in the original Seurat object metadata. Script 03 (`PercentageFeatureSet`) returns 0 for all cells. MT filtering is therefore applied at import using the authors' pre-computed values and the `qc_max_percent_mt` threshold from the config. The real `percent.mt` values are saved to `metadata_dir/<sample>_orig_meta.rds` for each sample.

2. **`percent.mt` patch after script 03 (`01b_patch_mt_GSE275648.R`).**  
   Because script 03 overwrites `percent.mt` with zeros (by design, via `PercentageFeatureSet`), a dataset-specific patch script must be run between scripts 03 and 04. It reads the `_orig_meta.rds` files and restores the real values into the `_seurat_qc_metrics.rds` objects, so the information propagates through merge, integration, and all downstream notebooks.  
   **Run order:** `03_qc_metrics.R` → `01b_patch_mt_GSE275648.R` → `04_qc_filtering.R`

3. **`orig.ident` override in script 02.**  
   The GEO objects carry `orig.ident = "WCH"` (the authors' project name). Seurat v5 preserves this when a count matrix extracted from a pre-existing Seurat object is passed to `CreateSeuratObject`, even when `project = samp` is set. Script 02 therefore includes an explicit override immediately after `CreateSeuratObject`:
   ```r
   seu$orig.ident <- samp
   Idents(seu) <- "orig.ident"
   ```
   This issue is specific to datasets deposited as Seurat objects. Datasets deposited as raw matrices (10x MTX, CSV, H5) are not affected.



---

## Preprocessing Pipeline (`01_sc_pre_proc`)

Each script is **modular** and reads all inputs/outputs from a per-dataset config file.

### Running a script

```bash
# From the repo root (required for here::here() to work)
cd ~/doutorado/deconv_gastric_cancer

Rscript chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/pipeline/<script>.R \
        chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/configs/config_<DATASET>.R
```

> **Note:** always run from within the repository directory so that `here::here()` correctly detects the project root.

### Pipeline steps

| Step | Script | Purpose | Pause for notebook? |
|------|--------|---------|---------------------|
| 00 | `00_utils_general.R` | Shared utility functions | — |
| 00 | `00_download_annotation_ensembl109.R` | Download Ensembl 109 mapping (run once) | — |
| 00 | `00_downloadannotation_org_hs_eg_db.R` | Download org.Hs.eg.db mapping (run once) | — |
| —  | *(before 01)* | Inspect raw GEO files — gene IDs, MT genes, sample structure | ✋ **Datasets notebook** |
| 01 | `01_import/01_import_<DATASET>.R` | Dataset-specific import → sparse matrix RDS | — |
| 02 | `02_create_seurat_object.R` | Build Seurat object with metadata | — |
| 03 | `03_qc_metrics.R` | Compute %mt, %ribo, %hb; run scDblFinder | ✋ QC notebook |
| 04 | `04_qc_filtering.R` / `04_qc_filtering_mad.R` | Apply QC cutoffs | — |
| 05 | `05_merge.R` | Merge samples + JoinLayers | — |
| 06 | `06_normalize_hvg.R` | RC normalization + VST HVG selection | ✋ Normalization notebook |
| 07a | `07a_dimred.R` | ScaleData + PCA | ✋ Dimred notebook |
| 07b | `07b_clustering.R` | FindNeighbors + Leiden + UMAP | ✋ Clustering notebook |
| 08 | `08_rogue.R` | ROGUE cluster purity scores | ✋ ROGUE notebook |
| 09a | `09a_pre_annotation_singler.R` | SingleR (HPCA + Blueprint) + h5ad export | — |
| 09b | `09b_run_celltypist.R` | CellTypist annotation (calls `09b_celltypist.py`) | — |
| 09c | `09c_import_celltypist.R` | Import CellTypist results into Seurat | ✋ Annotation notebook |

### Full example — pilot dataset GSE163558

```bash
PIPELINE="chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/pipeline"
CONFIG="chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/configs/config_GSE163558.R"

# Import + Seurat object
Rscript $PIPELINE/01_import/01_import_GSE163558.R $CONFIG
Rscript $PIPELINE/02_create_seurat_object.R       $CONFIG

# QC → inspect QC notebook → set thresholds in config → filter
Rscript $PIPELINE/03_qc_metrics.R                 $CONFIG
Rscript $PIPELINE/04_qc_filtering.R               $CONFIG

# Merge + normalization → inspect normalization notebook
Rscript $PIPELINE/05_merge.R                      $CONFIG
Rscript $PIPELINE/06_normalize_hvg.R              $CONFIG

# Dimred → inspect elbow plot → set dims_to_use in config
Rscript $PIPELINE/07a_dimred.R                    $CONFIG
Rscript $PIPELINE/07b_clustering.R                $CONFIG

# Cluster purity → inspect ROGUE notebook
Rscript $PIPELINE/08_rogue.R                      $CONFIG

# Pre-annotation (SingleR + CellTypist)
Rscript $PIPELINE/09a_pre_annotation_singler.R    $CONFIG
Rscript $PIPELINE/09b_run_celltypist.R            $CONFIG
Rscript $PIPELINE/09c_import_celltypist.R         $CONFIG
```

### Server session variables (recommended)

Before running any script or rendering notebooks on the server, export these variables in your terminal session to avoid repeating long paths in every command.

```bash
# Dataset being processed
dataset=GSE249874

# Repository paths
config=/data/juliana/deconv_gastric_cancer/chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/configs/config_${dataset}.R
pipeline=/data/juliana/deconv_gastric_cancer/chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/pipeline
notebooks=/data/juliana/deconv_gastric_cancer/chapter_2_sc_deconv_benchmarking/01_sc_matrix/notebooks

# Quarto binary — adjust to your installation
# If Quarto is on PATH:          quarto=$(which quarto)
# If installed manually:         quarto=~/quarto-<version>/bin/quarto
quarto=~/quarto-1.6.39/bin/quarto
```

> **Finding the Quarto path:** run `which quarto` first. If not found, check `ls ~/quarto-*/bin/quarto` for a manual installation. These variables last only for the current terminal session — redefine them after reconnecting via SSH.

With these variables, commands become:

```bash
# Run a pipeline script
Rscript $pipeline/02_create_seurat_object.R $config

# Render a notebook
$quarto render $notebooks/qc_exploration/QC_exploration_${dataset}.qmd \
  -P dataset_id:${dataset} \
  --output QC_exploration_${dataset}.html
```

---

### Adding a new dataset

1. Copy the config template and fill in the dataset-specific fields:
   ```bash
   cp chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/configs/config_TEMPLATE.R \
      chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/01_sc_pre_proc/configs/config_<DATASET>.R
   ```
2. Write a dataset-specific import script under `pipeline/01_import/`.
3. Run the pipeline step by step, pausing at the notebook checkpoints (steps 03, 06, 07a, 07b, 08, 09c).

> Dataset-specific configs are **not versioned** — they contain local paths and dataset-specific thresholds that vary between machines and analysts.

### Exploration notebooks

After each pipeline checkpoint, render the corresponding Quarto notebook to inspect results visually:

```bash
# From the repo root
quarto render chapter_2_sc_deconv_benchmarking/01_sc_matrix/notebooks/qc_exploration/00_qc_template.qmd \
  -P dataset_id:GSE163558
```

Available notebooks and their pipeline checkpoints:

| Notebook | Directory | Trigger | Parameters |
|----------|-----------|---------|------------|
| `datasets` | `notebooks/datasets/` | Before pipeline — explore raw GEO files | `dataset_id`, `data_dir`, `data_format`, `data_file` |
| `qc_exploration` | `notebooks/qc_exploration/` | After script 03 | `dataset_id` |
| `normalization` | `notebooks/normalization/` | After script 06 | `dataset_id` |
| `clustering` | `notebooks/clustering/` | After scripts 07a + 07b | `dataset_id` |
| `rogue` | `notebooks/rogue/` | After script 08 | `dataset_id` |
| `annotation` | `notebooks/annotation/` | After scripts 09a + 09b + 09c | `dataset_id` |

**`data_format` options and notebook behaviour:**

| `data_format` | GEO file structure | Notebook strategy |
|---------------|--------------------|-------------------|
| `csv` | One CSV per sample | Reads all samples — full exploration |
| `10x` | Per-sample directories (`barcodes` / `features` / `matrix`) | Reads all samples — full exploration |
| `10x_prefix` | Single RAW directory, prefixed triplets (`GSMid_Sample_*.tsv.gz`) — CellRanger filtered output | Reads all samples directly — full exploration |
| `h5` | Single HDF5 file | Reads file — full exploration |
| `rds` | Seurat object or sparse matrix | Reads file — full exploration |
| `10x_aggr` | Single combined MTX (raw/unfiltered, all samples merged — can exceed 1 GB) | Pre-import: gene-level checks only (dummy matrix); full exploration after import script |

> For `10x_prefix`, set `data_dir` to the **parent** of the RAW directory (e.g. `data/sc_reference/raw/GSE308231/`). After the import script runs, the notebook automatically switches to post-import mode reading from `*_FIXED/`.

---

## Multi-dataset integration (`02_sc_integration_matrix`)

This phase merges all five preprocessed datasets into a single Seurat object, evaluates integration methods, and produces the final integrated reference used for cell type annotation and deconvolution.

The phase follows two sub-steps:

1. **Integration benchmark (scripts 10–11d):** merge datasets, compute embeddings with four methods (Unintegrated PCA, Harmony, Scanorama, scVI), and evaluate them with [scib-metrics](https://scib-metrics.readthedocs.io/) (Luecken et al. 2022, Nat Methods). Scoring: 40% batch removal + 60% biological conservation.
2. **Final integration (scripts 12–13):** run the chosen method (Harmony) at multiple clustering resolutions, evaluate cluster purity with ROGUE, and choose the resolution for annotation.

### Compute environments

This phase uses three different environments depending on the step:

| Environment | Where | Used for |
|---|---|---|
| R — `sc_deconv_r` | Server/HPC | Scripts 10, 12, 13, 14 |
| Python — `deconv_integration_py` | Server/HPC | Scripts 11a (Harmony), 11b (Scanorama) |
| Google Colab (T4 GPU) | Cloud | Scripts 11b_scvi, 11d_scib_metrics |

> **Why Colab for scVI and scib-metrics?** The server's CPUs may not support the AVX instruction set required by JAX, which is a core dependency of both scvi-tools and scib-metrics. These scripts must be run on a GPU-enabled environment. Google Colab with a T4 GPU runtime (~2h for scib-metrics with ~207k cells) is a practical option; any GPU cluster with JAX support is also compatible.

### Config

All scripts in this phase read their inputs and outputs from a shared config file:

```bash
# Copy the template and fill in absolute paths for your machine/server
cp chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/02_sc_integration_matrix/config_integration_TEMPLATE.R \
   chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/02_sc_integration_matrix/config_integration.R
```

> Dataset-specific configs (`config_integration.R`) are **not versioned** — they contain absolute paths that differ between machines.

### Running scripts

```bash
# From the repo root (required for here::here() to work)
cd ~/doutorado/deconv_gastric_cancer

INTEGRATION="chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/02_sc_integration_matrix"
CONFIG="$INTEGRATION/config_integration.R"

Rscript $INTEGRATION/10_merge_prepare.R $CONFIG
Rscript $INTEGRATION/10b_export_h5ad.R  $CONFIG
```

For Python scripts on the server:

```bash
python $INTEGRATION/11a_harmony.py   <h5ad_path>
python $INTEGRATION/11b_scanorama.py <h5ad_path>
```

For scVI and scib-metrics, upload `11b_scvi_benchmark.py` and `11d_scib_metrics.py` to Google Colab along with the h5ad file and run them in a T4 GPU runtime. Download the resulting `.npy` embeddings and `scib_scores.csv` back to the benchmark directory.

After the benchmark, review `notebooks/integration/benchmark_results.qmd` to choose the integration method, then continue:

```bash
Rscript $INTEGRATION/12_final_integration.R $CONFIG
Rscript $INTEGRATION/13_rogue.R             $CONFIG
```

### Pipeline steps

| Step | Script | Environment | Purpose | Pause for notebook? |
|------|--------|-------------|---------|---------------------|
| 10 | `10_merge_prepare.R` | Server/HPC (R) | Merge 5 datasets; batch-aware HVG selection (3 000 genes); PCA baseline (50 PCs) | — |
| 10b | `10b_export_h5ad.R` | Server/HPC (R) | Export merged Seurat object to h5ad for Python methods | — |
| 11a | `11a_harmony.py` | Server/HPC (Python) | Harmony embedding → `X_pca_harmony.npy` | — |
| 11b | `11b_scanorama.py` | Server/HPC (Python) | Scanorama embedding → `X_scanorama.npy` | — |
| 11b_scvi | `11b_scvi_benchmark.py` | **Colab (GPU)** | scVI embedding → `X_scvi.npy` | — |
| 11d | `11d_scib_metrics.py` | **Colab (GPU)** | scib-metrics benchmark → `scib_scores.csv` | ✋ **benchmark_results.qmd** |
| 12 | `12_final_integration.R` | Server/HPC (R) | Harmony final integration; FindClusters at res 0.3, 0.5, 0.8, 1.0 | — |
| 13 | `13_rogue.R` | Server/HPC (R) | ROGUE cluster purity per dataset per resolution | ✋ **00_explore_integration_template.qmd** |
| 14 | `14_infercnv.R` | Server/HPC (R) | InferCNV on epithelial suspect clusters to distinguish tumor from normal | ✋ cluster decisions CSV |

> **Script 11 (`11_integration_benchmark.py`)** is a monolithic alternative that runs all four methods in a single script. It is included for reference but requires a GPU environment for scVI and JAX. Use the modular scripts (11a–11d) for the split server/Colab workflow.

> ⚠️ **Script 14 (`14_infercnv.R`) must be run from its own directory**, not from the repo root. Unlike all other pipeline scripts, it uses `source("config_integration.R")` with a relative path:
> ```bash
> cd chapter_2_sc_deconv_benchmarking/01_sc_matrix/scripts/02_sc_integration_matrix
> Rscript 14_infercnv.R
> ```

### Exploration notebooks

After each pipeline checkpoint, render the corresponding Quarto notebook to inspect results visually:

```bash
# From the repo root
quarto render chapter_2_sc_deconv_benchmarking/01_sc_matrix/notebooks/integration/00_benchmark_results_template.qmd
```

Available notebooks and their pipeline checkpoints:

| Notebook | Directory | Trigger | Purpose |
|----------|-----------|---------|---------|
| `00_benchmark_results_template.qmd` | `notebooks/integration/` | After script 11d | Visualise scib-metrics scores; choose integration method |
| `00_explore_integration_template.qmd` | `notebooks/integration/` | After scripts 12 + 13 | Inspect UMAPs by batch and resolution; ROGUE scores per resolution; **choose clustering resolution** |
| `00_cluster_qc_template.qmd` | `notebooks/integration/` | After script 13 (resolution chosen) | Cluster-level QC: metrics per cluster, ROGUE, CellTypist/SingleR labels, marker genes; fill `cluster_decisions_res0.5.csv` |
| `00_post_integration_template.qmd` | `notebooks/integration/` | After cluster decisions filled | Deep exploration of chosen integration: batch mixing, label harmonisation, marker genes per cluster |
| `00_cell_annotation_template.qmd` | `notebooks/integration/` | After script 14 (InferCNV) | Final cell type annotation integrating CNV results, cluster decisions, and marker genes |

---

## Setup

### 1. Clone the repository

```bash
git clone https://github.com/juliana-bap/deconv_gastric_cancer.git
cd deconv_gastric_cancer
```

### 2. R packages

```bash
Rscript setup/install_r_deps.R
```

Installs all CRAN, Bioconductor, and GitHub dependencies idempotently.
See [`setup/README.md`](setup/README.md) for detailed instructions including `renv` lockfile and HPC server setup.

### 3. Python environment (for CellTypist — script 09b)

```bash
conda env create -f environment.yml
conda activate deconv_gc_py
```

Then point reticulate to this environment by adding the following line to `~/.Renviron`:

```
RETICULATE_PYTHON=/path/to/miniconda3/envs/deconv_gc_py/bin/python
```

### 4. Quarto (for notebooks)

Install from <https://quarto.org/docs/get-started/> (version ≥ 1.4).

---

## Dependencies

### R (≥ 4.4)

| Package | Source | Role |
|---------|--------|------|
| Seurat ≥ 5.0 | CRAN | scRNA-seq core |
| Matrix | CRAN | Sparse matrix ops |
| ggplot2, patchwork, pheatmap | CRAN | Visualization |
| dplyr, tibble | CRAN | Data wrangling |
| here | CRAN | Portable path resolution |
| reticulate | CRAN | R ↔ Python bridge |
| GEOquery, biomaRt | Bioconductor | GEO + annotation |
| AnnotationHub, ensembldb | Bioconductor | Genomic coordinates (InferCNV gene order file) |
| SingleCellExperiment, scDblFinder | Bioconductor | QC / doublet detection |
| SingleR, celldex | Bioconductor | Automated annotation |
| infercnv | Bioconductor (Broad) | CNV inference — tumor vs normal epithelium |
| ROGUE | GitHub (PaulingLiu) | Cluster purity |

### Python (≥ 3.10) — `deconv_gc_py` conda environment

| Package | Version | Role | Environment |
|---------|---------|------|-------------|
| celltypist | 1.7.1 | Cell type annotation (script 09b) | Server/HPC |
| scanpy | 1.11.5 | scRNA-seq analysis + h5ad I/O | Server/HPC |
| anndata | 0.11.4 | h5ad data structures | Server/HPC |
| harmonypy | 2.1.0 | Harmony integration embedding (script 11a) | Server/HPC |
| scanorama | 1.7.4 | Scanorama integration embedding (script 11b) | Server/HPC |
| scvi-tools | 1.3.3 | scVI model training (script 11b_scvi) | **Colab (GPU)** |
| scib-metrics | 0.5.6 | Integration quality benchmark (script 11d) | **Colab (GPU)** |
| jax / jaxlib | 0.6.2 | Backend for scVI and scib-metrics | **Colab (GPU)** |
| scipy, numpy, pandas | — | Data processing | Server/HPC |

> **Note:** scvi-tools and scib-metrics require a GPU (JAX backend). Run scripts
> `11b_scvi_benchmark.py` and `11d_scib_metrics.py` on Google Colab (T4 runtime)
> or a GPU-enabled server. See [Multi-dataset integration](#multi-dataset-integration)
> for step-by-step instructions.

### Tested versions

| Tool | Version |
|------|---------|
| R | 4.4.x |
| Seurat | 5.x |
| Python | 3.10 |
| CellTypist | 1.7.1 |
| harmonypy | 2.1.0 |
| scanorama | 1.7.4 |
| scvi-tools | 1.3.3 |
| scib-metrics | 0.5.6 |
| Quarto | 1.7.26 |

---

## Key Design Decisions

- **RC normalization (no log):** downstream goal is a deconvolution reference matrix, not differential expression. Log normalization will be reconsidered at the integration step.
- **Leiden clustering (algorithm 4):** preferred over Louvain for better community detection.
- **Ensembl IDs as rownames:** gene symbols are held in feature metadata; the mapping comes from `01_sc_matrix/annotation/ensembl109_full_mapping.rds`.
- **Portable paths via `here::here()`:** no hardcoded absolute paths in any versioned script. Run R from inside the repo directory.
- **Modular configs:** every decision (thresholds, resolutions, sample exclusions) is documented in a per-dataset config file, not scattered across scripts.
- **Harmony chosen for integration:** selected based on scib-metrics benchmark across four methods (Unintegrated PCA, Harmony, Scanorama, scVI). Harmony achieved the best overall score (0.538 vs unintegrated 0.474), balancing batch removal (40%) and biological conservation (60%). It also runs without GPU or JAX, making it suitable for the server environment.
- **Intestinal metaplasia excluded at integration:** CDX2⁺/MUC2⁺ IM epithelium is transcriptionally similar to intestinal-type gastric cancer and would blur the normal/malignant boundary in the reference matrix. IM samples from GSE249874 are filtered out at the merge step (script 10).

---

## What Is and Is Not Versioned

**Versioned (public):**
- All pipeline scripts (`pipeline/`)
- Config template (`config_TEMPLATE.R`)
- Notebook templates (`00_*_template.qmd`)
- Setup scripts (`setup/`)
- Documentation (`docs/`, `README.md`)

**Not versioned (local only):**
- Raw and processed data (`data/`) — download from GEO
- Seurat objects (`.rds`, `.rda`)
- Rendered notebook outputs (`*.html`, `*.pdf`, `*_files/`)
- Results (`results/`)
- Per-dataset configs (`config_GSE*.R`) — machine and analyst-specific
- Per-dataset notebooks — created from templates for each run
- HPC job scripts (`pbs/`) — cluster-specific

---

## Project Status

**Preprocessing**
- [x] Repository structure defined
- [x] Setup scripts (`install_r_deps.R`, `environment.yml`)
- [x] Full pipeline implemented (scripts 01–09)
- [x] All 5 datasets preprocessed and annotated (GSE163558, GSE275648, GSE308231, GSE201347, GSE249874)

**Integration**
- [x] Sample sheet with clinical metadata for all datasets
- [x] Script 10 — merge, batch-aware HVG selection, PCA baseline
- [x] Script 11 — integration benchmark (scib-metrics) → Harmony chosen (overall 0.538)
- [x] Script 12 — final integration with Harmony; clustering at res 0.3, 0.5, 0.8, 1.0
- [x] Script 13 — ROGUE cluster purity evaluation
- [x] Clustering resolution chosen — res 0.5 (24 clusters); cluster decisions filled (`cluster_decisions_res0.5.csv`)
- [x] Script 14 — InferCNV running (Server/HPC, `sequana_cpu_bigmem`)
- [ ] Script 14 — interpret InferCNV heatmap; update cluster decisions
- [ ] Script 15 — cell type annotation
- [ ] Script 16 — reference matrix export (train/test split by patient)

**Deconvolution benchmarking** *(based on Tran et al. 2021)*
- [ ] Define benchmark design (methods, pseudobulk mixtures, evaluation metrics)
- [ ] Generate pseudobulk mixtures from reference matrix
- [ ] Run deconvolution tools
- [ ] Evaluate performance

**Deconvolution — clinical application**
- [ ] Deconvolution applied to Amazon patient bulk RNA-seq
- [ ] Clinical association analyses

---

## Author

Juliana Barreto Albuquerque Pinto
PhD candidate — Universidade Federal do Pará (UFPA)
Contact: juliana.pinto@icb.ufpa.br
         jualbup@gmail.com
