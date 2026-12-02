#!/usr/bin/env python3
# ==============================
# SCRIPT: 11d_scib_metrics.py
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Run scib-metrics on all integration embeddings.
#              Requires JAX — run on Google Colab (GPU recommended).
#              Loads h5ad + pre-computed .npy embeddings from 11a/11b/11c.
# Input:  all_datasets_merged_pca.h5ad
#         benchmark/X_pca_harmony.npy  (from 11a_harmony.py)
#         benchmark/X_scanorama.npy    (from 11b_scanorama.py)
#         benchmark/X_scvi.npy         (from 11c_scvi_colab.ipynb)
# Output: benchmark/scib_scores.csv, benchmark/scib_metrics.csv
# Usage:  python 11d_scib_metrics.py <h5ad_path>
#             [--batch-key COLUMN] [--label-key COLUMN] [--dims N]
# Note:   On Google Colab, set H5AD_PATH and NPY_DIR at the top of the script
#         or pass as command-line arguments.
# Author: Juliana Pinto
# Date:   2026
# ==============================

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

sc.settings.verbosity = 1


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("h5ad_path", nargs="?", default=None,
                   help="Path to merged h5ad. If omitted, reads H5AD_PATH env var.")
    p.add_argument("--npy-dir",    default=None,
                   help="Directory containing .npy embeddings. "
                        "Default: <h5ad parent parent>/benchmark/")
    p.add_argument("--batch-key",  default="dataset_id")
    p.add_argument("--label-key",  default="singler_hpca")
    p.add_argument("--dims",       type=int, default=36)
    p.add_argument("--n-jobs",     type=int, default=1)
    return p.parse_args()


def main():
    args = parse_args()

    # Allow override via env var (useful on Colab)
    import os
    h5ad_str = args.h5ad_path or os.environ.get("H5AD_PATH")
    if h5ad_str is None:
        raise ValueError("Pass h5ad_path as argument or set H5AD_PATH env var.")

    h5ad_path     = Path(h5ad_str)
    benchmark_dir = Path(args.npy_dir) if args.npy_dir else h5ad_path.parent.parent / "benchmark"

    BATCH_KEY = args.batch_key
    LABEL_KEY = args.label_key
    DIMS      = args.dims

    print(f"\n{'='*50}\nScript: 11d_scib_metrics.py")
    print(f"  h5ad:          {h5ad_path}")
    print(f"  benchmark dir: {benchmark_dir}")

    # ------------------------------------------------------------------
    # Load h5ad
    # ------------------------------------------------------------------
    print(f"\n{'='*50}\nLoading h5ad...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.n_obs} cells × {adata.n_vars} genes")

    if LABEL_KEY not in adata.obs.columns:
        candidates = [c for c in adata.obs.columns
                      if any(k in c.lower() for k in ("singler", "celltypist"))]
        LABEL_KEY = candidates[0] if candidates else BATCH_KEY
        print(f"  label key adjusted to: {LABEL_KEY}")

    # Drop NA labels (scib-metrics requirement)
    mask = adata.obs[LABEL_KEY].notna()
    if not mask.all():
        print(f"  Dropping {(~mask).sum()} cells with NA {LABEL_KEY}")
        adata = adata[mask].copy()

    sc.pp.log1p(adata)

    # ------------------------------------------------------------------
    # Load embeddings from .npy files
    # ------------------------------------------------------------------
    embedding_map = {
        "X_pca_unintegrated": None,     # from h5ad
        "X_pca_harmony":      benchmark_dir / "X_pca_harmony.npy",
        "X_scanorama":        benchmark_dir / "X_scanorama.npy",
        "X_scvi":             benchmark_dir / "X_scvi.npy",
    }

    # Unintegrated: take from h5ad obsm
    adata.obsm["X_pca_unintegrated"] = adata.obsm["X_pca"][:, :DIMS]

    loaded_keys = ["X_pca_unintegrated"]
    for key, npy_path in embedding_map.items():
        if npy_path is None:
            continue
        if not Path(npy_path).exists():
            print(f"  WARNING: {npy_path} not found — skipping {key}")
            continue
        emb = np.load(npy_path)
        if emb.shape[0] != adata.n_obs:
            print(f"  WARNING: {key} has {emb.shape[0]} rows but adata has {adata.n_obs} — skipping")
            continue
        adata.obsm[key] = emb
        loaded_keys.append(key)
        print(f"  Loaded {key}: {emb.shape}")

    if len(loaded_keys) < 2:
        raise RuntimeError(
            "Need at least 2 embeddings. "
            "Make sure 11a, 11b, 11c have been run and their .npy files are in benchmark/."
        )

    print(f"\n  Embeddings to benchmark: {loaded_keys}")

    # ------------------------------------------------------------------
    # scib-metrics Benchmarker
    # ------------------------------------------------------------------
    print(f"\n{'='*50}\nRunning scib-metrics Benchmarker...")
    from scib_metrics.benchmark import Benchmarker

    bm = Benchmarker(
        adata,
        batch_key=BATCH_KEY,
        label_key=LABEL_KEY,
        embedding_obsm_keys=loaded_keys,
        pre_integrated_embedding_obsm_key="X_pca_unintegrated",
        n_jobs=args.n_jobs,
    )
    bm.benchmark()

    # ------------------------------------------------------------------
    # Save results
    # ------------------------------------------------------------------
    results_df = bm.get_results()
    results_df.to_csv(benchmark_dir / "scib_metrics.csv")
    print(f"  scib_metrics.csv saved")
    print(f"\n{results_df.to_string()}")

    # Build aggregate scores table — column names vary by scib-metrics version
    score_col_map = {
        "Batch correction": "batch_removal",
        "Bio conservation": "bio_conservation",
        "Total":            "overall",
    }
    score_cols = [c for c in results_df.columns if c in score_col_map]
    if score_cols:
        scores = results_df[score_cols].rename(columns=score_col_map)
        scores.index.name = "method"
        scores = scores.reset_index()
        scores["method"] = (scores["method"]
                            .str.replace("X_pca_", "", regex=False)
                            .str.replace("X_", "", regex=False))
        scores.to_csv(benchmark_dir / "scib_scores.csv", index=False)
        print(f"\n  scib_scores.csv saved")
        print(f"\n{scores.to_string(index=False)}")
    else:
        print(f"\n  Colunas de aggregate score não encontradas — salvando apenas scib_metrics.csv")
        print(f"  Colunas disponíveis: {list(results_df.columns)}")

    print(f"\n{'='*50}\nDone! Open benchmark_results.qmd to review and choose integration method.")


if __name__ == "__main__":
    main()
