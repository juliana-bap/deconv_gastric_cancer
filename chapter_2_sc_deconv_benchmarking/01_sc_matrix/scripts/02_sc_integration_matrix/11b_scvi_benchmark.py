#!/usr/bin/env python3
# ==============================
# SCRIPT: 11b_scvi_benchmark.py
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Add scVI to the integration benchmark.
#              Loads h5ad + X_scvi.npy (from scvi_colab.ipynb),
#              re-runs Harmony, and evaluates with scib-metrics.
#              Run AFTER script 11 and after downloading X_scvi.npy.
# Input:  all_datasets_merged_pca.h5ad
#         X_scvi.npy (from Colab)
# Output: scib_scores_with_scvi.csv, scib_metrics_with_scvi.csv
#         umap_scvi.png
# Usage:  python 11b_scvi_benchmark.py <h5ad_path> <X_scvi_npy_path>
#             [--label-key COLUMN] [--batch-key COLUMN] [--dims N]
# Author: Juliana Pinto
# Date:   2026
# ==============================

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

sc.settings.verbosity = 1


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("h5ad_path",  help="Path to merged h5ad (output of script 10b).")
    p.add_argument("scvi_npy",   help="Path to X_scvi.npy (from scvi_colab.ipynb).")
    p.add_argument("--label-key",  default="singler_hpca")
    p.add_argument("--batch-key",  default="dataset_id")
    p.add_argument("--dims",       type=int, default=36)
    p.add_argument("--n-neighbors",type=int, default=30)
    p.add_argument("--seed",       type=int, default=42)
    return p.parse_args()


def umap_plot(adata, color_by, title, out_path, pt_size=1.0):
    fig, axes = plt.subplots(1, len(color_by), figsize=(7 * len(color_by), 7))
    if len(color_by) == 1:
        axes = [axes]
    for ax, col in zip(axes, color_by):
        sc.pl.umap(adata, color=col, ax=ax, show=False,
                   size=pt_size, title=f"{title}\n{col}",
                   legend_loc="on data" if adata.obs[col].nunique() <= 10
                               else "lower center",
                   legend_fontsize=6, legend_fontoutline=2)
        leg = ax.get_legend()
        if leg is not None and adata.obs[col].nunique() > 10:
            ax.legend(
                handles=leg.legend_handles,
                labels=[t.get_text() for t in leg.get_texts()],
                loc="upper center",
                bbox_to_anchor=(0.5, -0.08),
                ncol=4, fontsize=5, frameon=False,
            )
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  UMAP saved: {out_path}")


def main():
    args = parse_args()
    np.random.seed(args.seed)

    h5ad_path     = Path(args.h5ad_path)
    scvi_npy_path = Path(args.scvi_npy)
    benchmark_dir = h5ad_path.parent.parent / "benchmark"
    benchmark_dir.mkdir(parents=True, exist_ok=True)

    BATCH_KEY   = args.batch_key
    LABEL_KEY   = args.label_key
    DIMS        = args.dims
    N_NEIGHBORS = args.n_neighbors
    SEED        = args.seed
    umap_color  = [BATCH_KEY, LABEL_KEY]

    # ----------------------------------------------------------
    # Load h5ad
    # ----------------------------------------------------------
    print(f"\n{'='*50}\nLoading h5ad...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.n_obs} cells × {adata.n_vars} genes")

    # Resolve label key
    if LABEL_KEY not in adata.obs.columns:
        candidates = [c for c in adata.obs.columns
                      if any(k in c.lower() for k in ("singler", "celltypist"))]
        LABEL_KEY = candidates[0] if candidates else BATCH_KEY
        print(f"  label key adjusted to: {LABEL_KEY}")

    # Drop NA labels
    mask = adata.obs[LABEL_KEY].notna()
    if not mask.all():
        print(f"  Dropping {(~mask).sum()} cells with NA {LABEL_KEY}")
        adata = adata[mask].copy()

    # log1p normalize (RC → log)
    sc.pp.log1p(adata)

    # ----------------------------------------------------------
    # Load X_scvi
    # ----------------------------------------------------------
    print(f"\n{'='*50}\nLoading X_scvi from {scvi_npy_path}...")
    X_scvi = np.load(scvi_npy_path)
    print(f"  Shape: {X_scvi.shape}")

    if X_scvi.shape[0] != adata.n_obs:
        raise ValueError(
            f"X_scvi has {X_scvi.shape[0]} rows but adata has {adata.n_obs} cells. "
            "Make sure X_scvi.npy was computed on the same h5ad."
        )
    adata.obsm["X_scvi"] = X_scvi

    # ----------------------------------------------------------
    # Unintegrated baseline (PCA from script 10)
    # ----------------------------------------------------------
    print(f"\n{'='*50}\n1 / 3 — Unintegrated (PCA baseline)")
    adata.obsm["X_pca_unintegrated"] = adata.obsm["X_pca"][:, :DIMS]
    adata_base = adata.copy()
    sc.pp.neighbors(adata_base, use_rep="X_pca_unintegrated",
                    n_neighbors=N_NEIGHBORS, n_pcs=DIMS, random_state=SEED)
    sc.tl.umap(adata_base, random_state=SEED)
    umap_plot(adata_base, umap_color, "Unintegrated",
              str(benchmark_dir / "umap_pca_v2.png"))

    # ----------------------------------------------------------
    # Harmony
    # ----------------------------------------------------------
    print(f"\n{'='*50}\n2 / 3 — Harmony")
    t0 = time.time()
    try:
        import harmonypy
        ho = harmonypy.run_harmony(
            adata.obsm["X_pca"][:, :DIMS], adata.obs, BATCH_KEY,
            random_state=SEED, verbose=False,
        )
        harmony_emb = ho.Z_corr.T if ho.Z_corr.shape[0] != adata.n_obs else ho.Z_corr
        adata.obsm["X_pca_harmony"] = harmony_emb
        adata_harm = adata.copy()
        sc.pp.neighbors(adata_harm, use_rep="X_pca_harmony",
                        n_neighbors=N_NEIGHBORS, n_pcs=DIMS, random_state=SEED)
        sc.tl.umap(adata_harm, random_state=SEED)
        umap_plot(adata_harm, umap_color, "Harmony",
                  str(benchmark_dir / "umap_pca_harmony_v2.png"))
        print(f"  Harmony done in {time.time()-t0:.0f}s")
    except ImportError:
        print("  harmonypy not installed — using X_pca as fallback.")
        adata.obsm["X_pca_harmony"] = adata.obsm["X_pca"][:, :DIMS]

    # ----------------------------------------------------------
    # scVI UMAP
    # ----------------------------------------------------------
    print(f"\n{'='*50}\n3 / 3 — scVI UMAP")
    adata_scvi = adata.copy()
    sc.pp.neighbors(adata_scvi, use_rep="X_scvi",
                    n_neighbors=N_NEIGHBORS, n_pcs=30, random_state=SEED)
    sc.tl.umap(adata_scvi, random_state=SEED)
    umap_plot(adata_scvi, umap_color, "scVI",
              str(benchmark_dir / "umap_scvi.png"))

    # ----------------------------------------------------------
    # scib-metrics
    # ----------------------------------------------------------
    print(f"\n{'='*50}\nRunning scib-metrics (Unintegrated + Harmony + scVI)...")
    try:
        from scib_metrics.benchmark import Benchmarker

        bm = Benchmarker(
            adata,
            batch_key=BATCH_KEY,
            label_key=LABEL_KEY,
            embedding_obsm_keys=["X_pca_unintegrated", "X_pca_harmony", "X_scvi"],
            pre_integrated_embedding_obsm_key="X_pca_unintegrated",
            n_jobs=1,
        )
        bm.benchmark()

        results_df = bm.as_dataframe()
        results_df.to_csv(benchmark_dir / "scib_metrics_with_scvi.csv")
        print("  scib_metrics_with_scvi.csv saved")

        score_cols = [c for c in results_df.columns
                      if c in ("Batch correction", "Bio conservation", "Total")]
        scores = results_df[score_cols].rename(columns={
            "Batch correction": "batch_removal",
            "Bio conservation": "bio_conservation",
            "Total": "overall",
        })
        scores.index.name = "method"
        scores = scores.reset_index()
        scores["method"] = (scores["method"]
                            .str.replace("X_pca_", "")
                            .str.replace("X_", ""))
        scores.to_csv(benchmark_dir / "scib_scores_with_scvi.csv", index=False)
        print("  scib_scores_with_scvi.csv saved")
        print(f"\n{scores.to_string(index=False)}")

    except ImportError:
        print("  scib-metrics not installed — skipping metric computation.")

    print(f"\n{'='*50}\nDone! Outputs in: {benchmark_dir}")


if __name__ == "__main__":
    main()
