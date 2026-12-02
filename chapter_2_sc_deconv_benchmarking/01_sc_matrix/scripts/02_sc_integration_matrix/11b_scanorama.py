#!/usr/bin/env python3
# ==============================
# SCRIPT: 11b_scanorama.py
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Run Scanorama integration and save embedding to disk.
#              Does NOT require JAX — runs on Nobel.
# Input:  all_datasets_merged_pca.h5ad
# Output: X_scanorama.npy, umap_scanorama.png
# Usage:  python 11b_scanorama.py <h5ad_path>
#             [--batch-key COLUMN] [--label-key COLUMN] [--n-neighbors N] [--seed N]
# Author: Juliana Pinto
# Date:   2026
# ==============================

import argparse
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

sc.settings.verbosity = 1


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("h5ad_path", help="Path to merged h5ad (output of script 10b).")
    p.add_argument("--batch-key",   default="dataset_id")
    p.add_argument("--label-key",   default="singler_hpca")
    p.add_argument("--n-neighbors", type=int, default=30)
    p.add_argument("--seed",        type=int, default=42)
    return p.parse_args()


def umap_plot(adata, color_by, title, out_path):
    fig, axes = plt.subplots(1, len(color_by), figsize=(7 * len(color_by), 7))
    if len(color_by) == 1:
        axes = [axes]
    for ax, col in zip(axes, color_by):
        sc.pl.umap(adata, color=col, ax=ax, show=False,
                   size=0.5, title=f"{title}\n{col}",
                   legend_loc="on data" if adata.obs[col].nunique() <= 10
                               else "lower center",
                   legend_fontsize=6, legend_fontoutline=2)
        leg = ax.get_legend()
        if leg is not None and adata.obs[col].nunique() > 10:
            ax.legend(
                handles=leg.legend_handles,
                labels=[t.get_text() for t in leg.get_texts()],
                loc="upper center", bbox_to_anchor=(0.5, -0.08),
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
    benchmark_dir = h5ad_path.parent.parent / "benchmark"
    benchmark_dir.mkdir(parents=True, exist_ok=True)

    BATCH_KEY   = args.batch_key
    LABEL_KEY   = args.label_key
    N_NEIGHBORS = args.n_neighbors
    SEED        = args.seed

    print(f"\n{'='*50}\nScript: 11b_scanorama.py")
    print(f"  h5ad:       {h5ad_path}")
    print(f"  output dir: {benchmark_dir}")

    # Load
    print(f"\n{'='*50}\nLoading h5ad...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.n_obs} cells × {adata.n_vars} genes")

    if LABEL_KEY not in adata.obs.columns:
        candidates = [c for c in adata.obs.columns
                      if any(k in c.lower() for k in ("singler", "celltypist"))]
        LABEL_KEY = candidates[0] if candidates else BATCH_KEY
        print(f"  label key adjusted to: {LABEL_KEY}")

    sc.pp.log1p(adata)

    # Subset to HVGs for Scanorama (expression-based method)
    hvg_mask = adata.var["highly_variable"].astype(bool)
    adata_hvg = adata[:, hvg_mask].copy()
    print(f"  HVGs: {hvg_mask.sum()}")

    # Scanorama
    print(f"\n{'='*50}\nRunning Scanorama...")
    t0 = time.time()
    import scanorama

    batches  = sorted(adata_hvg.obs[BATCH_KEY].unique())
    adatas   = [adata_hvg[adata_hvg.obs[BATCH_KEY] == b].copy() for b in batches]
    matrices = [a.X.toarray() if hasattr(a.X, "toarray") else np.array(a.X)
                for a in adatas]
    genes    = [list(adata_hvg.var_names)] * len(adatas)

    corrected, _, _ = scanorama.correct(matrices, genes, return_dimred=True)
    emb_dim = corrected[0].shape[1]
    print(f"  Scanorama embedding dim: {emb_dim}")

    # Reconstruct per-cell embedding preserving original order
    emb_scanorama = np.zeros((adata.n_obs, emb_dim))
    for b, emb in zip(batches, corrected):
        idx = np.where(adata_hvg.obs[BATCH_KEY] == b)[0]
        emb_scanorama[idx] = emb

    print(f"  Done in {time.time()-t0:.0f}s — shape: {emb_scanorama.shape}")

    # Save embedding
    npy_path = benchmark_dir / "X_scanorama.npy"
    np.save(npy_path, emb_scanorama)
    print(f"  Embedding saved: {npy_path}")

    # UMAP
    adata.obsm["X_scanorama"] = emb_scanorama
    sc.pp.neighbors(adata, use_rep="X_scanorama",
                    n_neighbors=N_NEIGHBORS, n_pcs=emb_dim, random_state=SEED)
    sc.tl.umap(adata, random_state=SEED)
    umap_plot(adata, [BATCH_KEY, LABEL_KEY], "Scanorama",
              str(benchmark_dir / "umap_scanorama.png"))

    print(f"\n{'='*50}\nDone! Next: run 11c_scvi_colab.ipynb on Google Colab")


if __name__ == "__main__":
    main()
