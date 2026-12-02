#!/usr/bin/env python3
# ==============================
# SCRIPT: 11a_harmony.py
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Run Harmony integration and save embedding to disk.
#              Does NOT require JAX — runs on Nobel.
# Input:  all_datasets_merged_pca.h5ad
# Output: X_pca_harmony.npy, umap_pca_harmony.png
# Usage:  python 11a_harmony.py <h5ad_path>
#             [--batch-key COLUMN] [--dims N] [--seed N]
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
    p.add_argument("--dims",        type=int, default=36)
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
    DIMS        = args.dims
    N_NEIGHBORS = args.n_neighbors
    SEED        = args.seed

    print(f"\n{'='*50}\nScript: 11a_harmony.py")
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

    # Harmony
    print(f"\n{'='*50}\nRunning Harmony...")
    t0 = time.time()
    import harmonypy
    ho = harmonypy.run_harmony(
        adata.obsm["X_pca"][:, :DIMS], adata.obs, BATCH_KEY,
        random_state=SEED, verbose=False,
    )
    harmony_emb = ho.Z_corr.T if ho.Z_corr.shape[0] != adata.n_obs else ho.Z_corr
    print(f"  Done in {time.time()-t0:.0f}s — shape: {harmony_emb.shape}")

    # Save embedding
    npy_path = benchmark_dir / "X_pca_harmony.npy"
    np.save(npy_path, harmony_emb)
    print(f"  Embedding saved: {npy_path}")

    # UMAP
    adata.obsm["X_pca_harmony"] = harmony_emb
    sc.pp.neighbors(adata, use_rep="X_pca_harmony",
                    n_neighbors=N_NEIGHBORS, n_pcs=DIMS, random_state=SEED)
    sc.tl.umap(adata, random_state=SEED)
    umap_plot(adata, [BATCH_KEY, LABEL_KEY], "Harmony",
              str(benchmark_dir / "umap_pca_harmony.png"))

    print(f"\n{'='*50}\nDone! Next: run 11b_scanorama.py")


if __name__ == "__main__":
    main()
