#!/usr/bin/env python3
# ==============================
# SCRIPT: 11_integration_benchmark.py
# Project: Gastric Cancer Deconvolution
# Phase: sc_integration_matrix
# Description: Benchmark integration methods (Unintegrated, Harmony, Scanorama, scVI)
#              using scib-metrics (Luecken et al. 2022).
#              Scoring: 40% batch removal + 60% bio conservation.
# Input:  h5ad merged object (output of script 10)
# Output: scib_scores.csv, scib_metrics.csv, umap_<method>.png
# Usage:  python 11_integration_benchmark.py <h5ad_path>
#             [--label-key COLUMN] [--batch-key COLUMN] [--dims N] [--seed N]
# Author: Juliana Pinto
# Date:   2026
# ==============================

import argparse
import os
import sys
import warnings
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc

warnings.filterwarnings("ignore", category=FutureWarning)
sc.settings.verbosity = 1


# ============================================================
# Arguments
# ============================================================

def parse_args():
    p = argparse.ArgumentParser(
        description="Integration benchmark with scib-metrics."
    )
    p.add_argument("h5ad_path",
                   help="Path to merged h5ad (output of script 10).")
    p.add_argument("--label-key", default="singler_hpca",
                   help="Cell-type label column for bio conservation metrics. "
                        "Default: singler_hpca_label")
    p.add_argument("--batch-key", default="dataset_id",
                   help="Batch variable. Default: dataset_id")
    p.add_argument("--dims", type=int, default=36,
                   help="PCA dims to use (must match dims_integration in config). "
                        "Default: 36")
    p.add_argument("--n-neighbors", type=int, default=30,
                   help="k-NN for neighbor graph / UMAP. Default: 30")
    p.add_argument("--seed", type=int, default=42,
                   help="Random seed. Default: 42")
    p.add_argument("--skip-scvi", action="store_true",
                   help="Skip scVI (slow on CPU — use for quick runs).")
    return p.parse_args()


# ============================================================
# Helpers
# ============================================================

def log(msg: str) -> None:
    print(f"\n{'='*50}\n{msg}", flush=True)


def umap_plot(adata, color_by: list, title: str, out_path: str,
              pt_size: float = 1.0) -> None:
    """Save a UMAP figure coloured by one or more obs columns."""
    fig, axes = plt.subplots(1, len(color_by), figsize=(7 * len(color_by), 7))
    if len(color_by) == 1:
        axes = [axes]
    for ax, col in zip(axes, color_by):
        sc.pl.umap(adata, color=col, ax=ax, show=False,
                   size=pt_size, title=f"{title}\n{col}",
                   legend_loc="on data" if adata.obs[col].nunique() <= 10
                               else "lower center",
                   legend_fontsize=6,
                   legend_fontoutline=2)
        # Move large legends below the axes
        leg = ax.get_legend()
        if leg is not None and adata.obs[col].nunique() > 10:
            ax.legend(
                handles=leg.legend_handles,
                labels=[t.get_text() for t in leg.get_texts()],
                loc="upper center",
                bbox_to_anchor=(0.5, -0.08),
                ncol=4,
                fontsize=5,
                frameon=False,
            )
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  UMAP saved: {out_path}")


def run_integration_and_umap(
        adata_int, method_key: str, n_neighbors: int,
        dims: int, seed: int, benchmark_dir: Path,
        color_by: list) -> None:
    """Compute neighbors + UMAP on adata_int.obsm[method_key] and save plot."""
    sc.pp.neighbors(adata_int, use_rep=method_key,
                    n_neighbors=n_neighbors, n_pcs=dims,
                    random_state=seed)
    sc.tl.umap(adata_int, random_state=seed)
    method_name = method_key.replace("X_", "").replace("X_pca_", "")
    umap_plot(
        adata_int,
        color_by=color_by,
        title=method_name,
        out_path=str(benchmark_dir / f"umap_{method_name}.png"),
    )


# ============================================================
# Main
# ============================================================

def main():
    args = parse_args()
    np.random.seed(args.seed)

    h5ad_path    = Path(args.h5ad_path)
    benchmark_dir = h5ad_path.parent.parent / "benchmark"
    benchmark_dir.mkdir(parents=True, exist_ok=True)

    BATCH_KEY    = args.batch_key
    DIMS         = args.dims
    N_NEIGHBORS  = args.n_neighbors
    SEED         = args.seed

    log(f"Script: 11_integration_benchmark.py")
    print(f"  h5ad:          {h5ad_path}")
    print(f"  output dir:    {benchmark_dir}")
    print(f"  batch key:     {BATCH_KEY}")
    print(f"  dims:          {DIMS}")
    print(f"  seed:          {SEED}")

    # ----------------------------------------------------------
    # Load data
    # ----------------------------------------------------------
    log("Loading h5ad...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.n_obs} cells × {adata.n_vars} genes")
    print(f"  Batches ({BATCH_KEY}): {sorted(adata.obs[BATCH_KEY].unique())}")
    print(f"  Layers: {list(adata.layers.keys())}")
    print(f"  obsm keys: {list(adata.obsm.keys())}")

    # Resolve label key
    LABEL_KEY = args.label_key
    if LABEL_KEY not in adata.obs.columns:
        candidates = [c for c in adata.obs.columns
                      if any(k in c.lower() for k in ("singler", "celltypist"))]
        if candidates:
            LABEL_KEY = candidates[0]
            print(f"  label key '{args.label_key}' not found — using '{LABEL_KEY}'")
        else:
            print("  WARNING: no annotation column found. "
                  "Bio conservation metrics will be unreliable.")
            LABEL_KEY = BATCH_KEY   # fallback: not meaningful, but won't crash

    print(f"  label key:     {LABEL_KEY}")

    # Drop cells with NA label (scib-metrics requirement)
    mask = adata.obs[LABEL_KEY].notna()
    if not mask.all():
        print(f"  Dropping {(~mask).sum()} cells with NA {LABEL_KEY}")
        adata = adata[mask].copy()

    # Ensure X is log-normalized (scib-metrics expectation)
    # X currently holds RC-normalized counts; apply log1p for PCA/neighbor-based methods
    if "log1p" not in adata.uns.get("preprocessing", {}):
        sc.pp.log1p(adata)
        adata.uns.setdefault("preprocessing", {})["log1p"] = True

    # Restrict to HVGs for methods that need expression input
    hvg_mask = adata.var["highly_variable"].astype(bool)
    adata_hvg = adata[:, hvg_mask].copy()
    print(f"  HVGs: {hvg_mask.sum()}")

    umap_color = [BATCH_KEY, LABEL_KEY]

    # ----------------------------------------------------------
    # 1. Unintegrated baseline (PCA from script 10)
    # ----------------------------------------------------------
    log("1 / 4 — Unintegrated (PCA baseline)")
    adata_base = adata.copy()
    # X_pca already in obsm from script 10; use first DIMS components
    adata_base.obsm["X_pca"] = adata_base.obsm["X_pca"][:, :DIMS]
    run_integration_and_umap(
        adata_base, "X_pca", N_NEIGHBORS, DIMS, SEED,
        benchmark_dir, umap_color
    )
    adata.obsm["X_pca_unintegrated"] = adata_base.obsm["X_pca"]

    # ----------------------------------------------------------
    # 2. Harmony
    # ----------------------------------------------------------
    log("2 / 4 — Harmony")
    t0 = time.time()
    try:
        import harmonypy
        ho = harmonypy.run_harmony(
            adata.obsm["X_pca"][:, :DIMS],
            adata.obs,
            BATCH_KEY,
            random_state=SEED,
            verbose=False,
        )
        # Z_corr orientation varies by harmonypy version: normalize to (cells, dims)
        harmony_emb = ho.Z_corr.T if ho.Z_corr.shape[0] != adata.n_obs else ho.Z_corr
        adata.obsm["X_pca_harmony"] = harmony_emb
        adata_harm = adata.copy()
        run_integration_and_umap(
            adata_harm, "X_pca_harmony", N_NEIGHBORS, DIMS, SEED,
            benchmark_dir, umap_color
        )
        print(f"  Harmony done in {time.time()-t0:.0f}s")
    except ImportError:
        print("  harmonypy not installed — skipping.")
        adata.obsm["X_pca_harmony"] = adata.obsm["X_pca"][:, :DIMS]

    # ----------------------------------------------------------
    # 3. Scanorama
    # ----------------------------------------------------------
    log("3 / 4 — Scanorama")
    t0 = time.time()
    try:
        import scanorama
        batches  = sorted(adata_hvg.obs[BATCH_KEY].unique())
        adatas   = [adata_hvg[adata_hvg.obs[BATCH_KEY] == b].copy() for b in batches]
        matrices = [a.X.toarray() if hasattr(a.X, "toarray") else a.X for a in adatas]
        genes    = [list(adata_hvg.var_names)] * len(adatas)

        corrected, _, _ = scanorama.correct(matrices, genes, return_dimred=True)

        # Reconstruct per-cell embedding in original order
        emb_scanorama = np.zeros((adata.n_obs, corrected[0].shape[1]))
        for b, emb in zip(batches, corrected):
            idx = np.where(adata_hvg.obs[BATCH_KEY] == b)[0]
            emb_scanorama[idx] = emb

        adata.obsm["X_scanorama"] = emb_scanorama
        adata_scan = adata.copy()
        run_integration_and_umap(
            adata_scan, "X_scanorama", N_NEIGHBORS,
            emb_scanorama.shape[1], SEED, benchmark_dir, umap_color
        )
        print(f"  Scanorama done in {time.time()-t0:.0f}s")
    except ImportError:
        print("  scanorama not installed — skipping.")
        adata.obsm["X_scanorama"] = adata.obsm["X_pca"][:, :DIMS]

    # ----------------------------------------------------------
    # 4. scVI
    # ----------------------------------------------------------
    if not args.skip_scvi:
        log("4 / 4 — scVI  (slow on CPU — patience...)")
        t0 = time.time()
        try:
            import scvi
            scvi.settings.seed = SEED
            scvi.settings.progress_bar_style = "plain"

            adata_scvi = adata.copy()

            # scVI requires raw integer counts
            if "counts" in adata_scvi.layers:
                adata_scvi.X = adata_scvi.layers["counts"]
            else:
                print("  WARNING: 'counts' layer not found — using X (may not be integers).")

            scvi.model.SCVI.setup_anndata(
                adata_scvi,
                batch_key=BATCH_KEY,
                layer=None,          # uses adata.X
            )
            model = scvi.model.SCVI(
                adata_scvi,
                n_layers=2,
                n_latent=30,
                gene_likelihood="nb",
            )
            model.train(
                max_epochs=400,
                early_stopping=True,
                early_stopping_patience=20,
                batch_size=512,
            )
            adata.obsm["X_scvi"] = model.get_latent_representation()
            adata_scvi_out = adata.copy()
            run_integration_and_umap(
                adata_scvi_out, "X_scvi", N_NEIGHBORS,
                30, SEED, benchmark_dir, umap_color
            )
            print(f"  scVI done in {time.time()-t0:.0f}s")
        except (ImportError, RuntimeError) as e:
            print(f"  scvi-tools unavailable ({e}) — skipping.")
            adata.obsm["X_scvi"] = adata.obsm["X_pca"][:, :DIMS]
    else:
        print("4 / 4 — scVI skipped (--skip-scvi flag)")
        adata.obsm["X_scvi"] = adata.obsm["X_pca"][:, :DIMS]

    # ----------------------------------------------------------
    # scib-metrics benchmark
    # ----------------------------------------------------------
    log("Running scib-metrics benchmark...")
    try:
        from scib_metrics.benchmark import Benchmarker

        bm = Benchmarker(
            adata,
            batch_key=BATCH_KEY,
            label_key=LABEL_KEY,
            embedding_obsm_keys=[
                "X_pca_unintegrated",
                "X_pca_harmony",
                "X_scanorama",
                "X_scvi",
            ],
            pre_integrated_embedding_obsm_key="X_pca_unintegrated",
            n_jobs=1,
        )
        bm.benchmark()

        results_df = bm.as_dataframe()
        results_df.to_csv(benchmark_dir / "scib_metrics.csv")
        print(f"  scib_metrics.csv saved")

        # Aggregate scores (overall = 0.4 * batch + 0.6 * bio)
        score_cols = [c for c in results_df.columns
                      if c in ("Batch correction", "Bio conservation", "Total")]
        scores = results_df[score_cols].rename(columns={
            "Batch correction": "batch_removal",
            "Bio conservation": "bio_conservation",
            "Total": "overall",
        })
        scores.index.name = "method"
        scores = scores.reset_index()
        scores["method"] = scores["method"].str.replace("X_pca_", "").str.replace("X_", "")
        scores.to_csv(benchmark_dir / "scib_scores.csv", index=False)
        print(f"  scib_scores.csv saved")
        print(f"\n{scores.to_string(index=False)}")

    except ImportError:
        print("  scib-metrics not installed — skipping metric computation.")
        print("  Install with: pip install scib-metrics")

    log("Done!")
    print(f"  Outputs in: {benchmark_dir}")
    print("  Next: open benchmark_results.qmd to review and choose integration method")
    print("  Then run: 12_final_integration.R")


if __name__ == "__main__":
    main()
