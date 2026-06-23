"""Preprocess 10x spatial transcriptomics data for the capstone project.

The script turns one raw 10x matrix plus a tissue-position CSV into a processed
AnnData file with QC metrics, HVGs, PCA/UMAP, Leiden clusters, and a Squidpy
Delaunay spatial graph.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns
import squidpy as sq


POSITION_COLUMNS = [
    "barcode",
    "in_tissue",
    "array_row",
    "array_col",
    "pxl_row_in_fullres",
    "pxl_col_in_fullres",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True, help="Sample ID, e.g. GSM6505133")
    parser.add_argument("--matrix-h5", required=True, type=Path, help="10x raw_feature_bc_matrix.h5")
    parser.add_argument("--positions", required=True, type=Path, help="tissue_positions_list.csv.gz")
    parser.add_argument("--output", required=True, type=Path, help="Output .h5ad path")
    parser.add_argument("--figures-dir", type=Path, default=Path("figures/preprocessing"))
    parser.add_argument("--min-genes", type=int, default=500)
    parser.add_argument("--max-counts", type=int, default=150_000)
    parser.add_argument("--min-cells", type=int, default=5)
    parser.add_argument("--n-hvgs", type=int, default=2_000)
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--leiden-resolution", type=float, default=0.7)
    parser.add_argument("--skip-plots", action="store_true")
    return parser.parse_args()


def load_spatial_sample(matrix_h5: Path, positions_csv: Path) -> sc.AnnData:
    adata = sc.read_10x_h5(matrix_h5)
    adata.var_names_make_unique()

    positions = pd.read_csv(positions_csv, header=None)
    positions.columns = POSITION_COLUMNS
    positions.set_index("barcode", inplace=True)

    common = adata.obs_names.intersection(positions.index)
    adata = adata[common].copy()
    positions = positions.loc[common]

    adata.obs["in_tissue"] = positions["in_tissue"].astype(int)
    adata = adata[adata.obs["in_tissue"] == 1].copy()
    positions = positions.loc[adata.obs_names]

    adata.obsm["spatial"] = positions[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(float)
    return adata


def add_qc_and_filter(
    adata: sc.AnnData,
    min_genes: int,
    max_counts: int,
    min_cells: int,
) -> sc.AnnData:
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_cells(adata, max_counts=max_counts)
    sc.pp.filter_genes(adata, min_cells=min_cells)

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["rb"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "rb"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )
    return adata


def plot_qc_violin(adata: sc.AnnData, sample: str, figures_dir: Path) -> None:
    figures_dir.mkdir(parents=True, exist_ok=True)
    sns.set_style("whitegrid")

    keys = ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_rb"]
    labels = [
        "Number of Genes (count)",
        "Total RNA Expression (UMI)",
        "Mitochondrial Fraction (%)",
        "Ribosomal Fraction (%)",
    ]
    colors = ["#3498db", "#e74c3c", "#2ecc71", "#9b59b6"]

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    for ax, key, label, color in zip(axes.flatten(), keys, labels, colors):
        sc.pl.violin(adata, key, ax=ax, show=False, multi_panel=False)
        if ax.collections:
            ax.collections[0].set_facecolor(color)
            ax.collections[0].set_alpha(0.7)
        ax.set_ylabel(label, fontsize=12, fontweight="bold")
        ax.set_xlabel("")
        ax.set_title(f"Distribution of {label.split('(')[0].strip()}", fontsize=13)
        sns.despine(ax=ax)

    fig.tight_layout(pad=4.0)
    fig.savefig(figures_dir / f"{sample}_qc_violin.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def preprocess(args: argparse.Namespace) -> sc.AnnData:
    adata = load_spatial_sample(args.matrix_h5, args.positions)
    adata = add_qc_and_filter(adata, args.min_genes, args.max_counts, args.min_cells)

    if not args.skip_plots:
        plot_qc_violin(adata, args.sample, args.figures_dir)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_hvgs, flavor="seurat", inplace=True)

    if not args.skip_plots:
        args.figures_dir.mkdir(parents=True, exist_ok=True)
        sc.pl.highly_variable_genes(adata, show=False, save=None)
        plt.savefig(args.figures_dir / f"{args.sample}_hvg.png", dpi=300, bbox_inches="tight")
        plt.close()

    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)

    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=args.n_neighbors, n_pcs=args.n_pcs)
    sc.tl.leiden(adata, resolution=args.leiden_resolution)
    sc.tl.umap(adata)
    sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True)

    if not args.skip_plots:
        sc.pl.spatial(
            adata,
            color="leiden",
            neighbors_key="spatial_neighbors",
            edges=True,
            edges_width=1,
            spot_size=400,
            show=False,
        )
        plt.savefig(args.figures_dir / f"{args.sample}_spatial_graph.png", dpi=300, bbox_inches="tight")
        plt.close()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    return adata


def main() -> None:
    args = parse_args()
    adata = preprocess(args)
    print(f"Saved {args.output} with {adata.n_obs} spots and {adata.n_vars} HVGs.")


if __name__ == "__main__":
    main()
