from __future__ import annotations

import argparse
from pathlib import Path
import warnings

import matplotlib

matplotlib.use("Agg")

import scanpy as sc
import pandas as pd

warnings.filterwarnings("ignore", category=FutureWarning)
sc.settings.verbosity = 2
sc.settings.autoshow = False
sc.settings.set_figure_params(dpi=160, facecolor="white")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Scanpy pipeline for GBM scRNA-seq data"
    )
    parser.add_argument(
        "--input",
        type=str,
        default="/app/tar/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv",
        help="Path to the TSV file inside Docker.",
    )
    parser.add_argument(
        "--outdir",
        type=str,
        default="/app/Code/output",
        help="Output directory inside Docker.",
    )
    parser.add_argument(
        "--gene",
        type=str,
        default="EGFR",
        help="Gene of interest.",
    )
    parser.add_argument(
        "--resolution",
        type=float,
        default=0.5,
        help="Leiden clustering resolution.",
    )
    return parser.parse_args()


def load_expression_matrix(tsv_path: Path) -> sc.AnnData:
    print(f"Loading matrix from: {tsv_path}")
    if not tsv_path.exists():
        raise FileNotFoundError(f"Input file not found: {tsv_path}")

    df = pd.read_csv(tsv_path, sep="\t", index_col=0)
    print("Raw table shape (genes x cells):", df.shape)

    # Convert to cells x genes
    adata = sc.AnnData(df.T)
    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    print("AnnData shape (cells x genes):", adata.shape)
    return adata


def add_qc_metrics(adata: sc.AnnData) -> sc.AnnData:
    print("Adding QC metrics...")

    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, log1p=False)

    print("QC summary:")
    print(adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].describe())
    return adata


def filter_cells(adata: sc.AnnData) -> sc.AnnData:
    print("Filtering cells...")

    n_genes = adata.obs["n_genes_by_counts"]
    total_counts = adata.obs["total_counts"]

    min_genes = 200
    min_counts = float(total_counts.quantile(0.01))
    max_counts = float(total_counts.quantile(0.99))
    max_genes = float(n_genes.quantile(0.99))
    max_mt = 15.0

    print(
        "Using thresholds:\n"
        f"  n_genes_by_counts >= {min_genes}\n"
        f"  n_genes_by_counts <= {int(max_genes)}\n"
        f"  total_counts >= {min_counts:.2f}\n"
        f"  total_counts <= {max_counts:.2f}\n"
        f"  pct_counts_mt < {max_mt}\n"
    )

    before = adata.n_obs
    adata = adata[
        (adata.obs["n_genes_by_counts"] >= min_genes)
        & (adata.obs["n_genes_by_counts"] <= max_genes)
        & (adata.obs["total_counts"] >= min_counts)
        & (adata.obs["total_counts"] <= max_counts)
        & (adata.obs["pct_counts_mt"] < max_mt),
        :,
    ].copy()

    after = adata.n_obs
    print(f"Cells before filtering: {before}")
    print(f"Cells after filtering : {after}")
    return adata


def preprocess_and_cluster(adata: sc.AnnData, resolution: float) -> sc.AnnData:
    print("Preprocessing data...")

    adata.raw = adata.copy()

    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=2000,
        flavor="cell_ranger",
        subset=True,
    )
    print("Shape after HVG selection:", adata.shape)

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata, min_dist=0.3)
    sc.tl.leiden(adata, resolution=resolution, key_added="leiden")

    print("Clustering completed.")
    print(adata.obs["leiden"].value_counts().sort_index())
    return adata


def create_plots(adata: sc.AnnData, outdir: Path, gene: str) -> None:
    figures_dir = outdir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    sc.settings.figdir = str(figures_dir)

    print("Saving plots to:", figures_dir)

    sc.pl.umap(adata, color="leiden", save="_clusters.png", show=False)

    gene_to_plot = gene
    if gene_to_plot not in adata.raw.var_names:
        print(f"Gene {gene_to_plot} not found. Trying fallback genes...")
        fallback_genes = ["EGFR", "SOX2", "OLIG2", "PDGFRA", "GFAP"]
        for g in fallback_genes:
            if g in adata.raw.var_names:
                gene_to_plot = g
                print(f"Using fallback gene: {gene_to_plot}")
                break

    if gene_to_plot in adata.raw.var_names:
        sc.pl.umap(adata, color=gene_to_plot, save=f"_{gene_to_plot}.png", show=False)
        sc.pl.violin(
            adata,
            keys=gene_to_plot,
            groupby="leiden",
            rotation=90,
            save=f"_{gene_to_plot}_violin.png",
            show=False,
        )
        sc.pl.dotplot(
            adata,
            var_names=[gene_to_plot],
            groupby="leiden",
            save=f"_{gene_to_plot}_dotplot.png",
            show=False,
        )
    else:
        print("Warning: no requested gene found, so no gene plot was created.")


def rank_cluster_markers(adata: sc.AnnData, outdir: Path) -> None:
    print("Ranking cluster markers...")
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")

    marker_df = sc.get.rank_genes_groups_df(adata, group=None)
    marker_path = outdir / "cluster_markers.csv"
    marker_df.to_csv(marker_path, index=False)
    print(f"Marker genes saved to: {marker_path}")

    top10 = (
        marker_df.sort_values(
            ["group", "pvals_adj", "logfoldchanges"],
            ascending=[True, True, False],
        )
        .groupby("group")
        .head(10)
    )
    top10_path = outdir / "top10_markers_by_cluster.csv"
    top10.to_csv(top10_path, index=False)
    print(f"Top-10 markers saved to: {top10_path}")


def main() -> None:
    args = parse_args()

    input_path = Path(args.input).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("GBM scRNA-seq pipeline")
    print("=" * 70)
    print(f"Input : {input_path}")
    print(f"Output: {outdir}")
    print(f"Gene  : {args.gene}")
    print(f"Resolution: {args.resolution}")

    adata = load_expression_matrix(input_path)
    adata = add_qc_metrics(adata)
    adata = filter_cells(adata)
    adata = preprocess_and_cluster(adata, resolution=args.resolution)

    h5ad_path = outdir / "gbm_processed.h5ad"
    adata.write(h5ad_path)
    print(f"Saved AnnData object to: {h5ad_path}")

    create_plots(adata, outdir, gene=args.gene)
    rank_cluster_markers(adata, outdir)

    print("Done.")


if __name__ == "__main__":
    main()
