#!/usr/bin/env python3
"""
================================================================================
【脚本名称】03_cross_species_scrna_bridge.py
【功能定位】跨物种（如绵羊–人类）单细胞/组织伪批量表达桥接与相关性热图计算
【原始来源】整理自 <project:scpagwas-xinong>/scripts/build_cross_species_celltype_correlation.py

【关键参数】
  --sheep-pseudobulk : 绵羊分组平均表达 TSV（首列 gene，其余列为组织或细胞类型）
  --human-h5ad       : 人类单细胞表达对象（支持 .h5ad 与 .h5ad.gz）
  --human-group-col  : 人类 adata.obs 中的分组列名（如 cell_type / tissue）
  --human-layer      : 可选表达层名（默认 adata.X；传 raw_adata 使用 adata.raw.X）
  --ortholog         : 1:1 直系同源基因映射表（含 Human_homology_type, Sheep_gene_name, Human_gene_name_hg19/hg38）
  --min-cells        : 单分组最少细胞数阈值（默认 20，过滤极小细胞簇噪声）
  --out-prefix       : 输出文件前缀（产出相关性矩阵 TSV 与高分辨率 PDF/PNG 热图）

【注意事项 / 踩坑提示】
  1. 对数变换防御：自动检测表达矩阵值域，若已含负值（scaled/z-score）则绝不再做 log1p，避免产生 NaN。
  2. 直系同源严格 1:1：仅保留 ortholog_one2one 且去重，避免多对多基因重复拉偏相关系数。
  3. 基因组基因符号回退：优先匹配 hg19 符号，若无命中自动回退至 hg38 符号列。
================================================================================
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


def read_h5ad_any(path: Path):
    """Load plain .h5ad or gzipped .h5ad.gz safely via a temporary directory."""
    if path.suffix == ".gz":
        with tempfile.TemporaryDirectory() as tmpdir:
            extracted = Path(tmpdir) / path.name.removesuffix(".gz")
            with gzip.open(path, "rb") as f_in, open(extracted, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
            return sc.read_h5ad(extracted)
    return sc.read_h5ad(path)


def compute_human_pseudobulk(
    adata, group_col: str, min_cells: int = 20, layer: str | None = None
) -> pd.DataFrame:
    """Compute per-group mean expression from a human AnnData object with log1p guardrails."""
    groups = adata.obs[group_col].astype(str)
    counts = groups.value_counts()
    keep = counts[counts >= min_cells].index.tolist()
    if not keep:
        raise ValueError(f"No groups with >= {min_cells} cells found in column '{group_col}'.")

    adata = adata[groups.isin(keep).to_numpy()].copy()
    groups = adata.obs[group_col].astype(str)

    # Select requested expression matrix layer
    if layer == "raw_adata":
        if adata.raw is None:
            raise ValueError("Requested layer='raw_adata' but adata.raw is None.")
        x, var_names = adata.raw.X, adata.raw.var_names.astype(str)
    elif layer:
        if layer not in adata.layers:
            raise ValueError(f"Layer '{layer}' not found; available={list(adata.layers.keys())}")
        x, var_names = adata.layers[layer], adata.var_names.astype(str)
    else:
        x, var_names = adata.X, adata.var_names.astype(str)

    if not isinstance(x, np.ndarray):
        x = x.toarray()
    x = np.asarray(x, dtype=np.float32)

    # Reject empty or all-NaN expression matrices early
    if x.size == 0 or not np.isfinite(x).any():
        raise ValueError("Human expression matrix is empty or contains no finite values.")

    # Guard against double-log or log of negative scaled matrices
    xmin, xmax = float(np.nanmin(x)), float(np.nanmax(x))
    group_arr = groups.to_numpy()
    if xmin < 0:
        pass  # Already scaled/centered; skip log transform
    elif xmax > 50:
        # Raw counts detected: drop zero-library cells before CP10K + log1p normalization
        lib = x.sum(axis=1, keepdims=True)
        nonzero = (lib[:, 0] > 0) & np.isfinite(lib[:, 0])
        if not nonzero.any():
            raise ValueError("All cells have zero total counts after filtering.")
        x = np.log1p(x[nonzero] / lib[nonzero] * 1e4)
        group_arr = group_arr[nonzero]
    elif xmax > 10:
        x = np.log1p(x)

    rows = {
        g: np.nanmean(x[group_arr == g], axis=0)
        for g in sorted(set(group_arr))
        if np.sum(group_arr == g) >= min_cells
    }
    if not rows:
        raise ValueError(f"No groups retained with >= {min_cells} valid cells after QC.")
    pb = pd.DataFrame(rows, index=var_names)
    pb.index.name = "human_gene"
    return pb


def main() -> None:
    parser = argparse.ArgumentParser(description="Cross-species sheep-human expression bridge.")
    parser.add_argument("--sheep-pseudobulk", required=True)
    parser.add_argument("--human-h5ad", required=True)
    parser.add_argument("--human-group-col", required=True)
    parser.add_argument("--human-layer", default="")
    parser.add_argument("--ortholog", required=True)
    parser.add_argument("--min-cells", type=int, default=20)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--title", default="Sheep-Human Cross-Species Expression Correlation")
    args = parser.parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    sheep_raw = pd.read_csv(args.sheep_pseudobulk, sep="\t")
    if sheep_raw["gene"].duplicated().any():
        # Deterministically aggregate duplicate sheep gene rows by mean instead of arbitrary drop
        sheep = sheep_raw.groupby("gene", as_index=True).mean(numeric_only=True)
    else:
        sheep = sheep_raw.set_index("gene")
    adata = read_h5ad_any(Path(args.human_h5ad))
    human = compute_human_pseudobulk(
        adata, args.human_group_col, min_cells=args.min_cells, layer=args.human_layer or None
    )

    # Filter strictly to unique 1:1 ortholog pairs (drop any ambiguous many-to-one mappings)
    orth = pd.read_csv(args.ortholog, sep="\t")
    orth = orth[
        (orth["Human_homology_type"] == "ortholog_one2one")
        & orth["Sheep_gene_name"].notna()
    ].copy()

    # Prefer hg19 symbol column; fallback to hg38 if overlap is empty
    human_col = "Human_gene_name_hg19"
    common = orth[
        orth["Sheep_gene_name"].isin(sheep.index) & orth[human_col].isin(human.index)
    ].copy()
    if common.empty and "Human_gene_name_hg38" in orth.columns:
        human_col = "Human_gene_name_hg38"
        common = orth[
            orth["Sheep_gene_name"].isin(sheep.index) & orth[human_col].isin(human.index)
        ].copy()

    # Exclude any ambiguous duplicate symbols on either species side (order-independent)
    common = common.drop_duplicates([human_col, "Sheep_gene_name"])
    dup_h = common[human_col].duplicated(keep=False)
    dup_s = common["Sheep_gene_name"].duplicated(keep=False)
    common = common[~(dup_h | dup_s)].copy()
    if len(common) < 50:
        raise RuntimeError(f"Too few matched 1:1 ortholog genes ({len(common)}); check gene symbols.")

    sheep_m = sheep.loc[common["Sheep_gene_name"].values].copy()
    human_m = human.loc[common[human_col].values].copy()
    sheep_m.index = common[human_col].values

    # Compute Spearman correlation across shared ortholog genes
    corr = pd.DataFrame(
        index=sheep_m.columns, columns=human_m.columns, dtype=float
    )
    for sc_col in sheep_m.columns:
        for hu_col in human_m.columns:
            corr.loc[sc_col, hu_col] = sheep_m[sc_col].corr(human_m[hu_col], method="spearman")

    corr.to_csv(f"{out_prefix}.spearman_corr.tsv", sep="\t")

    # Render heatmap preview
    fig_w = max(6.0, 0.45 * corr.shape[1] + 2.5)
    fig_h = max(5.0, 0.35 * corr.shape[0] + 2.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sns.heatmap(corr, cmap="RdBu_r", center=0.0, ax=ax, cbar_kws={"label": "Spearman r"})
    ax.set_title(f"{args.title} (n={len(common)} 1:1 orthologs)")
    plt.tight_layout()
    fig.savefig(f"{out_prefix}.heatmap.pdf", dpi=300)
    fig.savefig(f"{out_prefix}.heatmap.png", dpi=300)
    plt.close(fig)
    print(f"[OK] Saved correlation matrix & heatmap to {out_prefix}.* (orthologs={len(common)})")


if __name__ == "__main__":
    main()
