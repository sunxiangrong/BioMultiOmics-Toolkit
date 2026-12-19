#!/usr/bin/env python3
"""
================================================================================
【脚本名称】07_scpagwas_cell_trait_mapping.py
【功能定位】单细胞复杂性状细胞定位（scPagwas）分层下采样预处理与分析输入校验模板
【方法参考】整理自 SheepCA scPagwas 绵羊/人类跨物种细胞类型性状映射主线

【关键参数（命令行传入）】
  --h5ad        : 注释好的单细胞 AnnData 对象（.h5ad）
  --group-col   : 细胞类型/谱系分组列名（例如 cell_type 或 lineage）
  --max-per-grp : 每个细胞类型分层下采样上限（默认 2000，兼顾计算效率与稀有细胞保留）
  --min-per-grp : 单个细胞类型最少保留细胞数（默认 20，过少则跳过）
  --seed        : 固定随机种子（默认 42）
  --out-h5ad    : 下采样后用于 scPagwas 的标准输出 `.h5ad` 路径

【注意事项 / 踩坑提示】
  1. 大图谱内存防御：百万级单细胞图谱直接跑全量 scPagwas 极易 OOM；先按细胞类型分层下采样（stratified downsampling）保留全部稀有细胞、仅压缩超大细胞群。
  2. 基因符号映射：人–羊跨物种映射前，必须先将绵羊基因名严格转换为 1:1 直系同源人类基因符号并剔除歧义重复项。
  3. 可复现性：固定随机种子并导出分组采样前后细胞数对照表（*.downsample_audit.tsv）。
================================================================================
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc


def main() -> None:
    parser = argparse.ArgumentParser(description="Stratified downsampling & QC preparation for scPagwas.")
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--group-col", required=True)
    parser.add_argument("--max-per-grp", type=int, default=2000)
    parser.add_argument("--min-per-grp", type=int, default=20)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out-h5ad", required=True)
    args = parser.parse_args()

    out_path = Path(args.out_h5ad)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    if args.group_col not in adata.obs.columns:
        raise ValueError(f"Column '{args.group_col}' not found in adata.obs.")

    rng = np.random.default_rng(args.seed)
    groups = adata.obs[args.group_col].astype(str)
    keep_indices: list[int] = []
    audit_rows = []

    for grp, idxs in groups.groupby(groups).groups.items():
        pos_idx = adata.obs.index.get_indexer(idxs)
        n_orig = len(pos_idx)
        if n_orig < args.min_per_grp:
            audit_rows.append({"group": grp, "n_original": n_orig, "n_retained": 0, "status": "dropped_too_small"})
            continue
        if n_orig > args.max_per_grp:
            chosen = np.sort(rng.choice(pos_idx, size=args.max_per_grp, replace=False))
        else:
            chosen = np.sort(pos_idx)
        keep_indices.extend(chosen.tolist())
        audit_rows.append({"group": grp, "n_original": n_orig, "n_retained": len(chosen), "status": "kept"})

    if not keep_indices:
        raise RuntimeError("No cells retained after stratified downsampling.")

    adata_sub = adata[sorted(keep_indices)].copy()
    adata_sub.write_h5ad(out_path, compression="gzip")

    audit_df = pd.DataFrame(audit_rows).sort_values("n_original", ascending=False)
    audit_df.to_csv(out_path.with_suffix(".downsample_audit.tsv"), sep="\t", index=False)
    print(f"[OK] Downsampled {adata.n_obs:,} -> {adata_sub.n_obs:,} cells across {len(audit_df)} groups -> {out_path}")


if __name__ == "__main__":
    main()
