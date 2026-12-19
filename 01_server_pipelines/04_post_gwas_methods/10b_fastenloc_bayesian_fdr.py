#!/usr/bin/env python3
"""
================================================================================
模块名称：fastENLOC 基因级结果全基因组汇总与 Bayesian FDR / GRCP 筛选脚本
适用场景：
  汇总 10_fastenloc_finemap_coloc.sh 按染色体输出的 *.enloc.gene.out 文件，
  同时支持两种严谨的显著性口径并明确区分输出：
    1) 全基因组 Bayesian FDR 控制（默认 FDR <= 0.05，Newton et al. 2004 / Wen et al. 2017）；
    2) 固定基因级共定位后验概率阈值（默认 GRCP >= 0.50）。

关键参数说明：
  --input-dir    : 包含 *.enloc.gene.out 的目录（支持递归扫描）
  --tissue       : 组织名称标签（写入输出表）
  --trait        : 性状名称标签（写入输出表）
  --output-dir   : 输出目录
  --fdr-level    : Bayesian FDR 控制上限（默认 0.05；严禁误设为 0.90！）
  --grcp-cutoff  : 固定 GRCP 阈值（默认 0.50）

注意事项 / 常见坑点：
  1. Bayesian FDR 方向：局部错误发现率 lfdr = 1 - GRCP，按 lfdr 从小到大排序后
     计算累计均值 cumsum(lfdr) / rank <= fdr_level。控制 5% FDR 应传 --fdr-level 0.05，
     切勿与置信度 0.95 混淆。
  2. 全基因组合并：本脚本先合并该组织×性状的全部染色体基因结果，再统一计算
     全基因组 Bayesian FDR，避免逐染色体单独算 FDR 导致不同染色体阈值不一致。
  3. 缺失/非法值防御：自动过滤 GRCP 为 NaN 或超出 [0, 1] 范围的异常行并告警。

输入文件格式：
  fastENLOC 生成的 *.enloc.gene.out（空白分隔，至少包含 Gene、GRCP 两列）。

输出产物：
  - <tissue>_<trait>.all_genes.tsv        : 合并后的全基因组结果（含 lfdr 与 bayesian_fdr 列）
  - <tissue>_<trait>.sig_bfdr.tsv         : 通过 Bayesian FDR <= fdr_level 的显著基因表
  - <tissue>_<trait>.sig_grcp.tsv         : 通过 GRCP >= grcp_cutoff 的显著基因表
  - <tissue>_<trait>.summary.tsv          : 汇总统计（扫描文件数、基因数、阈值与命中数）
================================================================================
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Aggregate fastENLOC *.enloc.gene.out files with genome-wide Bayesian FDR and GRCP filtering."
    )
    parser.add_argument("--input-dir", required=True, type=Path, help="Directory containing *.enloc.gene.out files")
    parser.add_argument("--tissue", required=True, help="Tissue label")
    parser.add_argument("--trait", required=True, help="Trait label")
    parser.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    parser.add_argument(
        "--fdr-level",
        type=float,
        default=0.05,
        help="Genome-wide Bayesian FDR threshold (default: 0.05; must be in (0, 0.5])",
    )
    parser.add_argument(
        "--grcp-cutoff",
        type=float,
        default=0.50,
        help="Fixed GRCP threshold for secondary output (default: 0.50; must be in (0, 1])",
    )
    parser.add_argument(
        "--dedup-by",
        choices=["gene", "none"],
        default="gene",
        help="How to handle repeated Gene entries across blocks/chromosomes: 'gene' keeps max GRCP per gene (default); 'none' retains every gene-block row",
    )
    return parser.parse_args()


def compute_genomewide_bayesian_fdr(df: pd.DataFrame, fdr_level: float) -> tuple[pd.DataFrame, float]:
    """Compute local FDR and cumulative genome-wide Bayesian FDR without exceeding fdr_level on ties."""
    out = df.copy()
    out["lfdr"] = 1.0 - out["GRCP"].astype(float)
    out = out.sort_values(by=["lfdr", "Gene"], ascending=[True, True], kind="mergesort").reset_index(drop=True)
    ranks = np.arange(1, len(out) + 1, dtype=float)
    out["bayesian_fdr"] = np.cumsum(out["lfdr"].to_numpy()) / ranks
    out["pass_bfdr"] = False

    valid_idx = np.where(out["bayesian_fdr"].to_numpy() <= fdr_level)[0]
    if len(valid_idx) == 0:
        return out, float("nan")

    max_idx = int(valid_idx.max())
    # Enforce exact rank prefix [0 .. max_idx] so cumulative BFDR never exceeds fdr_level even under boundary ties
    out.loc[:max_idx, "pass_bfdr"] = True
    grcp_threshold = float(out.loc[max_idx, "GRCP"])
    return out, grcp_threshold


def main() -> int:
    args = parse_args()
    if not (0.0 < args.fdr_level <= 0.5):
        print(f"[ERROR] --fdr-level must be in (0, 0.5], got {args.fdr_level}", file=sys.stderr)
        return 1
    if not (0.0 < args.grcp_cutoff <= 1.0):
        print(f"[ERROR] --grcp-cutoff must be in (0, 1], got {args.grcp_cutoff}", file=sys.stderr)
        return 1
    if not args.input_dir.is_dir():
        print(f"[ERROR] Input directory not found: {args.input_dir}", file=sys.stderr)
        return 1

    gene_files = sorted(args.input_dir.rglob("*.enloc.gene.out"))
    if not gene_files:
        print(f"[ERROR] No *.enloc.gene.out files found under {args.input_dir}", file=sys.stderr)
        return 1

    frames: list[pd.DataFrame] = []
    for fpath in gene_files:
        try:
            df = pd.read_csv(fpath, sep=r"\s+")
        except Exception as exc:
            print(f"[WARN] Failed to read {fpath}: {exc}", file=sys.stderr)
            continue
        if not {"Gene", "GRCP"}.issubset(df.columns):
            print(f"[WARN] Missing required columns (Gene, GRCP) in {fpath}, skipping.", file=sys.stderr)
            continue
        df["GRCP"] = pd.to_numeric(df["GRCP"], errors="coerce")
        valid_mask = df["GRCP"].notna() & (df["GRCP"] >= 0.0) & (df["GRCP"] <= 1.0)
        dropped = int((~valid_mask).sum())
        if dropped > 0:
            print(f"[WARN] Dropped {dropped} invalid GRCP rows in {fpath}", file=sys.stderr)
        df = df.loc[valid_mask].copy()
        if df.empty:
            continue
        df["Tissue"] = args.tissue
        df["Trait"] = args.trait
        df["SourceFile"] = fpath.name
        frames.append(df)

    if not frames:
        print("[ERROR] No valid gene rows loaded from input files.", file=sys.stderr)
        return 1

    merged = pd.concat(frames, ignore_index=True)
    raw_rows = len(merged)
    if args.dedup_by == "gene":
        # Keep the max-GRCP record per gene when overlapping LD blocks emit repeated gene entries
        merged = (
            merged.sort_values(["GRCP", "SourceFile"], ascending=[False, True], kind="mergesort")
            .drop_duplicates(subset=["Gene"], keep="first")
            .reset_index(drop=True)
        )
        collapsed = raw_rows - len(merged)
        if collapsed > 0:
            print(f"[INFO] Collapsed {collapsed} duplicate Gene rows via max-GRCP (--dedup-by gene).")

    scored, grcp_bfdr_thr = compute_genomewide_bayesian_fdr(merged, args.fdr_level)
    sig_bfdr = scored.loc[scored["pass_bfdr"]].copy()
    sig_grcp = scored.loc[scored["GRCP"] >= args.grcp_cutoff].copy()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    prefix = args.output_dir / f"{args.tissue}_{args.trait}"
    scored.to_csv(f"{prefix}.all_genes.tsv", sep="\t", index=False)
    sig_bfdr.to_csv(f"{prefix}.sig_bfdr.tsv", sep="\t", index=False)
    sig_grcp.to_csv(f"{prefix}.sig_grcp.tsv", sep="\t", index=False)

    summary = pd.DataFrame(
        [
            {
                "Tissue": args.tissue,
                "Trait": args.trait,
                "FilesScanned": len(gene_files),
                "UniqueGenes": len(scored),
                "FDRLevel": args.fdr_level,
                "DerivedGRCPThreshold_BFDR": grcp_bfdr_thr,
                "SigGenes_BFDR": len(sig_bfdr),
                "FixedGRCPCutoff": args.grcp_cutoff,
                "SigGenes_GRCP": len(sig_grcp),
            }
        ]
    )
    summary.to_csv(f"{prefix}.summary.tsv", sep="\t", index=False)
    print(
        f"[OK] {args.tissue} x {args.trait}: {len(scored)} unique genes | "
        f"BFDR<={args.fdr_level}: {len(sig_bfdr)} (GRCP>={grcp_bfdr_thr:.4f}) | "
        f"GRCP>={args.grcp_cutoff}: {len(sig_grcp)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
