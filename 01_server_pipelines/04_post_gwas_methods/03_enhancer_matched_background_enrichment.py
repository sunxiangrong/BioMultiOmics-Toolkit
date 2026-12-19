#!/usr/bin/env python3
"""
================================================================================
【脚本名称】03_enhancer_matched_background_enrichment.py
【功能定位】候选 QTL/ieQTL Lead SNP 在活性增强子（如 SheepEpimap E5）中的匹配背景置换富集检验
【原始来源】整理自 <project:sheepgtex-eqtl-ieqtl>/scripts/ieqtl_pph_e5_matched_background.py

【关键参数（命令行传入）】
  --leads        : 候选 lead SNP 清单 TSV（必需列：tissue, cell_type, phenotype2, variant_id, chrom, pos）
  --ieqtl-root   : ieQTL 分组织/细胞类型 nominal cis-QTL 根目录（<tissue>/<cell_type>.cis_qtl.tsv.gz）
  --e5-bed       : 活性增强子 BED 文件（.bed.gz，0-based half-open）
  --out-dir      : 输出目录（生成匹配背景摘要 TSV 与置换分布图）
  --permutations : 置换抽样次数（默认 1000）
  --seed         : 固定随机种子（默认 20260718，保证结果严格可复现）

【注意事项 / 踩坑提示】
  1. 坐标系防御：Lead SNP 的 pos 为 1-based，BED 为 0-based half-open；重叠检验前自动执行 pos - 1 转换。
  2. 大文件内存防御：读取 nominal cis_qtl.tsv.gz 时采用 chunksize=250_000 流式分块筛选目标基因，避免爆内存。
  3. 匹配原则：从同一基因非显著位点（pval_g2 > 0.05）中按 AF（±0.03 尺度）与 log1p(|TSS 距离|) 联合匹配 Top-100 背景池，减少 MAF 和 TSS 距离混杂。
================================================================================
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def wilson_interval(successes: int, total: int) -> tuple[float, float]:
    """Compute 95% Wilson score confidence interval for a binomial proportion."""
    if total == 0:
        return (0.0, 0.0)
    z = float(norm.ppf(0.975))
    p = successes / total
    denom = 1.0 + z * z / total
    center = (p + z * z / (2.0 * total)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * total)) / total) / denom
    return center - half, center + half


def load_bed_intervals(bed_gz: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Load 0-based half-open BED intervals grouped by chromosome."""
    df = pd.read_csv(
        bed_gz, sep="\t", compression="gzip", header=None,
        usecols=[0, 1, 2], names=["chrom", "start", "end"],
    )
    return {
        str(c): (blk["start"].to_numpy(dtype=np.int64), blk["end"].to_numpy(dtype=np.int64))
        for c, blk in df.groupby("chrom", sort=False)
    }


def check_overlap(frame: pd.DataFrame, intervals: dict[str, tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Test whether 1-based SNP positions fall inside 0-based half-open BED intervals."""
    frame = frame.reset_index(drop=True)
    hits = np.zeros(len(frame), dtype=bool)
    for chrom, idxs in frame.groupby("chrom", sort=False).groups.items():
        if str(chrom) not in intervals:
            continue
        starts, ends = intervals[str(chrom)]
        pos_0based = frame.loc[idxs, "pos"].to_numpy(dtype=np.int64) - 1
        at = np.searchsorted(starts, pos_0based, side="right") - 1
        valid = at >= 0
        local = np.zeros(len(pos_0based), dtype=bool)
        local[valid] = pos_0based[valid] < ends[at[valid]]
        hits[frame.index.get_indexer(idxs)] = local
    return hits


def build_matched_pools(leads: pd.DataFrame, ieqtl_root: Path) -> tuple[pd.DataFrame, list[pd.DataFrame]]:
    """Stream nominal cis-QTL files and construct AF + TSS-distance matched background pools."""
    kept_rows = []
    pools: list[pd.DataFrame] = []

    for (tissue, cell_type), blk in leads.groupby(["tissue", "cell_type"], sort=False):
        target_genes = set(blk["phenotype2"].astype(str))
        qtl_path = ieqtl_root / str(tissue) / f"{cell_type}.cis_qtl.tsv.gz"
        chunks = []
        for chunk in pd.read_csv(
            qtl_path, sep="\t", compression="gzip",
            usecols=["pheno_id", "variant_id", "start_distance", "af", "pval_g2"],
            chunksize=250_000,
        ):
            sub = chunk[chunk["pheno_id"].astype(str).isin(target_genes)]
            if not sub.empty:
                chunks.append(sub)
        if not chunks:
            continue
        nominal = pd.concat(chunks, ignore_index=True)

        for row in blk.itertuples(index=False):
            g_df = nominal[nominal["pheno_id"].astype(str) == str(row.phenotype2)]
            actual = g_df[g_df["variant_id"] == row.variant_id]
            if actual.empty:
                continue
            actual_row = actual.iloc[0]
            bg = g_df[(g_df["pval_g2"] > 0.05) & (g_df["variant_id"] != row.variant_id)].copy()
            if bg.empty:
                continue

            lead_af = float(actual_row["af"])
            lead_dist = math.log1p(abs(float(actual_row["start_distance"])))
            bg["match_score"] = (
                np.abs(bg["af"].astype(float) - lead_af) / 0.03
                + np.abs(np.log1p(np.abs(bg["start_distance"].astype(float))) - lead_dist) / 0.50
            )
            top_pool = bg.nsmallest(min(100, len(bg)), "match_score").copy()
            parts = top_pool["variant_id"].str.split("_", n=2, expand=True)
            top_pool["chrom"] = parts[0].astype(str)
            top_pool["pos"] = parts[1].astype(np.int64)
            kept_rows.append(row._asdict())
            pools.append(top_pool[["chrom", "pos"]])

    return pd.DataFrame(kept_rows), pools


def main() -> None:
    parser = argparse.ArgumentParser(description="Matched-background enhancer enrichment for QTL lead SNPs.")
    parser.add_argument("--leads", required=True)
    parser.add_argument("--ieqtl-root", required=True)
    parser.add_argument("--e5-bed", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260718)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    leads = pd.read_csv(args.leads, sep="\t")
    intervals = load_bed_intervals(Path(args.e5_bed))
    matched_leads, pools = build_matched_pools(leads, Path(args.ieqtl_root))
    if matched_leads.empty:
        raise RuntimeError("No matched leads found; verify variant_id and tissue/cell_type paths.")

    obs_hits = int(check_overlap(matched_leads, intervals).sum())
    n_total = len(matched_leads)
    obs_rate = obs_hits / n_total
    ci_lo, ci_hi = wilson_interval(obs_hits, n_total)

    # Precompute binary overlap indicators per pool for fast vectorized permutation
    pool_hits = [check_overlap(p, intervals).astype(np.int8) for p in pools]
    rng = np.random.default_rng(args.seed)
    perm_counts = np.zeros(args.permutations, dtype=np.int64)
    for arr in pool_hits:
        perm_counts += arr[rng.integers(0, len(arr), size=args.permutations)]

    perm_rates = perm_counts / n_total
    emp_p = float((np.sum(perm_counts >= obs_hits) + 1) / (args.permutations + 1))

    summary = pd.DataFrame([{
        "n_matched_leads": n_total,
        "observed_overlap": obs_hits,
        "observed_rate": obs_rate,
        "wilson_ci95_low": ci_lo,
        "wilson_ci95_high": ci_hi,
        "perm_mean_rate": float(perm_rates.mean()),
        "fold_enrichment": obs_rate / float(perm_rates.mean()) if perm_rates.mean() > 0 else np.nan,
        "empirical_p_one_sided": emp_p,
        "permutations": args.permutations,
        "seed": args.seed,
    }])
    summary.to_csv(out_dir / "enhancer_matched_enrichment_summary.tsv", sep="\t", index=False)
    print(f"[OK] Observed {obs_hits}/{n_total} ({obs_rate:.4f}) vs perm mean {perm_rates.mean():.4f}, emp P={emp_p:.4g}")


if __name__ == "__main__":
    main()
