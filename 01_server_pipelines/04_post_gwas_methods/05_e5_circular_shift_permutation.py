#!/usr/bin/env python3
"""
================================================================================
【脚本名称】05_e5_circular_shift_permutation.py
【功能定位】全基因组 SNP 序列循环平移置换检验（10,000 次），评估 GWAS 效应在活性增强子（如 E5 BED）或染色质状态中的富集度
【方法参考】整理自 SheepEpimap / SheepGTEx 羊 GWAS × E5 10,000 次循环平移置换流程

【关键参数（命令行传入）】
  --gwas-tsv     : 全基因组 GWAS 汇总表（必需列：CHR, POS, BETA 或 Z；按基因组顺序排列）
  --bed-dir      : 待检验调控元件 BED 文件目录（*.bed 或 *.bed.gz，0-based half-open）
  --stat-col     : 效应统计量列名（默认 Z；自动取平方 stat^2 作为观测统计量之和）
  --n-perm       : 循环平移置换次数（默认 10000）
  --seed         : 固定随机种子（默认 42）
  --out-tsv      : 输出富集摘要 TSV（含观测和、零分布均值、富集倍数、经验 P 与 BH-FDR）

【注意事项 / 踩坑提示】
  1. 坐标系防御：GWAS POS 为 1-based，BED 为 0-based half-open，重叠判断前显式执行 pos - 1。
  2. 保持局部 LD 结构：沿全基因组排序后的 SNP 索引做整体循环平移（circular shift），相比纯随机抽 SNP 能更好地保留局部 LD 相关性。
  3. 多重检验校正：对所有检验的组织/染色质状态 BED 轨道统一执行 Benjamini-Hochberg FDR 校正。
================================================================================
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def load_bed_by_chrom(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Load 0-based half-open BED intervals merged per chromosome."""
    opener = gzip.open if path.suffix == ".gz" else open
    by_chr: dict[str, list[tuple[int, int]]] = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            c = parts[0].removeprefix("chr")
            lo, hi = int(parts[1]), int(parts[2])
            if hi > lo:
                by_chr.setdefault(c, []).append((lo, hi))

    merged_out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c, segs in by_chr.items():
        merged: list[list[int]] = []
        for lo, hi in sorted(segs):
            if merged and lo <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], hi)
            else:
                merged.append([lo, hi])
        arr = np.array(merged, dtype=np.int64)
        merged_out[c] = (arr[:, 0], arr[:, 1])
    return merged_out


def overlap_mask(gwas_chr: np.ndarray, gwas_pos0: np.ndarray, bed_map: dict[str, tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Compute boolean SNP overlap mask against merged 0-based BED intervals."""
    mask = np.zeros(len(gwas_pos0), dtype=bool)
    for c, (starts, ends) in bed_map.items():
        idx_c = np.flatnonzero(gwas_chr == c)
        if len(idx_c) == 0:
            continue
        p = gwas_pos0[idx_c]
        at = np.searchsorted(starts, p, side="right") - 1
        valid = at >= 0
        hits = np.zeros(len(p), dtype=bool)
        hits[valid] = p[valid] < ends[at[valid]]
        mask[idx_c] = hits
    return mask


def main() -> None:
    parser = argparse.ArgumentParser(description="Genome-wide circular-shift permutation enrichment for BED tracks.")
    parser.add_argument("--gwas-tsv", required=True)
    parser.add_argument("--bed-dir", required=True)
    parser.add_argument("--stat-col", default="Z")
    parser.add_argument("--n-perm", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out-tsv", required=True)
    args = parser.parse_args()

    gwas = pd.read_csv(args.gwas_tsv, sep="\t", usecols=["CHR", "POS", args.stat_col])
    gwas = gwas.dropna().copy()
    gwas["CHR"] = gwas["CHR"].astype(str).str.removeprefix("chr")
    gwas["POS"] = gwas["POS"].astype(np.int64)
    gwas = gwas.sort_values(["CHR", "POS"]).reset_index(drop=True)

    n_snps = len(gwas)
    if n_snps == 0:
        raise RuntimeError("Empty GWAS table after filtering.")

    stat_sq = np.square(gwas[args.stat_col].to_numpy(dtype=np.float64))
    gwas_chr = gwas["CHR"].to_numpy(dtype=str)
    gwas_pos0 = gwas["POS"].to_numpy(dtype=np.int64) - 1  # Convert 1-based GWAS POS to 0-based

    bed_files = sorted(list(Path(args.bed_dir).glob("*.bed")) + list(Path(args.bed_dir).glob("*.bed.gz")))
    if not bed_files:
        raise FileNotFoundError(f"No .bed or .bed.gz files found in {args.bed_dir}")

    rng = np.random.default_rng(args.seed)
    shifts = rng.integers(1, n_snps, size=args.n_perm)

    rows = []
    for bf in bed_files:
        bed_map = load_bed_by_chrom(bf)
        hit_idx = np.flatnonzero(overlap_mask(gwas_chr, gwas_pos0, bed_map))
        if len(hit_idx) == 0:
            rows.append({"track": bf.name, "n_hit_snps": 0, "obs_sum_sq": 0.0,
                         "perm_mean": np.nan, "fold": np.nan, "emp_p": 1.0})
            continue

        obs_val = float(stat_sq[hit_idx].sum())
        # Evaluate circularly shifted hit indices in chunks to bound peak memory
        perm_vals = np.empty(args.n_perm, dtype=np.float64)
        for i, sh in enumerate(shifts):
            perm_vals[i] = stat_sq[(hit_idx + sh) % n_snps].sum()

        perm_mean = float(perm_vals.mean())
        emp_p = float((np.sum(perm_vals >= obs_val) + 1) / (args.n_perm + 1))
        rows.append({
            "track": bf.name,
            "n_hit_snps": int(len(hit_idx)),
            "obs_sum_sq": obs_val,
            "perm_mean": perm_mean,
            "fold": obs_val / perm_mean if perm_mean > 0 else np.nan,
            "emp_p": emp_p,
        })

    res = pd.DataFrame(rows)
    res["fdr_bh"] = multipletests(res["emp_p"].to_numpy(), method="fdr_bh")[1]
    out_path = Path(args.out_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res.sort_values("emp_p").to_csv(out_path, sep="\t", index=False)
    print(f"[OK] Tested {len(res)} BED tracks ({args.n_perm} circular shifts) -> {out_path}")


if __name__ == "__main__":
    main()
