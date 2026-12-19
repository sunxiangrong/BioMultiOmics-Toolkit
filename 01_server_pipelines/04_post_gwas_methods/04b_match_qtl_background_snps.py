#!/usr/bin/env python3
"""
================================================================================
【脚本名称】04b_match_qtl_background_snps.py
【功能定位】为目标 molQTL SNP 集合构建 MAF-only 或 MAF + LD Score 匹配对照背景集（供 LDAK SumHer 遗传力对比）
【方法参考】整理自 SheepGTEx LDAK 匹配对照方案（MAF-only 分桶抽样；MAF ±0.02 + LD score ±0.1 SD 匹配）

【关键参数（命令行传入）】
  --target-snps : 目标 QTL SNP 列表（单列 SNP ID，无表头）
  --panel-stats : 全基因组候选背景 SNP 统计表 TSV（必需列：SNP, MAF；maf_ld 模式另需 LD_SCORE）
  --mode        : maf_only | maf_ld（默认 maf_ld）
  --maf-tol     : maf_ld 模式下的 MAF 容差窗口（默认 0.02）
  --ld-sd-tol   : maf_ld 模式下的 LD score 容差（全局 SD 倍数，默认 0.1）
  --seed        : 固定随机种子（默认 42）
  --out-prefix  : 输出前缀（生成 <prefix>.target.snps 与 <prefix>.matched_bg.snps 及匹配审计 TSV）

【注意事项 / 踩坑提示】
  1. 统计边界：目标 SNP 与匹配背景 SNP 分别送入 LDAK --sum-hers 拟合的 h² 比较仅用于配对对照，不等同于联合模型中的分区遗传力富集检验。
  2. 目标清单区分：MAF-only 通常使用显著 cis-molQTL 去重 SNP 集，MAF + LD score 通常使用独立位点集（*.indep.txt），切勿混用。
  3. 不放回抽样：背景池排除所有目标 SNP 后执行不放回匹配，确保目标与对照零重叠。
================================================================================
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Match background SNPs by MAF or MAF + LD score for LDAK SumHer.")
    parser.add_argument("--target-snps", required=True)
    parser.add_argument("--panel-stats", required=True)
    parser.add_argument("--mode", choices=["maf_only", "maf_ld"], default="maf_ld")
    parser.add_argument("--maf-tol", type=float, default=0.02)
    parser.add_argument("--ld-sd-tol", type=float, default=0.1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    targets_raw = pd.read_csv(args.target_snps, header=None, names=["SNP"])["SNP"].astype(str).drop_duplicates()
    panel = pd.read_csv(args.panel_stats, sep="\t")
    req_cols = {"SNP", "MAF"} | ({"LD_SCORE"} if args.mode == "maf_ld" else set())
    missing = req_cols - set(panel.columns)
    if missing:
        raise ValueError(f"Panel stats missing required columns: {missing}")

    panel["SNP"] = panel["SNP"].astype(str)
    panel = panel.drop_duplicates("SNP").dropna(subset=list(req_cols)).copy()
    panel["MAF"] = panel["MAF"].astype(float)
    panel = panel[(panel["MAF"] > 0.0) & (panel["MAF"] <= 0.5)].copy()

    target_set = set(targets_raw)
    t_df = panel[panel["SNP"].isin(target_set)].copy()
    bg_df = panel[~panel["SNP"].isin(target_set)].copy().reset_index(drop=True)

    if t_df.empty or bg_df.empty:
        raise RuntimeError(f"Empty target ({len(t_df)}) or background ({len(bg_df)}) after panel join.")

    rng = np.random.default_rng(args.seed)
    used_bg_idx: set[int] = set()
    matched_targets: list[str] = []
    matched_bg: list[str] = []

    if args.mode == "maf_only":
        # Group background SNPs by MAF rounded to 2 decimal places
        bg_df["maf_bin"] = bg_df["MAF"].round(2)
        t_df["maf_bin"] = t_df["MAF"].round(2)
        bin_map = {k: list(v) for k, v in bg_df.groupby("maf_bin").groups.items()}
        for k in bin_map:
            rng.shuffle(bin_map[k])

        for row in t_df.itertuples(index=False):
            pool = bin_map.get(row.maf_bin, [])
            while pool:
                cand_idx = pool.pop()
                if cand_idx not in used_bg_idx:
                    used_bg_idx.add(cand_idx)
                    matched_targets.append(row.SNP)
                    matched_bg.append(str(bg_df.at[cand_idx, "SNP"]))
                    break
    else:
        # Match within MAF +/- maf_tol and LD_SCORE +/- (ld_sd_tol * global SD)
        ld_sd = float(panel["LD_SCORE"].astype(float).std(ddof=1))
        ld_tol = args.ld_sd_tol * ld_sd
        bg_maf = bg_df["MAF"].to_numpy(dtype=float)
        bg_ld = bg_df["LD_SCORE"].to_numpy(dtype=float)
        bg_snps = bg_df["SNP"].to_numpy(dtype=str)

        for row in t_df.itertuples(index=False):
            mask = (np.abs(bg_maf - float(row.MAF)) <= args.maf_tol) & (
                np.abs(bg_ld - float(row.LD_SCORE)) <= ld_tol
            )
            cands = np.flatnonzero(mask)
            if len(cands) == 0:
                continue
            rng.shuffle(cands)
            for idx in cands:
                idx_int = int(idx)
                if idx_int not in used_bg_idx:
                    used_bg_idx.add(idx_int)
                    matched_targets.append(row.SNP)
                    matched_bg.append(str(bg_snps[idx_int]))
                    break

    if not matched_bg:
        raise RuntimeError("No background SNPs could be matched under the given tolerances.")

    pd.Series(matched_targets).to_csv(f"{out_prefix}.target.snps", index=False, header=False)
    pd.Series(matched_bg).to_csv(f"{out_prefix}.matched_bg.snps", index=False, header=False)

    audit = pd.DataFrame([{
        "mode": args.mode,
        "input_targets": len(t_df),
        "matched_pairs": len(matched_bg),
        "match_rate": len(matched_bg) / len(t_df),
        "seed": args.seed,
    }])
    audit.to_csv(f"{out_prefix}.match_audit.tsv", sep="\t", index=False)
    print(f"[OK] Matched {len(matched_bg)}/{len(t_df)} SNPs ({args.mode}) -> {out_prefix}.*")


if __name__ == "__main__":
    main()
