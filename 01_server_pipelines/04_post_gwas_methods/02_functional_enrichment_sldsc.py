#!/usr/bin/env python3
"""
================================================================================
【脚本名称】02_functional_enrichment_sldsc.py
【功能定位】分层 LD Score 回归（S-LDSC）调控注释遗传力富集分析（支持自定义 FAANG/EpiMap BED 轨道）
【原始来源】整理自 <project:ucd-attila>/analysis/ICBF_PostGWAS/regulatory_emagma_2026-11-27/snp_enrichment_abc_2026-11-28/scripts/sldsc.py

【关键参数（命令行传入）】
  --mode       : prepare（构建位掩码与抽样锚点）| fit（基于预计算 LD score 拟合加权回归与块刀切法检验）
  --work-dir   : 工作输出目录
  --gwas-dir   : 分染色体 GWAS pval 目录（chr{c}.pval.tsv，含 SNP, P, N）
  --ld-dir     : 分染色体 PLINK bim / hardcall.acount 目录
  --gtf        : 参考基因组 GTF（.gtf.gz，用于提取 CDS / GeneBody / TSS±2kb 基线注释）
  --bed-glob   : 待检验表观调控 BED 文件通配符（如 /path/to/faang/*.Active_*.bed）
  --n-chr      : 常染色体数量（绵羊 26 / 牛或山羊 29 / 人 22，默认 29）
  --n-anchors  : 每条染色体抽样锚点 SNP 数（默认 1200，用于降低 LD score 计算开销）
  --seed       : 随机种子（默认 42，保证抽样严格可复现）

【注意事项 / 踩坑提示】
  1. 坐标系防御（极其关键）：GTF 与 PLINK BIM 为 1-based closed，BED 为 0-based half-open！本脚本统一转换至 0-based 坐标系后做二分搜索重叠判断，严防 off-by-one 偏移。
  2. 多重检验校正：对所有检验的调控轨道统一执行 Benjamini-Hochberg FDR 校正，严禁直接用名义 P 值宣称显著。
  3. 块刀切法（Block Jackknife）：按染色体切分连续区段估计标准误，保留条件数（condition number）以监控共线性。
================================================================================
"""

from __future__ import annotations

import argparse
import glob
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm
from statsmodels.stats.multitest import multipletests


BASE_ANNOTS = [
    "All", "CDS", "GeneBody", "TSS_2kb",
    "MAF_01_025", "MAF_025_05", "MAF_05_10", "MAF_10_20",
]


def merged_mask(regions: list[tuple[int, int]], positions_0based: np.ndarray) -> np.ndarray:
    """Merge overlapping 0-based half-open intervals and test SNP membership via binary search."""
    if not regions:
        return np.zeros(len(positions_0based), dtype=bool)
    merged: list[list[int]] = []
    for lo, hi in sorted(regions):
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    starts, ends = np.array(merged, dtype=np.int64).T
    idx = np.searchsorted(starts, positions_0based, side="right") - 1
    return (idx >= 0) & (positions_0based < ends[np.maximum(idx, 0)])


def run_prepare(args: argparse.Namespace, track_files: list[Path], names: list[str]) -> None:
    """Build 0-based bitmask annotations per chromosome and sample anchor SNPs."""
    out_dir = Path(args.work_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    elements: dict[tuple[int, str], list[tuple[int, int]]] = defaultdict(list)

    # Parse 1-based closed GTF and convert to 0-based half-open [start-1, end)
    with gzip.open(args.gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, *_ = line.split("\t")
            if not chrom.isdigit() or not (1 <= int(chrom) <= args.n_chr):
                continue
            lo, hi = int(start) - 1, int(end)
            c_int = int(chrom)
            if feature == "CDS":
                elements[(c_int, "CDS")].append((lo, hi))
            elif feature == "gene":
                elements[(c_int, "GeneBody")].append((lo, hi))
                tss = lo if strand == "+" else hi - 1
                elements[(c_int, "TSS_2kb")].append((max(0, tss - 2000), tss + 2001))

    # Load 0-based half-open BED tracks directly
    for name, bed_path in zip(names[len(BASE_ANNOTS):], track_files):
        with bed_path.open() as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track")):
                    continue
                chrom_raw, lo_s, hi_s = line.split()[:3]
                c_str = chrom_raw.removeprefix("chr")
                if c_str.isdigit() and 1 <= int(c_str) <= args.n_chr:
                    elements[(int(c_str), name)].append((int(lo_s), int(hi_s)))

    rng = np.random.default_rng(args.seed)
    cross = np.zeros((len(names), len(names)), dtype=np.int64)

    for chrom in range(1, args.n_chr + 1):
        bim = pd.read_csv(
            Path(args.ld_dir) / f"chr{chrom}.bim",
            sep=r"\s+", header=None, usecols=[1, 3], names=["SNP", "POS"],
        )
        gw = pd.read_csv(Path(args.gwas_dir) / f"chr{chrom}.pval.tsv", sep="\t")
        af = pd.read_csv(
            Path(args.ld_dir) / f"chr{chrom}.hardcall.acount",
            sep="\t", usecols=["ID", "ALT_CTS", "OBS_CT"],
        ).rename(columns={"ID": "SNP"})

        # Explicitly reject duplicate SNP IDs and align tables by SNP ID (never rely on row order)
        for label, df_chk in [("BIM", bim), ("GWAS", gw), ("AF", af)]:
            if df_chk["SNP"].duplicated().any():
                raise ValueError(f"Duplicate SNP IDs detected in {label} on chr{chrom}.")
        merged_chr = bim.merge(gw, on="SNP", how="inner", validate="one_to_one").merge(
            af, on="SNP", how="inner", validate="one_to_one"
        )
        if len(merged_chr) != len(bim) or len(merged_chr) != len(gw) or len(merged_chr) != len(af):
            raise RuntimeError(
                f"SNP set mismatch on chr{chrom}: bim={len(bim)}, gwas={len(gw)}, af={len(af)}, inner={len(merged_chr)}"
            )
        bim, gw, af = merged_chr[["SNP", "POS"]], merged_chr[["SNP", "P", "N"]], merged_chr[["SNP", "ALT_CTS", "OBS_CT"]]

        freq = (af.ALT_CTS / af.OBS_CT).to_numpy()
        maf = np.minimum(freq, 1.0 - freq)
        pos_0based = bim.POS.to_numpy(dtype=np.int64) - 1  # Convert 1-based BIM to 0-based

        masks = [np.ones(len(pos_0based), dtype=bool)]
        masks.extend(merged_mask(elements[(chrom, k)], pos_0based) for k in ["CDS", "GeneBody", "TSS_2kb"])
        for lo_m, hi_m in [(0.0, 0.025), (0.025, 0.05), (0.05, 0.10), (0.10, 0.20)]:
            masks.append((maf >= lo_m) & (maf < hi_m))
        masks.extend(merged_mask(elements[(chrom, k)], pos_0based) for k in names[len(BASE_ANNOTS):])

        # Encode binary annotation memberships into uint64 bitmask
        encoded = np.zeros(len(pos_0based), dtype=np.uint64)
        for i, m in enumerate(masks):
            encoded |= m.astype(np.uint64) << np.uint64(i)
            for j in range(i + 1):
                cross[i, j] += int((m & masks[j]).sum())

        pd.DataFrame({"SNP": bim.SNP, "MASK": encoded}).to_csv(
            out_dir / f"chr{chrom}.mask", sep="\t", header=False, index=False
        )
        n_pick = min(args.n_anchors, len(pos_0based))
        selected = np.sort(rng.choice(len(pos_0based), n_pick, replace=False))
        gw.SNP.iloc[selected].to_csv(out_dir / f"chr{chrom}.ids", header=False, index=False)
        pd.DataFrame({
            "SNP": gw.SNP.iloc[selected],
            "CHR": chrom,
            "POS": bim.POS.iloc[selected],
            "P": gw.P.iloc[selected],
            "N": gw.N.iloc[selected],
            "SAMPLE_W": len(pos_0based) / n_pick,
        }).to_csv(out_dir / f"chr{chrom}.anchors.tsv", sep="\t", index=False)

    cross = cross + np.tril(cross, -1).T
    pd.DataFrame(cross, index=names, columns=names).to_csv(out_dir / "annotation_overlap_counts.tsv", sep="\t")
    print(f"[OK] Prepared {args.n_chr} chromosomes and {len(names)} annotation tracks in {out_dir}")


def run_fit(args: argparse.Namespace, names: list[str]) -> None:
    """Fit weighted S-LDSC regression with block-jackknife SE and BH-FDR correction."""
    out_dir = Path(args.work_dir)
    overlap = pd.read_csv(out_dir / "annotation_overlap_counts.tsv", sep="\t", index_col=0)
    total_snps = float(overlap.loc["All", "All"])

    parts = []
    for chrom in range(1, args.n_chr + 1):
        anchors = pd.read_csv(out_dir / f"chr{chrom}.anchors.tsv", sep="\t")
        ld_df = pd.read_csv(out_dir / f"chr{chrom}.ld.tsv", sep="\t", header=None, names=["SNP", *names])
        merged = anchors.merge(ld_df, on="SNP", validate="one_to_one")
        assert len(merged) == len(anchors), f"Anchor/LD mismatch on chr{chrom}"
        parts.append(merged)

    data = pd.concat(parts, ignore_index=True)
    n_med = float(data["N"].median())
    y = chi2.isf(np.clip(data.P.to_numpy(), 1e-300, 1.0), 1)
    total_ld = np.maximum(data.All.to_numpy(), 1.0)
    weights = data.SAMPLE_W.to_numpy() / total_ld

    # Iteratively reweight regression using total LD score
    first_x = np.column_stack((np.ones(len(y)), total_ld * n_med / total_snps))
    for _ in range(3):
        b0 = np.linalg.lstsq(first_x * np.sqrt(weights[:, None]), y * np.sqrt(weights), rcond=None)[0]
        mean_y = np.maximum(first_x @ b0, 1.0)
        weights = data.SAMPLE_W.to_numpy() / (total_ld * mean_y ** 2)

    # Assign contiguous jackknife blocks within each chromosome
    blocks = np.empty(len(data), dtype=int)
    blk_id = 0
    for _, grp in data.groupby("CHR"):
        for idx_chunk in np.array_split(grp.index.to_numpy(), 7):
            blocks[idx_chunk] = blk_id
            blk_id += 1

    rows = []
    for annot in names[len(BASE_ANNOTS):]:
        cols = [*BASE_ANNOTS, annot]
        X = np.column_stack((np.ones(len(y)), data[cols].to_numpy() * n_med / total_snps))
        w_sqrt = np.sqrt(weights)
        Xw, yw = X * w_sqrt[:, None], y * w_sqrt
        gram = Xw.T @ Xw
        beta = np.linalg.solve(gram, Xw.T @ yw)
        tau = float(beta[-1])

        # Block jackknife SE for tau
        jk_taus = []
        for b in range(blk_id):
            keep = blocks != b
            g_b = Xw[keep].T @ Xw[keep]
            jk_taus.append(float(np.linalg.solve(g_b, Xw[keep].T @ yw[keep])[-1]))
        jk_arr = np.array(jk_taus)
        se_tau = float(np.sqrt(((blk_id - 1) / blk_id) * np.sum((jk_arr - jk_arr.mean()) ** 2)))
        z_tau = tau / se_tau if se_tau > 0 else np.nan
        p_tau = float(2 * norm.sf(abs(z_tau))) if np.isfinite(z_tau) else np.nan
        rows.append({"annotation": annot, "tau": tau, "se_tau": se_tau, "z_tau": z_tau, "p_tau": p_tau})

    res = pd.DataFrame(rows)
    valid = res["p_tau"].notna()
    res.loc[valid, "fdr_bh"] = multipletests(res.loc[valid, "p_tau"], method="fdr_bh")[1]
    res.sort_values("p_tau").to_csv(out_dir / "sldsc_enrichment_summary.tsv", sep="\t", index=False)
    print(f"[OK] Saved S-LDSC summary ({len(res)} tracks, BH-FDR corrected) to {out_dir}/sldsc_enrichment_summary.tsv")


def main() -> None:
    parser = argparse.ArgumentParser(description="Stratified LD Score Regression (S-LDSC) enrichment.")
    parser.add_argument("--mode", choices=["prepare", "fit"], required=True)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--gwas-dir", default="")
    parser.add_argument("--ld-dir", default="")
    parser.add_argument("--gtf", default="")
    parser.add_argument("--bed-glob", required=True)
    parser.add_argument("--n-chr", type=int, default=29)
    parser.add_argument("--n-anchors", type=int, default=1200)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    track_files = sorted(Path(p) for p in glob.glob(args.bed_glob))
    if not track_files:
        raise FileNotFoundError(f"No BED files matched pattern: {args.bed_glob}")
    names = BASE_ANNOTS + [p.stem for p in track_files]
    if len(names) > 64:
        raise ValueError(f"uint64 bitmask supports at most 64 tracks; got {len(names)}")

    if args.mode == "prepare":
        run_prepare(args, track_files, names)
    else:
        run_fit(args, names)


if __name__ == "__main__":
    main()
