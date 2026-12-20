#!/usr/bin/env python3
"""
================================================================================
模块名称：官方分层 LDSC 自定义注释构建（0/1-based 严格对齐）与结果汇总脚本
适用场景：
  配套 12_official_sldsc_baseline_pipeline.sh 提供两个子命令：
    1) build_annot : 将 0-based 半开区间 BED（[start, end)）严格对齐至 1-based 闭区间
                     PLINK .bim 物理位置（x_0based = BP - 1），输出符合官方 ldsc.py
                     --thin-annot 规范的 <annot_id>.<chr>.annot.gz（单列 ANNOT）；
    2) summarize   : 批量解析 ldsc.py --h2 --print-coefficients 产出的 *.results 文件，
                     同时提取边际 Enrichment（Enrichment_p）与条件回归系数
                     Coefficient_z-score（换算单侧富集 P 与双侧 P），并跨全部检验执行
                     Benjamini-Hochberg FDR 校正。

注意事项 / 常见坑点（相比历史脚本的关键修复）：
  1. 严防 1-bp 单碱基偏移（Off-by-one defense）：
     标准 BED 为 0-based 半开区间 [START, END)，而 PLINK .bim 第 4 列 BP 为 1-based。
     1-based 坐标 BP 落在 BED 区间内当且仅当 START <= (BP - 1) < END！直接判断
     START <= BP < END 会造成全基因组所有区间整体右偏 1 bp。
  2. 区间归并与非单调 BIM 安全：先合并同染色体上重叠/相邻的 BED 区间，再用二分查找
     （np.searchsorted）向量化匹配，既支持百万级 SNP 秒级标注，也不依赖 .bim 严格递增。
================================================================================
"""

from __future__ import annotations

import argparse
import gzip
import math
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def load_and_merge_bed(bed_path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Load 0-based half-open BED [start, end) and merge overlapping intervals per chromosome."""
    df = pd.read_csv(
        bed_path, sep="\t", comment="#", header=None, usecols=[0, 1, 2], names=["CHR", "START", "END"]
    )
    raw_n = len(df)
    df["CHR"] = df["CHR"].astype(str).str.replace(r"^chr", "", regex=True, case=False)
    df["START"] = pd.to_numeric(df["START"], errors="coerce")
    df["END"] = pd.to_numeric(df["END"], errors="coerce")
    df = df.dropna(subset=["CHR", "START", "END"])
    df = df[(df["START"] >= 0) & (df["END"] > df["START"])].copy()
    dropped_n = raw_n - len(df)
    if dropped_n > 0:
        print(f"[WARN] Dropped {dropped_n} malformed/empty BED rows in {bed_path}", file=sys.stderr)
    if df.empty:
        raise ValueError(f"BED file contains zero valid 0-based half-open intervals: {bed_path}")
    df["START"] = df["START"].astype(np.int64)
    df["END"] = df["END"].astype(np.int64)

    merged_by_chr: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chrom, sub in df.groupby("CHR"):
        sub = sub.sort_values(["START", "END"], kind="mergesort")
        starts: list[int] = []
        ends: list[int] = []
        for s, e in zip(sub["START"].to_numpy(), sub["END"].to_numpy()):
            if not starts or int(s) > ends[-1]:
                starts.append(int(s))
                ends.append(int(e))
            elif int(e) > ends[-1]:
                ends[-1] = int(e)
        merged_by_chr[str(chrom)] = (np.asarray(starts, dtype=np.int64), np.asarray(ends, dtype=np.int64))
    return merged_by_chr


def annotate_bim_1based(bp_1based: np.ndarray, intervals: tuple[np.ndarray, np.ndarray] | None) -> np.ndarray:
    """Return 0/1 indicator for 1-based BIM BP against merged 0-based half-open [start, end) intervals."""
    out = np.zeros(len(bp_1based), dtype=np.int8)
    if intervals is None or len(intervals[0]) == 0 or len(bp_1based) == 0:
        return out
    starts, ends = intervals
    # Convert 1-based closed coordinate to 0-based coordinate before querying [start, end)
    x0 = bp_1based.astype(np.int64) - 1
    idx = np.searchsorted(starts, x0, side="right") - 1
    valid = idx >= 0
    hit_indices = np.where(valid)[0]
    in_interval = x0[hit_indices] < ends[idx[hit_indices]]
    out[hit_indices[in_interval]] = 1
    return out


def cmd_build_annot(args: argparse.Namespace) -> int:
    manifest = pd.read_csv(args.manifest, sep="\t")
    if not {"annotation_id", "bed_path"}.issubset(manifest.columns):
        print("[ERROR] Manifest TSV must contain columns: annotation_id, bed_path", file=sys.stderr)
        return 1

    args.outdir.mkdir(parents=True, exist_ok=True)
    records: list[dict[str, object]] = []

    for row in manifest.itertuples(index=False):
        annot_id = str(row.annotation_id).strip()
        bed_path = Path(str(row.bed_path))
        if not bed_path.is_file():
            print(f"[ERROR] BED file not found for {annot_id}: {bed_path}", file=sys.stderr)
            return 1

        bed_intervals = load_and_merge_bed(bed_path)
        annot_dir = args.outdir / annot_id
        annot_dir.mkdir(parents=True, exist_ok=True)

        total_hits = 0
        total_snps = 0
        for chrom in range(1, args.n_chr + 1):
            bim_path = Path(f"{args.bfile_prefix}{chrom}.bim")
            if not bim_path.is_file():
                print(f"[ERROR] Missing reference BIM: {bim_path}", file=sys.stderr)
                return 1
            bim = pd.read_csv(bim_path, sep=r"\s+", header=None, usecols=[0, 3], names=["CHR", "BP"])
            if bim["BP"].isna().any() or (bim["BP"] <= 0).any():
                print(f"[ERROR] Invalid 1-based BP positions in {bim_path}", file=sys.stderr)
                return 1
            hits = annotate_bim_1based(bim["BP"].to_numpy(dtype=np.int64), bed_intervals.get(str(chrom)))
            assert len(hits) == len(bim), "Row count mismatch between BIM and thin-annot output"

            out_gz = annot_dir / f"{annot_id}.{chrom}.annot.gz"
            with gzip.open(out_gz, "wt", encoding="utf-8") as fh:
                fh.write("ANNOT\n")
                fh.write("\n".join(map(str, hits.tolist())) + "\n")

            total_hits += int(hits.sum())
            total_snps += len(hits)

        records.append(
            {
                "annotation_id": annot_id,
                "bed_path": str(bed_path),
                "annot_dir": str(annot_dir),
                "annotated_snps": total_hits,
                "total_bim_snps": total_snps,
                "prop_snps": round(total_hits / max(1, total_snps), 6),
            }
        )
        print(f"[OK] Built {annot_id}: {total_hits}/{total_snps} SNPs ({total_hits / max(1, total_snps):.4%})")

    pd.DataFrame(records).to_csv(args.outdir / "custom_ldsc_annot_manifest.tsv", sep="\t", index=False)
    return 0


def cmd_summarize(args: argparse.Namespace) -> int:
    res_files = sorted(args.results_dir.rglob("*.results"))
    if not res_files:
        print(f"[ERROR] No *.results files found under {args.results_dir}", file=sys.stderr)
        return 1

    rows: list[dict[str, object]] = []
    for fp in res_files:
        try:
            df = pd.read_csv(fp, sep="\t")
        except Exception as exc:
            print(f"[WARN] Skipping unreadable {fp}: {exc}", file=sys.stderr)
            continue
        if "Category" not in df.columns:
            print(f"[ERROR] Missing 'Category' column in {fp}", file=sys.stderr)
            return 1
        # Strictly locate the exact requested custom category (default L2_1 for --ref-ld-chr baselineLD.,custom)
        sub = df[df["Category"].astype(str) == args.target_category].copy()
        if len(sub) != 1:
            print(
                f"[ERROR] Expected exactly 1 row with Category=='{args.target_category}' in {fp}, found {len(sub)}.",
                file=sys.stderr,
            )
            return 1
        target = sub.iloc[0]

        stem = fp.name[: -len(".results")]
        parts = stem.split("__")
        trait_id = parts[0] if len(parts) >= 2 else stem
        annot_id = parts[1] if len(parts) >= 2 else fp.parent.name
        fit_mode = parts[2] if len(parts) >= 3 else "baseline"

        enr_p = pd.to_numeric(target.get("Enrichment_p", np.nan), errors="coerce")
        coef_z = pd.to_numeric(target.get("Coefficient_z-score", np.nan), errors="coerce")
        coef_p_one_sided = float(stats.norm.sf(coef_z)) if pd.notna(coef_z) and math.isfinite(float(coef_z)) else math.nan
        coef_p_two_sided = (
            float(2.0 * stats.norm.sf(abs(float(coef_z))))
            if pd.notna(coef_z) and math.isfinite(float(coef_z))
            else math.nan
        )

        rows.append(
            {
                "trait_id": trait_id,
                "annotation_id": annot_id,
                "fit_mode": fit_mode,
                "Category": str(target["Category"]),
                "Prop_SNPs": float(pd.to_numeric(target.get("Prop._SNPs", np.nan), errors="coerce")),
                "Prop_h2": float(pd.to_numeric(target.get("Prop._h2", np.nan), errors="coerce")),
                "Prop_h2_se": float(pd.to_numeric(target.get("Prop._h2_std_error", np.nan), errors="coerce")),
                "Enrichment": float(pd.to_numeric(target.get("Enrichment", np.nan), errors="coerce")),
                "Enrichment_se": float(pd.to_numeric(target.get("Enrichment_std_error", np.nan), errors="coerce")),
                "Enrichment_p": float(enr_p) if pd.notna(enr_p) else math.nan,
                "Coefficient": float(pd.to_numeric(target.get("Coefficient", np.nan), errors="coerce")),
                "Coefficient_se": float(pd.to_numeric(target.get("Coefficient_std_error", np.nan), errors="coerce")),
                "Coefficient_z": float(coef_z) if pd.notna(coef_z) else math.nan,
                "Coefficient_p_onesided": coef_p_one_sided,
                "Coefficient_p_twosided": coef_p_two_sided,
                "source_file": fp.name,
            }
        )

    if not rows:
        print("[ERROR] No valid LDSC result rows extracted.", file=sys.stderr)
        return 1

    out_df = pd.DataFrame(rows)
    # Apply Benjamini-Hochberg FDR separately within each hypothesis family (fit_mode)
    for p_col, fdr_col in [
        ("Enrichment_p", "Enrichment_fdr_bh"),
        ("Coefficient_p_onesided", "Coefficient_onesided_fdr_bh"),
        ("Coefficient_p_twosided", "Coefficient_twosided_fdr_bh"),
    ]:
        out_df[fdr_col] = np.nan
        for mode_val, grp_idx in out_df.groupby("fit_mode").groups.items():
            sub_p = out_df.loc[grp_idx, p_col]
            valid_idx = sub_p.index[sub_p.notna() & np.isfinite(sub_p) & (sub_p >= 0.0) & (sub_p <= 1.0)]
            if len(valid_idx) > 0:
                _, qvals, _, _ = multipletests(out_df.loc[valid_idx, p_col].to_numpy(dtype=float), method="fdr_bh")
                out_df.loc[valid_idx, fdr_col] = qvals

    args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.output_tsv, sep="\t", index=False)
    print(f"[OK] Summarized {len(out_df)} LDSC runs with per-mode BH-FDR -> {args.output_tsv}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Build 0/1-based safe LDSC thin annotations and summarize S-LDSC results.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_build = sub.add_parser("build_annot", help="Build <id>.<chr>.annot.gz from 0-based BED + 1-based PLINK BIM")
    p_build.add_argument("--manifest", required=True, type=Path, help="TSV with columns: annotation_id, bed_path")
    p_build.add_argument("--bfile-prefix", required=True, help="Reference PLINK prefix up to chromosome number")
    p_build.add_argument("--outdir", required=True, type=Path, help="Output directory for per-annotation folders")
    p_build.add_argument("--n-chr", type=int, default=22, help="Number of autosomes (default: 22)")

    p_sum = sub.add_parser("summarize", help="Aggregate ldsc.py *.results with BH-FDR")
    p_sum.add_argument("--results-dir", required=True, type=Path, help="Directory containing *.results")
    p_sum.add_argument("--output-tsv", required=True, type=Path, help="Output summary TSV path")
    p_sum.add_argument(
        "--target-category",
        default="L2_1",
        help="Exact Category name in *.results for the custom annotation (default: L2_1)",
    )

    args = ap.parse_args()
    if args.cmd == "build_annot":
        return cmd_build_annot(args)
    return cmd_summarize(args)


if __name__ == "__main__":
    raise SystemExit(main())
