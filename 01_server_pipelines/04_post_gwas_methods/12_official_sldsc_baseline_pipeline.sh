#!/usr/bin/env bash
# ==============================================================================
# 模块名称：官方 Bulik LDSC 分层遗传力富集流水线（跨物种投影 / 自定义注释 + baselineLD v2.2）
# 适用场景：
#   将表观调控注释（如绵羊/牛活性增强子 E5 经 liftover 投影至人类 hg19 的 BED，或人类
#   本土 cCRE/TSR BED）对齐至 1000G Phase 3 EUR 参考面板，调用官方 ldsc.py 执行：
#     Step 1 (ldscore) : 分染色体计算 1 cM 窗口自定义 LD Score（--l2 --thin-annot）；
#     Step 2 (h2)      : 与官方 baselineLD v2.2（或 custom-only 对照）联合拟合分层 LDSC
#                        （--h2 --overlap-annot），估计边际遗传力富集度与条件回归系数 τ*。
#   配套同目录 12b_build_and_summarize_sldsc.py 完成 0-based BED -> 1-based BIM 无偏移
#   .annot.gz 构建与全批次 Enrichment / Coefficient_z-score + BH-FDR 汇总。
#
# 关键环境变量与参数说明：
#   - LDSC_PYTHON     : 官方 LDSC 虚拟环境 Python 路径（默认 python3）
#   - LDSC_SCRIPT     : 官方 ldsc.py 路径（必填）
#   - BFILE_CHR_PREFIX: 1000G Phase 3 PLINK 前缀（例如 .../1000G.EUR.QC.，后接染色体号）
#   - PRINT_SNPS_PREFIX: HapMap3 回归 SNP 前缀（例如 .../hm.，后接 <chr>.snp）
#   - BASELINE_PREFIX : baselineLD v2.2 前缀（例如 .../baselineLD.；custom_only 模式无需）
#   - WEIGHTS_PREFIX  : 回归权重前缀（例如 .../weights.hm3_noMHC.）
#   - FRQ_PREFIX      : 等位基因频率前缀（例如 .../1000G.EUR.QC.）
#   - LD_WIND_CM      : LD 窗口（默认 1 cM）
#   - N_CHR           : 常染色体数（默认 22 [人类 hg19]）
#
# 注意事项 / 常见坑点：
#   1. 区分两种统计检验口径（Finucane et al. 2015; Gazal et al. 2017）：
#      - Enrichment P：检验该注释覆盖的 SNP 是否比全基因组平均水平富集更多遗传力；
#      - Coefficient z-score (τ*)：在联合扣除 baselineLD v2.2 全部已知保守/调控背景后，
#        检验该注释是否仍提供**条件独立**的额外遗传力贡献。
#   2. 物种归属声明：若使用动物调控元件投影至人类基因组跑人类 Pan-UKB GWAS，结果解释的是
#      “进化保守调控区在人类复杂性状中的遗传力富集”，不可混淆为动物表型本身的直接遗传力。
# ==============================================================================
set -euo pipefail

LDSC_PYTHON="${LDSC_PYTHON:-python3}"
LDSC_SCRIPT="${LDSC_SCRIPT:-}"
BFILE_CHR_PREFIX="${BFILE_CHR_PREFIX:-}"
PRINT_SNPS_PREFIX="${PRINT_SNPS_PREFIX:-}"
BASELINE_PREFIX="${BASELINE_PREFIX:-}"
WEIGHTS_PREFIX="${WEIGHTS_PREFIX:-}"
FRQ_PREFIX="${FRQ_PREFIX:-}"
LD_WIND_CM="${LD_WIND_CM:-1}"
N_CHR="${N_CHR:-22}"

if ! [[ "$N_CHR" =~ ^[1-9][0-9]*$ ]]; then
  echo "[ERROR] N_CHR must be a positive integer, got '$N_CHR'" >&2
  exit 1
fi

usage() {
  cat >&2 <<EOF
Usage:
  $0 ldscore <annot_dir_with_id.chr.annot.gz> <annot_id> <out_dir>
  $0 h2      <sumstats_gz> <annot_ldscore_prefix> <trait_id> <annot_id> <out_dir> [mode:baseline|custom_only]
EOF
  exit 1
}

mode="${1:-}"
[[ -n "$mode" ]] || usage
shift

[[ -n "$LDSC_SCRIPT" && -f "$LDSC_SCRIPT" ]] || {
  echo "[ERROR] Set LDSC_SCRIPT to official ldsc.py path." >&2
  exit 1
}

if [[ "$mode" == "ldscore" ]]; then
  [[ $# -eq 3 ]] || usage
  annot_dir="$1"
  annot_id="$2"
  out_dir="$3"

  [[ -n "$BFILE_CHR_PREFIX" ]] || { echo "[ERROR] BFILE_CHR_PREFIX is required for ldscore mode." >&2; exit 1; }
  [[ -n "$PRINT_SNPS_PREFIX" ]] || { echo "[ERROR] PRINT_SNPS_PREFIX is required for ldscore mode." >&2; exit 1; }
  mkdir -p "$out_dir"

  for ((chr = 1; chr <= N_CHR; chr++)); do
    annot_file="${annot_dir}/${annot_id}.${chr}.annot.gz"
    bfile_chr="${BFILE_CHR_PREFIX}${chr}"
    hm_snps="${PRINT_SNPS_PREFIX}${chr}.snp"
    [[ -f "$annot_file" ]] || { echo "[ERROR] Missing annotation file: $annot_file" >&2; exit 1; }
    [[ -f "${bfile_chr}.bim" ]] || { echo "[ERROR] Missing reference BIM: ${bfile_chr}.bim" >&2; exit 1; }
    [[ -f "$hm_snps" ]] || { echo "[ERROR] Missing print-snps file: $hm_snps" >&2; exit 1; }

    out_prefix="${out_dir}/${annot_id}.${chr}"
    "$LDSC_PYTHON" "$LDSC_SCRIPT" \
      --l2 \
      --bfile "$bfile_chr" \
      --ld-wind-cm "$LD_WIND_CM" \
      --annot "$annot_file" \
      --thin-annot \
      --print-snps "$hm_snps" \
      --out "$out_prefix"
    [[ -s "${out_prefix}.l2.ldscore.gz" ]] || { echo "[ERROR] Missing LD score output: ${out_prefix}.l2.ldscore.gz" >&2; exit 2; }
  done
  echo "[OK] LD scores computed across ${N_CHR} chromosomes -> ${out_dir}/${annot_id}."
  exit 0
fi

if [[ "$mode" == "h2" ]]; then
  [[ $# -ge 5 && $# -le 6 ]] || usage
  sumstats="$1"
  annot_prefix="$2"
  trait_id="$3"
  annot_id="$4"
  out_dir="$5"
  fit_mode="${6:-baseline}"

  [[ -f "$sumstats" ]] || { echo "[ERROR] Sumstats file not found: $sumstats" >&2; exit 1; }
  [[ -n "$WEIGHTS_PREFIX" && -n "$FRQ_PREFIX" ]] || {
    echo "[ERROR] WEIGHTS_PREFIX and FRQ_PREFIX are required for h2 mode." >&2
    exit 1
  }
  mkdir -p "$out_dir"

  if [[ "$fit_mode" == "baseline" ]]; then
    [[ -n "$BASELINE_PREFIX" ]] || { echo "[ERROR] BASELINE_PREFIX is required when fit_mode=baseline." >&2; exit 1; }
    ref_ld_arg="${BASELINE_PREFIX},${annot_prefix}"
  elif [[ "$fit_mode" == "custom_only" ]]; then
    ref_ld_arg="${annot_prefix}"
  else
    echo "[ERROR] Unsupported fit_mode='$fit_mode' (expected 'baseline' or 'custom_only')." >&2
    exit 1
  fi

  out_prefix="${out_dir}/${trait_id}__${annot_id}__${fit_mode}"
  "$LDSC_PYTHON" "$LDSC_SCRIPT" \
    --h2 "$sumstats" \
    --ref-ld-chr "$ref_ld_arg" \
    --w-ld-chr "$WEIGHTS_PREFIX" \
    --frqfile-chr "$FRQ_PREFIX" \
    --overlap-annot \
    --print-coefficients \
    --out "$out_prefix"

  if [[ "$fit_mode" == "baseline" ]]; then
    [[ -s "${out_prefix}.results" ]] || {
      echo "[ERROR] LDSC baseline mode did not produce non-empty ${out_prefix}.results" >&2
      exit 2
    }
    grep -q "^L2_1[[:space:]]" "${out_prefix}.results" || {
      echo "[ERROR] Custom category L2_1 missing from ${out_prefix}.results" >&2
      exit 2
    }
  else
    [[ -s "${out_prefix}.log" ]] && grep -q "Total Observed scale h2:" "${out_prefix}.log" || {
      echo "[ERROR] LDSC custom_only mode failed to record h2 estimate in ${out_prefix}.log" >&2
      exit 2
    }
  fi
  echo "[OK] Stratified LDSC (${fit_mode}) completed -> ${out_prefix}"
  exit 0
fi

usage
