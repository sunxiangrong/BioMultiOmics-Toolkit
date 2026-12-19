#!/usr/bin/env bash
# ==============================================================================
# 【脚本名称】04_ldak_sumher_matched_heritability.sh
# 【功能定位】使用 LDAK 6.1 (--sum-hers) 分别估计目标 molQTL SNP 集与匹配背景 SNP 集的 GWAS 遗传力（h²）
# 【方法参考】整理自 SheepGTEx LDAK 6.1 匹配对照遗传力对比流程
#
# 【关键参数（命令行传入）】
#   1. SUMMARY_FILE   : GWAS 汇总统计（LDAK SumHer 格式：Predictor, A1, A2, n, Z）
#   2. TAGGING_FILE   : 对应物种参考面板预计算的 LDAK tagging 文件（*.tagging）
#   3. TARGET_SNPS    : 目标 QTL SNP 列表（由 04b_match_qtl_background_snps.py 生成）
#   4. MATCHED_SNPS   : 匹配背景 SNP 列表（与目标集等规模、零重叠）
#   5. OUT_PREFIX     : 输出前缀（生成 <prefix>_qtl.hers 与 <prefix>_matched.hers）
#
# 【注意事项 / 踩坑提示】
#   1. 参数约定：默认沿用 --cutoff 0.01 --check-sums NO；运行前必须确保 SUMMARY_FILE、TAGGING_FILE 与 SNP 列表使用同一参考基因组和变异 ID 格式。
#   2. 结果解读红线：两次独立 --sum-hers 拟合的 h² 比较属于配对对照分析，记录实际参与的 SNP 数（.overlap/.hers），不可宣称为联合分区遗传力富集模型。
# ==============================================================================

set -euo pipefail

if [ "$#" -ne 5 ]; then
  echo "Usage: $0 <SUMMARY_FILE> <TAGGING_FILE> <TARGET_SNPS> <MATCHED_SNPS> <OUT_PREFIX>" >&2
  exit 2
fi

SUMMARY_FILE="$1"
TAGGING_FILE="$2"
TARGET_SNPS="$3"
MATCHED_SNPS="$4"
OUT_PREFIX="$5"

LDAK_BIN="${LDAK_BIN:-ldak6.1.linux}"
CUTOFF="${CUTOFF:-0.01}"

for f in "$SUMMARY_FILE" "$TAGGING_FILE" "$TARGET_SNPS" "$MATCHED_SNPS"; do
  [ -s "$f" ] || { echo "ERROR: Missing or empty input file: $f" >&2; exit 3; }
done

mkdir -p "$(dirname "$OUT_PREFIX")"

# Step 1: Estimate SNP heritability on target molQTL SNP subset
"$LDAK_BIN" \
  --sum-hers "${OUT_PREFIX}_qtl" \
  --summary "$SUMMARY_FILE" \
  --tagfile "$TAGGING_FILE" \
  --extract "$TARGET_SNPS" \
  --cutoff "$CUTOFF" \
  --check-sums NO

# Step 2: Estimate SNP heritability on MAF/LD-matched background SNP subset
"$LDAK_BIN" \
  --sum-hers "${OUT_PREFIX}_matched" \
  --summary "$SUMMARY_FILE" \
  --tagfile "$TAGGING_FILE" \
  --extract "$MATCHED_SNPS" \
  --cutoff "$CUTOFF" \
  --check-sums NO

echo "[OK] LDAK SumHer completed: ${OUT_PREFIX}_qtl.hers & ${OUT_PREFIX}_matched.hers"
