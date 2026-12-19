#!/usr/bin/env bash
# ==============================================================================
# 【脚本名称】02_imputation_glimpse2_and_beagle.sh
# 【功能定位】服务器端基因型填充标准入口（支持 GLIMPSE2 低深度分块填充 与 Beagle 目标 VCF 标准化+填充）
# 【原始来源】整理自 <project:ias-wgs>/scripts/imputation/{glimpse2,beagle}/
#
# 【关键参数】
#   MODE          : glimpse2_split | beagle_norm_impute
#   REF_FASTA     : 参考基因组 FASTA（Beagle 标准化必需，用于左对齐与多等位基因拆分）
#   PANEL_VCF     : 已定相参考面板 VCF（.vcf.gz，必须已建立 .tbi 或 .csi 索引）
#   TARGET_VCF    : 待填充目标样本 VCF（Beagle 模式必需）
#   GENETIC_MAP   : 遗传图谱文件（cM/Mb）
#   REGION_IN     : GLIMPSE2 输入缓冲区间（含 buffer，例如 chr1:1-5000000）
#   REGION_OUT    : GLIMPSE2 核心输出区间（不含 buffer，例如 chr1:500000-4500000）
#   OUT_PREFIX    : 输出文件前缀
#
# 【注意事项 / 踩坑提示】
#   1. GLIMPSE2 严格区分 input_region（含两端 buffer 防止边缘定相失真）与 output_region（最终保留核心区），切勿写反！
#   2. Beagle 填充前必须先用 bcftools norm 左对齐并拆分多等位基因位点，同时核对参考基因组版本一致（如均基于 ARS1 / ARS-UCD1.2）。
#   3. 填充后务必按 INFO/DR2 阈值（通常 DR2 >= 0.8 或 INFO >= 0.8）及 MAF 过滤，再送入下游 GWAS / eQTL。
# ==============================================================================

set -euo pipefail

MODE="${1:-}"
if [ -z "$MODE" ]; then
  echo "Usage:" >&2
  echo "  $0 glimpse2_split <PANEL_VCF> <GENETIC_MAP> <INPUT_REGION> <OUTPUT_REGION> <OUT_PREFIX>" >&2
  echo "  $0 beagle_norm_impute <REF_FASTA> <TARGET_VCF> <PANEL_VCF> <GENETIC_MAP> <OUT_PREFIX>" >&2
  exit 2
fi

case "$MODE" in
  glimpse2_split)
    if [ "$#" -ne 6 ]; then
      echo "ERROR: glimpse2_split requires 5 arguments after mode." >&2
      exit 2
    fi
    PANEL_VCF="$2"
    GENETIC_MAP="$3"
    INPUT_REGION="$4"
    OUTPUT_REGION="$5"
    OUT_PREFIX="$6"
    GLIMPSE2_SPLIT="${GLIMPSE2_SPLIT:-GLIMPSE2_split_reference}"

    # Verify reference panel and tabix/csi index exist before splitting
    [ -s "$PANEL_VCF" ] || { echo "ERROR: missing panel VCF: $PANEL_VCF" >&2; exit 3; }
    if [ ! -s "${PANEL_VCF}.tbi" ] && [ ! -s "${PANEL_VCF}.csi" ]; then
      echo "ERROR: reference panel is not indexed: $PANEL_VCF" >&2
      exit 4
    fi
    mkdir -p "$(dirname "$OUT_PREFIX")"

    # input-region includes flanking buffer; output-region retains core variants only
    "$GLIMPSE2_SPLIT" \
      --reference "$PANEL_VCF" \
      --map "$GENETIC_MAP" \
      --input-region "$INPUT_REGION" \
      --output-region "$OUTPUT_REGION" \
      --output "$OUT_PREFIX"
    echo "[OK] GLIMPSE2 reference chunk written to ${OUT_PREFIX}*"
    ;;

  beagle_norm_impute)
    if [ "$#" -ne 6 ]; then
      echo "ERROR: beagle_norm_impute requires 5 arguments after mode." >&2
      exit 2
    fi
    REF_FASTA="$2"
    TARGET_VCF="$3"
    PANEL_VCF="$4"
    GENETIC_MAP="$5"
    OUT_PREFIX="$6"
    THREADS="${THREADS:-8}"
    JAVA_MEM_GB="${JAVA_MEM_GB:-24}"
    BEAGLE_JAR="${BEAGLE_JAR:?ERROR: export BEAGLE_JAR=/path/to/beagle.jar}"

    mkdir -p "$(dirname "$OUT_PREFIX")"
    NORM_VCF="${OUT_PREFIX}.norm.vcf.gz"

    # Left-align indels and split multiallelic records against the reference genome
    bcftools norm -m -any -f "$REF_FASTA" -Oz -o "$NORM_VCF" "$TARGET_VCF"
    bcftools index -t "$NORM_VCF"

    # Run Beagle imputation with explicit thread and memory bounds
    java -Xmx"${JAVA_MEM_GB}g" -jar "$BEAGLE_JAR" \
      gt="$NORM_VCF" \
      ref="$PANEL_VCF" \
      map="$GENETIC_MAP" \
      nthreads="$THREADS" \
      out="${OUT_PREFIX}.imputed"

    bcftools index -t "${OUT_PREFIX}.imputed.vcf.gz"
    echo "[OK] Beagle imputed VCF written to ${OUT_PREFIX}.imputed.vcf.gz"
    ;;

  *)
    echo "ERROR: Unknown mode '$MODE'. Use glimpse2_split or beagle_norm_impute." >&2
    exit 2
    ;;
esac
