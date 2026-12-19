#!/usr/bin/env bash
# ==============================================================================
# 【脚本名称】06_ieqtl_dwls_and_omiga_driver.sh
# 【功能定位】细胞类型互作 ieQTL（OmiGA 基因型 × 去卷积细胞比例交互模型）标准服务器端驱动模板
# 【方法参考】整理自 SheepCA cell-type ieQTL 流程（DWLS 去卷积 → 样本/异常值对齐 → OmiGA 交互 QTL）
#
# 【关键参数（全部通过环境变量配置）】
#   GENO_PREFIX       : PLINK 基因型前缀（.bed/.bim/.fam）
#   PHENO_FILE        : 标准化组织表达矩阵（BED/TSV）
#   COVAR_FILE        : 协变量文件（PEER/PC/性别等）
#   INTERACTION_FILE  : 经样本对齐与异常值剔除（均值 ±3 SD）后的细胞比例文件（interaction.tsv）
#   INTERACTION_NAME  : 目标细胞类型名称（须与 INTERACTION_FILE 中列名一致）
#   OMIGA_BIN         : OmiGA 可执行文件路径（如 omiga）
#   CIS_WINDOW        : cis 窗口大小 bp（默认 1000000）
#   MAF_THRESHOLD     : 最小等位基因频率阈值（默认 0.05）
#   THREADS           : CPU 线程数（默认 8）
#   OUT_DIR           : 输出目录
#   PREFIX            : 输出文件前缀（默认 ieqtl_run）
#
# 【注意事项 / 踩坑提示】
#   1. 统计口径声明：本流程输出的是基于 bulk RNA-seq 去卷积细胞比例的交互 eQTL（ieQTL），不是 direct single-cell eQTL。
#   2. 必须使用双精度与交互项标准化：默认显式传入 --normalized-interaction 与 --force-double-precision。
#   3. 基因层多重检验：下游提取显著 ieGene 必须使用 OmiGA 输出的 gene-level `pval_g2_acat` 与 `qval_g2`，严禁用单变异 nominal `pval_g2` 替代。
# ==============================================================================

set -euo pipefail

: "${GENO_PREFIX:?ERROR: export GENO_PREFIX=/path/to/plink_prefix}"
: "${PHENO_FILE:?ERROR: export PHENO_FILE=/path/to/expression.bed.gz}"
: "${COVAR_FILE:?ERROR: export COVAR_FILE=/path/to/covariates.txt}"
: "${INTERACTION_FILE:?ERROR: export INTERACTION_FILE=/path/to/interaction.tsv}"
: "${INTERACTION_NAME:?ERROR: export INTERACTION_NAME=Macrophage}"
: "${OUT_DIR:?ERROR: export OUT_DIR=/path/to/ieqtl_output}"

OMIGA_BIN="${OMIGA_BIN:-omiga}"
CIS_WINDOW="${CIS_WINDOW:-1000000}"
MAF_THRESHOLD="${MAF_THRESHOLD:-0.05}"
THREADS="${THREADS:-8}"
PREFIX="${PREFIX:-ieqtl_run}"

for f in "${GENO_PREFIX}.bed" "${GENO_PREFIX}.bim" "${GENO_PREFIX}.fam" "$PHENO_FILE" "$COVAR_FILE" "$INTERACTION_FILE"; do
  [ -s "$f" ] || { echo "ERROR: Missing required input: $f" >&2; exit 3; }
done

mkdir -p "$OUT_DIR"

# Run OmiGA genotype x cell-fraction interaction cis-QTL mapping
"$OMIGA_BIN" \
  --mode cis_interaction \
  --genotype "$GENO_PREFIX" \
  --phenotype "$PHENO_FILE" \
  --covariates "$COVAR_FILE" \
  --interaction "$INTERACTION_FILE" \
  --interaction-name "$INTERACTION_NAME" \
  --cis-window "$CIS_WINDOW" \
  --maf-threshold "$MAF_THRESHOLD" \
  --normalized-interaction \
  --force-double-precision \
  --threads "$THREADS" \
  --prefix "$PREFIX" \
  --output-dir "$OUT_DIR"

echo "[OK] OmiGA ieQTL finished for ${INTERACTION_NAME} -> ${OUT_DIR}/${PREFIX}*"
