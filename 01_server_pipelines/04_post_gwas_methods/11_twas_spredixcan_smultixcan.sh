#!/usr/bin/env bash
# ==============================================================================
# 模块名称：多组织 / 多分子表型 TWAS 批量驱动脚本（S-PrediXcan + S-MultiXcan）
# 适用场景：
#   基于 MetaXcan (S-PrediXcan / S-MultiXcan) 将 GWAS 汇总统计量与多组织、多类型
#   分子 QTL 预测权重库（如 eQTL / sQTL / isoQTL / 3'aQTL 等）整合，分别输出：
#     1) 单组织 TWAS 关联结果（S-PrediXcan）；
#     2) 跨组织联合检验结果（S-MultiXcan，基于跨组织协方差矩阵与条件数截断）。
#
# 关键环境变量与参数说明：
#   - METAXCAN_PYTHON         : MetaXcan 专用 Python 解释器（默认 python3）
#   - SPREDIXCAN_SCRIPT       : SPrediXcan.py 路径（必填，或通过环境变量传入）
#   - SMULTIXCAN_SCRIPT       : SMulTiXcan.py 路径（运行 smultixcan 模式时必填）
#   - MODEL_TREE_DIR          : 权重库根目录，目录结构约定为：
#                               <MODEL_TREE_DIR>/<qtl_type>/<tissue>/dbs/<MODEL_DB_NAME>
#                               <MODEL_TREE_DIR>/<qtl_type>/<tissue>/dbs/<MODEL_COV_NAME>
#   - SMULTIXCAN_COV_DIR      : 跨组织 SNP 协方差目录，文件命名 <qtl_type>.smultixcan_covariances.txt.gz
#   - QTL_TYPES               : 空格分隔的 QTL 类型列表（默认 "eQTL"）
#   - CONDITION_NUMBER_CUTOFF : S-MultiXcan PCA 条件数阈值（默认 30，与官方推荐一致）
#   - GWAS 列名映射           : SNP_COL(SNP), A1_COL(A1), A2_COL(A2), BETA_COL(b), PVAL_COL(p)
#
# 注意事项 / 常见坑点：
#   1. 非 rsID 变异：动物基因组（如绵羊、牛）常用 chr_pos_ref_alt 格式，脚本默认
#      开启 --keep_non_rsid，避免被 MetaXcan 当作非法 rsID 静默丢弃。
#   2. 等位基因方向：A1 必须为效应等位基因（effect allele），与权重库 varID 定义一致。
#   3. 多重检验校正：脚本产出的是单组织/跨组织名义 P 值，下游汇总时请务必按
#      (组织 × 基因) 或 Bonferroni / Benjamini-Hochberg FDR 执行多重检验校正。
#
# 调用示例：
#   # Step 1: 单组织 S-PrediXcan
#   QTL_TYPES="eQTL sQTL" MODEL_TREE_DIR=./models \
#   SPREDIXCAN_SCRIPT=./MetaXcan/software/SPrediXcan.py \
#   bash 11_twas_spredixcan_smultixcan.sh spredixcan Trait1 ./gwas/Trait1.txt ./tissues.tsv ./out_twas
#
#   # Step 2: 跨组织 S-MultiXcan
#   QTL_TYPES="eQTL sQTL" MODEL_TREE_DIR=./models SMULTIXCAN_COV_DIR=./covs \
#   SMULTIXCAN_SCRIPT=./MetaXcan/software/SMulTiXcan.py \
#   bash 11_twas_spredixcan_smultixcan.sh smultixcan Trait1 ./gwas/Trait1.txt ./out_twas
# ==============================================================================
set -euo pipefail

METAXCAN_PYTHON="${METAXCAN_PYTHON:-python3}"
SPREDIXCAN_SCRIPT="${SPREDIXCAN_SCRIPT:-}"
SMULTIXCAN_SCRIPT="${SMULTIXCAN_SCRIPT:-}"
MODEL_TREE_DIR="${MODEL_TREE_DIR:-}"
SMULTIXCAN_COV_DIR="${SMULTIXCAN_COV_DIR:-}"
MODEL_DB_NAME="${MODEL_DB_NAME:-models_filtered_signif.db}"
MODEL_COV_NAME="${MODEL_COV_NAME:-Model_training_covariances.txt.gz}"
QTL_TYPES="${QTL_TYPES:-eQTL}"
CONDITION_NUMBER_CUTOFF="${CONDITION_NUMBER_CUTOFF:-30}"

# GWAS column mapping defaults (GCTA/METAL-like schema)
SNP_COL="${SNP_COL:-SNP}"
A1_COL="${A1_COL:-A1}"
A2_COL="${A2_COL:-A2}"
BETA_COL="${BETA_COL:-b}"
PVAL_COL="${PVAL_COL:-p}"

usage() {
  cat >&2 <<EOF
Usage:
  $0 spredixcan <trait> <gwas_file> <tissue_list_tsv> <out_root>
  $0 smultixcan <trait> <gwas_file> <out_root>
EOF
  exit 1
}

mode="${1:-}"
[[ -n "$mode" ]] || usage
shift

read -r -a qtl_arr <<< "$QTL_TYPES"

validate_gwas_header() {
  local gfile="$1"
  local hdr
  if [[ "$gfile" == *.gz ]]; then
    hdr="$(gzip -dc "$gfile" | head -n 1)"
  else
    hdr="$(head -n 1 "$gfile")"
  fi
  for req_c in "$SNP_COL" "$A1_COL" "$A2_COL" "$BETA_COL" "$PVAL_COL"; do
    if ! awk -v h="$hdr" -v c="$req_c" 'BEGIN {
      n = split(h, a, /[ \t\r]+/);
      found = 0;
      for (i = 1; i <= n; i++) if (a[i] == c) found = 1;
      exit !found
    }'; then
      echo "[ERROR] Required GWAS column '$req_c' not found in header of $gfile" >&2
      exit 1
    fi
  done
}

if [[ "$mode" == "spredixcan" ]]; then
  [[ $# -eq 4 ]] || usage
  trait="$1"
  gwas_file="$2"
  tissue_list="$3"
  out_root="$4"

  [[ -f "$gwas_file" ]] || { echo "[ERROR] GWAS file not found: $gwas_file" >&2; exit 1; }
  [[ -f "$tissue_list" ]] || { echo "[ERROR] Tissue list not found: $tissue_list" >&2; exit 1; }
  [[ -n "$SPREDIXCAN_SCRIPT" && -f "$SPREDIXCAN_SCRIPT" ]] || { echo "[ERROR] Set SPREDIXCAN_SCRIPT to valid SPrediXcan.py" >&2; exit 1; }
  [[ -n "$MODEL_TREE_DIR" && -d "$MODEL_TREE_DIR" ]] || { echo "[ERROR] Set MODEL_TREE_DIR to valid model directory" >&2; exit 1; }
  validate_gwas_header "$gwas_file"

  spred_out="${out_root}/01_spredixcan/${trait}"
  mkdir -p "$spred_out"
  produced=0
  skipped=0

  while IFS=$'\t' read -r tissue _rest; do
    [[ -z "$tissue" || "$tissue" == "Tissue" || "$tissue" == \#* ]] && continue
    for qtl_type in "${qtl_arr[@]}"; do
      model_db="${MODEL_TREE_DIR}/${qtl_type}/${tissue}/dbs/${MODEL_DB_NAME}"
      cov_file="${MODEL_TREE_DIR}/${qtl_type}/${tissue}/dbs/${MODEL_COV_NAME}"
      if [[ ! -f "$model_db" || ! -f "$cov_file" ]]; then
        skipped=$((skipped + 1))
        continue
      fi

      out_csv="${spred_out}/${qtl_type}.${trait}.${tissue}.csv"
      if "$METAXCAN_PYTHON" "$SPREDIXCAN_SCRIPT" \
        --model_db_path "$model_db" \
        --covariance "$cov_file" \
        --gwas_file "$gwas_file" \
        --snp_column "$SNP_COL" \
        --effect_allele_column "$A1_COL" \
        --non_effect_allele_column "$A2_COL" \
        --beta_column "$BETA_COL" \
        --pvalue_column "$PVAL_COL" \
        --keep_non_rsid \
        --overwrite \
        --output_file "$out_csv"; then
        produced=$((produced + 1))
      else
        echo "[WARN] S-PrediXcan failed: trait=${trait} qtl=${qtl_type} tissue=${tissue}" >&2
      fi
    done
  done < "$tissue_list"

  if [[ "$produced" -eq 0 ]]; then
    echo "[ERROR] No S-PrediXcan outputs produced for trait ${trait} (skipped_missing_models=${skipped})" >&2
    exit 2
  fi
  echo "[OK] S-PrediXcan finished (${produced} tissue-QTL runs, skipped_missing_models=${skipped}) -> ${spred_out}"
  exit 0
fi

if [[ "$mode" == "smultixcan" ]]; then
  [[ $# -eq 3 ]] || usage
  trait="$1"
  gwas_file="$2"
  out_root="$3"

  [[ -f "$gwas_file" ]] || { echo "[ERROR] GWAS file not found: $gwas_file" >&2; exit 1; }
  [[ -n "$SMULTIXCAN_SCRIPT" && -f "$SMULTIXCAN_SCRIPT" ]] || { echo "[ERROR] Set SMULTIXCAN_SCRIPT to valid SMulTiXcan.py" >&2; exit 1; }
  [[ -n "$MODEL_TREE_DIR" && -d "$MODEL_TREE_DIR" ]] || { echo "[ERROR] Set MODEL_TREE_DIR to valid model directory" >&2; exit 1; }
  [[ -n "$SMULTIXCAN_COV_DIR" && -d "$SMULTIXCAN_COV_DIR" ]] || { echo "[ERROR] Set SMULTIXCAN_COV_DIR to valid covariance directory" >&2; exit 1; }
  validate_gwas_header "$gwas_file"

  spred_out="${out_root}/01_spredixcan/${trait}"
  smulti_out="${out_root}/02_smultixcan/${trait}"
  [[ -d "$spred_out" ]] || { echo "[ERROR] Missing S-PrediXcan directory: $spred_out" >&2; exit 1; }
  mkdir -p "$smulti_out"

  produced=0
  for qtl_type in "${qtl_arr[@]}"; do
    cov_file="${SMULTIXCAN_COV_DIR}/${qtl_type}.smultixcan_covariances.txt.gz"
    if [[ ! -f "$cov_file" ]]; then
      echo "[WARN] Missing S-MultiXcan covariance for ${qtl_type}: ${cov_file}" >&2
      continue
    fi
    out_tsv="${smulti_out}/${qtl_type}.${trait}.smultixcan.tsv"
    if "$METAXCAN_PYTHON" "$SMULTIXCAN_SCRIPT" \
      --models_folder "${MODEL_TREE_DIR}/${qtl_type}" \
      --models_name_pattern "(.+)/dbs/${MODEL_DB_NAME}$" \
      --snp_covariance "$cov_file" \
      --metaxcan_folder "$spred_out" \
      --metaxcan_filter "${qtl_type}\.${trait}\.(.+)\.csv$" \
      --metaxcan_file_name_parse_pattern "${qtl_type}\.${trait}\.(.+)\.csv$" \
      --gwas_file "$gwas_file" \
      --snp_column "$SNP_COL" \
      --effect_allele_column "$A1_COL" \
      --non_effect_allele_column "$A2_COL" \
      --beta_column "$BETA_COL" \
      --pvalue_column "$PVAL_COL" \
      --cutoff_condition_number "$CONDITION_NUMBER_CUTOFF" \
      --keep_non_rsid \
      --output "$out_tsv"; then
      produced=$((produced + 1))
    else
      echo "[WARN] S-MultiXcan failed: trait=${trait} qtl=${qtl_type}" >&2
    fi
  done

  if [[ "$produced" -eq 0 ]]; then
    echo "[ERROR] No S-MultiXcan outputs produced for trait ${trait}" >&2
    exit 2
  fi
  echo "[OK] S-MultiXcan finished (${produced} QTL types) -> ${smulti_out}"
  exit 0
fi

usage
