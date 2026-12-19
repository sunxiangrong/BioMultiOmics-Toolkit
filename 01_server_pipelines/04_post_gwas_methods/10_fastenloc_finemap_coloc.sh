#!/usr/bin/env bash
# ==============================================================================
# 模块名称：fastENLOC 精细定位整合共定位流程（SuSiE 注释转换 + fastENLOC 主运行）
# 适用场景：
#   结合分子 QTL 精细定位结果（SuSiE）与 GWAS 精细定位/Z-score 结果，通过
#   fastENLOC 进行富集估计与基因/位点级共定位（RCP / GRCP），适用于多组织、
#   多性状批量共定位分析（如 SheepGTEx × 复杂性状 GWAS）。
#
# 核心流程：
#   Step 1 (可选): 将 PLINK .bim 转换为简易 VCF，调用 susie2enloc 将 SuSiE
#                  输出转为 fastENLOC 所需的 *.susie.annotation.vcf.gz；
#   Step 2       : 按染色体遍历 GWAS PIP (*.pip.txt.gz, -go 模式) 或 Z-score
#                  (*.zscore.txt.gz, -gwas 模式) 文件，计算有效 total_variants，
#                  调用 fastENLOC 输出 *.enloc.sig.out / *.enloc.gene.out；
#   Step 3       : 配合同目录 10b_fastenloc_bayesian_fdr.py 做全基因组合并与
#                  Bayesian FDR / GRCP 筛选。
#
# 关键环境变量与参数说明：
#   - FASTENLOC_BIN   : fastENLOC 可执行文件路径（默认查找 PATH 中的 fastenloc）
#   - SUSIE2ENLOC_BIN : susie2enloc 工具路径（仅 Step 1 需要）
#   - INPUT_MODE      : GWAS 输入模式，可选 "go"（PIP 文件，默认）或 "gwas"（Z-score）
#   - SHRINKAGE_S     : 富集先验收缩参数 -s（默认 0.1，与下游合并链一致；历史对照曾用 1）
#   - THREADS         : 单任务线程数（默认 2）
#
# 注意事项 / 常见坑点：
#   1. 坐标与 SNP ID：eQTL 注释 VCF 与 GWAS PIP/Z-score 的变异 ID 必须完全一致
#      （推荐统一为 chr_pos_ref_alt 或统一 rsID），否则交集为 0。
#   2. total_variants：请勿对 GWAS 输入预先做过严的 P 值截断（如 p < 0.01），
#      否则会低估背景变异总数并扭曲 fastENLOC 富集先验估计。
#   3. 1-based 闭区间：VCF 与 PLINK .bim 第 4 列均为 1-based 物理坐标。
#
# 调用示例：
#   # 运行 fastENLOC 共定位（-go PIP 模式）
#   SHRINKAGE_S=0.1 THREADS=4 bash 10_fastenloc_finemap_coloc.sh \
#     run TissueA.susie.annotation.vcf.gz TissueA ./gwas_pip/Trait1 Trait1 ./out_fastenloc
#
#   # 仅执行 Step 1：SuSiE -> fastENLOC eQTL 注释 VCF
#   bash 10_fastenloc_finemap_coloc.sh \
#     prep_eqtl TissueA ./susie_dir/TissueA ./geno/TissueA.bim ./out_eqtl_annot
# ==============================================================================
set -euo pipefail

FASTENLOC_BIN="${FASTENLOC_BIN:-fastenloc}"
SUSIE2ENLOC_BIN="${SUSIE2ENLOC_BIN:-susie2enloc}"
INPUT_MODE="${INPUT_MODE:-go}"       # "go" for *.pip.txt.gz, "gwas" for *.zscore.txt.gz
SHRINKAGE_S="${SHRINKAGE_S:-0.1}"
THREADS="${THREADS:-2}"

if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
  echo "[ERROR] THREADS must be a positive integer, got '$THREADS'" >&2
  exit 1
fi
if ! awk -v s="$SHRINKAGE_S" 'BEGIN { exit !(s + 0 > 0) }'; then
  echo "[ERROR] SHRINKAGE_S must be a positive number, got '$SHRINKAGE_S'" >&2
  exit 1
fi

usage() {
  cat >&2 <<EOF
Usage:
  $0 prep_eqtl <tissue> <susie_rst_dir> <plink_bim> <out_dir>
  $0 run       <eqtl_annot_vcf_gz> <tissue> <gwas_trait_dir> <trait> <out_dir>
EOF
  exit 1
}

mode="${1:-}"
[[ -n "$mode" ]] || usage
shift

if [[ "$mode" == "prep_eqtl" ]]; then
  [[ $# -eq 4 ]] || usage
  tissue="$1"
  susie_rst_dir="$2"
  bim_file="$3"
  out_dir="$4"

  [[ -d "$susie_rst_dir" ]] || { echo "[ERROR] SuSiE directory not found: $susie_rst_dir" >&2; exit 1; }
  [[ -f "$bim_file" ]] || { echo "[ERROR] PLINK .bim not found: $bim_file" >&2; exit 1; }
  mkdir -p "$out_dir"

  # Build temporary 5-column VCF skeleton (CHR, POS[1-based], ID, A1, A2) accepted by fastENLOC 3.1 susie2enloc
  tmp_vcf_gz="$(mktemp "${out_dir}/${tissue}.tmp_bim.XXXXXX.vcf.gz")"
  trap 'rm -f "$tmp_vcf_gz"' EXIT

  awk 'BEGIN {OFS="\t"} {
    if (NF < 6 || $4 !~ /^[0-9]+$/ || $5 == "" || $6 == "") {
      printf("[ERROR] Malformed PLINK .bim line %d\n", NR) > "/dev/stderr";
      exit 1;
    }
    print $1, $4, $2, $5, $6
  }' "$bim_file" | gzip -c > "$tmp_vcf_gz"

  out_annot="${out_dir}/${tissue}.susie.annotation.vcf.gz"
  "$SUSIE2ENLOC_BIN" \
    -dir "$susie_rst_dir" \
    -vcf "$tmp_vcf_gz" \
    -tissue "$tissue" \
    | gzip -c > "$out_annot"

  [[ -s "$out_annot" ]] || { echo "[ERROR] Empty SuSiE annotation output: $out_annot" >&2; exit 2; }
  echo "[OK] SuSiE annotation written -> $out_annot"
  exit 0
fi

if [[ "$mode" == "run" ]]; then
  [[ $# -eq 5 ]] || usage
  eqtl_file="$1"
  tissue="$2"
  trait_dir="$3"
  trait="$4"
  out_dir="$5"

  [[ -f "$eqtl_file" ]] || { echo "[ERROR] eQTL annotation not found: $eqtl_file" >&2; exit 1; }
  [[ -d "$trait_dir" ]] || { echo "[ERROR] GWAS trait dir not found: $trait_dir" >&2; exit 1; }

  if [[ "$INPUT_MODE" == "go" ]]; then
    suffix=".pip.txt.gz"
    gwas_flag="-go"
  elif [[ "$INPUT_MODE" == "gwas" ]]; then
    suffix=".zscore.txt.gz"
    gwas_flag="-gwas"
  else
    echo "[ERROR] Unsupported INPUT_MODE='$INPUT_MODE' (expected 'go' or 'gwas')." >&2
    exit 1
  fi

  result_path="${out_dir}/${tissue}/${trait}"
  mkdir -p "$result_path"

  shopt -s nullglob
  gwas_files=("${trait_dir}"/chr*"${suffix}")
  shopt -u nullglob

  if [[ ${#gwas_files[@]} -eq 0 ]]; then
    echo "[ERROR] No chr*${suffix} files found in ${trait_dir}" >&2
    exit 1
  fi

  completed=0
  for gwas_file in "${gwas_files[@]}"; do
    chr_name="$(basename "$gwas_file" "$suffix")"
    # Count unique variants in the per-chromosome GWAS file
    total_variants="$(gzip -dc "$gwas_file" | cut -f1 | sort -u | wc -l | awk '{print $1}')"
    if [[ "$total_variants" -eq 0 ]]; then
      echo "[WARN] Skipping empty GWAS file: $gwas_file" >&2
      continue
    fi

    prefix="${result_path}/Coloc_${tissue}_${trait}_${chr_name}"
    echo "[INFO] Running fastENLOC: tissue=${tissue} trait=${trait} chr=${chr_name} total_variants=${total_variants} s=${SHRINKAGE_S}"
    "$FASTENLOC_BIN" \
      -eqtl "$eqtl_file" \
      "$gwas_flag" "$gwas_file" \
      -total_variants "$total_variants" \
      -t "$tissue" \
      -thread "$THREADS" \
      -prefix "$prefix" \
      -s "$SHRINKAGE_S"
    completed=$((completed + 1))
  done

  if [[ "$completed" -eq 0 ]]; then
    echo "[ERROR] No chromosomes succeeded for ${tissue} x ${trait}" >&2
    exit 2
  fi
  echo "[OK] fastENLOC finished (${completed} chromosomes) -> ${result_path}"
  exit 0
fi

usage
