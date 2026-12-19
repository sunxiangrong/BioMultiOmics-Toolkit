#!/usr/bin/env bash
# ==============================================================================
# 【脚本名称】01_gcta_fastgwa_parallel_driver.sh
# 【功能定位】服务器端资源门控（CPU 负载 + 可用内存保护）并行 GCTA fastGWA 混合线性模型 GWAS 驱动模板
# 【原始来源】整理自 <project:ucd-attila>/analysis/run_hf_gcta_parallel.sh
#
# 【关键参数（通过环境变量配置，适配羊/牛/人不同物种）】
#   WORK_ROOT         : 本次 GWAS 工作根目录（包含 inputs/ 与 grm/）
#   BFILE_PRUNED      : LD 剪枝后的 PLINK 前缀（用于拟合 null model）
#   GRM_SPARSE        : GCTA 稀疏 GRM 前缀（*.grm.sp 与 *.grm.id）
#   PHENO_FILE        : 表型文件（FID IID PHENO，无表头）
#   AUTOSOME_NUM      : 常染色体对数（绵羊 26 / 山羊 29 / 牛 29 / 人 22，默认 26）
#   MODELS            : 空格分隔的协变量模型名列表（每个模型对应 inputs/<model>.qcovar.tsv）
#   MAX_LOAD          : 系统 1 分钟 load 上限（超过则自动休眠等待，防止压垮共享服务器）
#   MIN_AVAIL_KIB     : 最低保留可用内存 KiB（默认 100 GiB = 104857600）
#   MODEL_THREADS     : 单模型拟合线程数（默认 4）
#   MAX_MODEL_JOBS    : 最大并发模型任务数（默认 4）
#
# 【注意事项 / 踩坑提示】
#   1. 物种染色体数切勿漏改：绵羊必须设 AUTOSOME_NUM=26，牛/山羊设 29，否则 GCTA 会报错或丢弃高编号染色体。
#   2. BLAS 线程风暴防御：显式锁定 OPENBLAS/OMP/MKL_NUM_THREADS=1，只由 GCTA --thread-num 控制并行。
#   3. 文件锁防重入：使用 flock 防止同一目录重复拉起多个驱动实例。
# ==============================================================================

set -euo pipefail

: "${WORK_ROOT:?ERROR: export WORK_ROOT=/path/to/gwas_work}"
: "${BFILE_PRUNED:?ERROR: export BFILE_PRUNED=/path/to/ld_pruned_bfile}"
: "${GRM_SPARSE:?ERROR: export GRM_SPARSE=/path/to/sparse_grm_prefix}"
: "${PHENO_FILE:?ERROR: export PHENO_FILE=/path/to/pheno.tsv}"

GCTA_BIN="${GCTA_BIN:-gcta64}"
AUTOSOME_NUM="${AUTOSOME_NUM:-26}"
MODELS_STR="${MODELS:-pc5 pc10}"
MAX_LOAD="${MAX_LOAD:-64}"
MIN_AVAIL_KIB="${MIN_AVAIL_KIB:-104857600}"
MODEL_THREADS="${MODEL_THREADS:-4}"
MAX_MODEL_JOBS="${MAX_MODEL_JOBS:-4}"

# Prevent nested BLAS oversubscription across concurrent GCTA processes
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

OUT="$WORK_ROOT/gcta"
mkdir -p "$OUT"/{models,results,logs}
LOG="$OUT/logs/driver.log"

# Acquire non-blocking lock to prevent duplicate driver execution
exec 9>"$OUT/.gcta_driver.lock"
flock -n 9 || { echo "$(date -Is) ERROR: another GCTA driver holds the lock" >&2; exit 2; }

wait_for_capacity() {
  local load available
  while :; do
    load=$(awk '{print $1}' /proc/loadavg)
    available=$(awk '/MemAvailable:/ {print $2}' /proc/meminfo)
    if awk -v l="$load" -v m="$available" -v max="$MAX_LOAD" -v min="$MIN_AVAIL_KIB" \
      'BEGIN { exit !(l < max && m > min) }'; then
      return 0
    fi
    echo "$(date -Is) WAIT_RESOURCE load=$load available_kib=$available" >> "$LOG"
    sleep 60
  done
}

# Verify shared sparse GRM outputs exist before launching model fits
if [[ ! -s "${GRM_SPARSE}.grm.sp" || ! -s "${GRM_SPARSE}.grm.id" ]]; then
  echo "ERROR: Sparse GRM files missing at ${GRM_SPARSE}.grm.{sp,id}" >&2
  exit 3
fi

run_null_model() {
  local model="$1"
  local prefix="$OUT/models/${model}_model"
  local qcovar="$WORK_ROOT/inputs/${model}.qcovar.tsv"

  # Skip completed null model fits cleanly on resume
  if [[ -s "${prefix}.fastGWA.mdl.id" && -s "${prefix}.fastGWA.mdl.bin" ]]; then
    echo "$(date -Is) MODEL_SKIP model=$model" >> "$LOG"
    return 0
  fi

  [[ -s "$qcovar" ]] || { echo "ERROR: missing covariate file $qcovar" >&2; exit 4; }
  wait_for_capacity
  echo "$(date -Is) MODEL_START model=$model autosome=$AUTOSOME_NUM" >> "$LOG"

  "$GCTA_BIN" \
    --bfile "$BFILE_PRUNED" \
    --autosome-num "$AUTOSOME_NUM" \
    --grm-sparse "$GRM_SPARSE" \
    --fastGWA-mlm \
    --model-only \
    --pheno "$PHENO_FILE" \
    --qcovar "$qcovar" \
    --thread-num "$MODEL_THREADS" \
    --out "$prefix" \
    > "$OUT/logs/${model}_model.stdout" 2>&1

  echo "$(date -Is) MODEL_DONE model=$model" >> "$LOG"
}

read -r -a MODELS_ARR <<< "$MODELS_STR"
pids=()
running=0
for model in "${MODELS_ARR[@]}"; do
  while (( running >= MAX_MODEL_JOBS )); do
    wait -n
    running=$((running - 1))
  done
  run_null_model "$model" &
  pids+=("$!")
  running=$((running + 1))
done

# Explicitly verify exit status of every launched background worker
failed=0
for pid in "${pids[@]}"; do
  if ! wait "$pid"; then
    failed=$((failed + 1))
  fi
done

if (( failed > 0 )); then
  echo "$(date -Is) ERROR: ${failed} GCTA null model job(s) failed; inspect logs in $OUT/logs/" >&2
  exit 5
fi

echo "$(date -Is) ALL_NULL_MODELS_COMPLETE" >> "$LOG"
