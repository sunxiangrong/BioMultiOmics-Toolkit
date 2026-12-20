#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

BED_DIR="${BED_DIR:-${PROJECT_ROOT}/data/external/sheep_tsr_e5}"
BED_PATTERN="${BED_PATTERN:-TSR_*_E5_id.bed}"
CHAIN_FILE="${CHAIN_FILE:-${PROJECT_ROOT}/data/external/sheep_to_human.over.chain.gz}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/results/liftover_hg38}"
MIN_MATCH="${MIN_MATCH:-0.1}"
LIFTOVER_BIN="${LIFTOVER_BIN:-liftOver}"

mkdir -p "${OUTPUT_DIR}"

shopt -s nullglob
beds=( "${BED_DIR}"/${BED_PATTERN} )
shopt -u nullglob

if [ "${#beds[@]}" -eq 0 ]; then
  echo "[ERROR] No BED files found in ${BED_DIR} matching ${BED_PATTERN}" >&2
  exit 1
fi

for bed in "${beds[@]}"; do
  base="$(basename "${bed}" .bed)"
  echo "[INFO] liftOver ${bed}"
  "${LIFTOVER_BIN}" -minMatch="${MIN_MATCH}" \
    "${bed}" \
    "${CHAIN_FILE}" \
    "${OUTPUT_DIR}/lifted_${base}.bed" \
    "${OUTPUT_DIR}/${base}_unlifted.bed"
done

echo "[INFO] Finished liftOver outputs in ${OUTPUT_DIR}"
