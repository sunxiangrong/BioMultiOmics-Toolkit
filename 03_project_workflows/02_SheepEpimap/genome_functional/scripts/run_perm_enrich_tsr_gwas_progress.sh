#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
PY_SCRIPT="${PY_SCRIPT:-${PROJECT_ROOT}/src/perm_enrich_tsr_gwas_progress.py}"

GWAS_ROOT="${GWAS_ROOT:-${PROJECT_ROOT}/data/external/sheep_gwas}"
REG_DIR="${REG_DIR:-${PROJECT_ROOT}/data/external/sheep_tsr_e5}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/results}"
OUTPUT_FILE="${OUTPUT_FILE:-${OUTPUT_DIR}/perm_enrich_tsr_gwas_progress.tsv}"
NPERM="${NPERM:-10000}"
GWAS_PATTERN="${GWAS_PATTERN:-*/STDERR_*.tbl}"
REG_PATTERN="${REG_PATTERN:-TSR_*_E5_id.bed}"

mkdir -p "${OUTPUT_DIR}"

echo "[INFO] Python: ${PYTHON_BIN}"
echo "[INFO] Script: ${PY_SCRIPT}"
echo "[INFO] GWAS root: ${GWAS_ROOT}"
echo "[INFO] REG dir: ${REG_DIR}"
echo "[INFO] Output: ${OUTPUT_FILE}"
echo "[INFO] Nperm: ${NPERM}"

"${PYTHON_BIN}" "${PY_SCRIPT}" \
  --gwas-root "${GWAS_ROOT}" \
  --reg-dir "${REG_DIR}" \
  --output "${OUTPUT_FILE}" \
  --nperm "${NPERM}" \
  --gwas-pattern "${GWAS_PATTERN}" \
  --reg-pattern "${REG_PATTERN}"

echo "[INFO] Finished: ${OUTPUT_FILE}"
