#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

LOG_DIR="${LOG_DIR:-${PROJECT_ROOT}/logs}"
RESULT_DIR="${RESULT_DIR:-${PROJECT_ROOT}/results}"
RUN_SCRIPT="${RUN_SCRIPT:-${SCRIPT_DIR}/run_perm_enrich_tsr_gwas_progress.sh}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}"

sbatch \
  -p smp \
  --cpus-per-task=1 \
  --mem=32G \
  -J perm_TSR_GWAS_P \
  -o "${LOG_DIR}/perm_enrich_tsr_gwas_progress_%j.log" \
  -e "${LOG_DIR}/perm_enrich_tsr_gwas_progress_%j.log" \
  --wrap="PYTHON_BIN=${PYTHON_BIN} OUTPUT_DIR=${RESULT_DIR} OUTPUT_FILE=${RESULT_DIR}/perm_enrich_tsr_gwas_progress.tsv ${RUN_SCRIPT}"
