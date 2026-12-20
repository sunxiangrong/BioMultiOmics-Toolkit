#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

PYTHON_BIN="${PYTHON_BIN:-python3}"
PANEL="${PANEL:-${PROJECT_ROOT}/data/meta/panukb_merged_trait_panel.tsv}"
PHENO_MANIFEST="${PHENO_MANIFEST:-${PROJECT_ROOT}/data/meta/panukb_manifest.xlsx}"
OUTPUT="${OUTPUT:-${PROJECT_ROOT}/results/ldsc/panukb_ldsc_trait_manifest.tsv}"

mkdir -p "$(dirname "${OUTPUT}")"

"${PYTHON_BIN}" "${PROJECT_ROOT}/src/build_ldsc_trait_manifest.py" \
  --panel "${PANEL}" \
  --phenotype-manifest "${PHENO_MANIFEST}" \
  --output "${OUTPUT}"

echo "[INFO] Wrote ${OUTPUT}"
