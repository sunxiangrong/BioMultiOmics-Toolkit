#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

if [ "$#" -lt 3 ]; then
  echo "Usage: $0 input.tsv.bgz output.tsv.gz N" >&2
  exit 1
fi

PYTHON_BIN="${PYTHON_BIN:-python3}"

"${PYTHON_BIN}" "${PROJECT_ROOT}/src/prepare_panukb_for_ldsc.py" \
  --input "$1" \
  --output "$2" \
  --n "$3"
