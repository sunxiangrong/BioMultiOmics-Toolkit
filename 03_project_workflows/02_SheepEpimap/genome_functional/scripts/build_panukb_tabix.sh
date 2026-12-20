#!/bin/bash

set -euo pipefail

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 file1.tsv.bgz [file2.tsv.bgz ...]" >&2
  exit 1
fi

TABIX_BIN="${TABIX_BIN:-tabix}"

for file in "$@"; do
  echo "[INFO] Indexing ${file}"
  "${TABIX_BIN}" -f -S 1 -s 1 -b 2 -e 2 "${file}"
done

echo "[INFO] Finished tabix indexing"
