#!/bin/bash
set -euo pipefail

# Summarize depth over a fixed BED window set for one prepared sample BAM.
sample=$1
: "${GOAT_WINDOWS_BED:?set GOAT_WINDOWS_BED to the goat 50k windows BED (e.g. <HPC_ROOT>/01.genome/goat/reference/goat.50k.windows.bed)}"
mosdepth --fast-mode --no-per-base --by "${GOAT_WINDOWS_BED}" --thresholds 1,10,20,30 01.mapping/${sample}/${sample}.50k 01.mapping/${sample}/${sample}.mkdup.bam
