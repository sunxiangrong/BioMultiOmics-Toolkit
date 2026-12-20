#!/bin/bash
set -euo pipefail

# Submit the whole WGS Snakemake workflow as one cluster-controlled launcher job.
job=$1
mkdir -p Logs
sbatch -p "low" -N 1 -n 1 --mem-per-cpu=2G -J yunshang.wgs -o Logs/goat.${job}.log -e Logs/goat.${job}.log --exclude=comput1 ./command.sh $job
