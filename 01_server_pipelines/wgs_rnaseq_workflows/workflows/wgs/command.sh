#!/bin/bash
set -euo pipefail

# Submit the imported WGS Snakefile through Snakemake's cluster mode.
# This wrapper keeps the original resource model but allows the config file
# and sample list to be replaced in a separate run directory.
job=$1
source activate snakemake
snakemake -j 100 --cluster-config cluster.yaml \
    --cluster "sbatch -p {cluster.partition} -N {cluster.nodes} -n {cluster.cpus} --mem-per-cpu={cluster.memcpu} -J {cluster.name} -o {cluster.output} -e {cluster.error} --exclude=comput1" \
    -s snakefile \
    --configfile config.yaml \
    --latency-wait 120 --printshellcmds --keep-going \
    --nolock --rerun-incomplete > goat.${job}.log 2>&1
