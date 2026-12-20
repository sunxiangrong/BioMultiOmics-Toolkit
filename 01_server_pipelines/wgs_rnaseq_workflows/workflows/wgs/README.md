# WGS Workflow

This directory contains the extracted WGS Snakemake workflow from `source_archives/wgs_snakemake_20240109.tar.gz`.

## Workflow type

Goat whole-genome resequencing variant calling pipeline.

## Main files

- `snakefile`: Snakemake pipeline definition
- `config.yaml`: reference FASTA, dbSNP, and sample list paths
- `cluster.yaml`: cluster resource settings
- `command.sh`: Snakemake submission wrapper
- `00.mergefq.sh`: FASTQ merge/preparation helper
- `mosdepth.sh`, `sbatch_mosdepth.sh`: coverage jobs

## Pipeline outline

1. `fastp` quality control and read cleaning
2. `bwa mem` alignment plus `samtools sort`
3. `gatk MarkDuplicates`
4. `gatk HaplotypeCaller` in GVCF mode by chromosome
5. `gatk CombineGVCFs`
6. `gatk GenotypeGVCFs`
7. `gatk VariantFiltration` plus `bcftools view`

## Current assumptions in extracted config

- Species layout is goat, using chromosomes `chr1` to `chr29`, `chrX1`, and `chrX2`.
- All configured inputs still point to the original cluster paths under `<HPC_ROOT>/...`.
- The submission wrapper assumes an `sbatch` environment and an existing `snakemake` conda environment.

## GitHub-oriented notes

- `sample.list` in this directory is the archive copy, not the active IAS run list.
- IAS-side active inputs were generated separately so the raw data tree remains untouched.
- The current staged remote run directory is:
  `<HPC_ROOT>/RNAseq_for_WGBS/workflow_runs/wgs_daiyungoat/`

## Expected input files

- `sample.list`: one sample ID per line
- `mergefq.list`: no-header table with `sample<TAB>read1<TAB>read2`
- `config.yaml`: reference FASTA, dbSNP, and sample list paths

## Suggested execution order

1. Build or link `sample.list` and `mergefq.list`
2. Run `00.mergefq.sh` per sample to populate `00.mergefq/`
3. Run Snakemake through `command.sh` or an equivalent cluster wrapper
4. Optionally run the `mosdepth` coverage helpers after BAM generation
