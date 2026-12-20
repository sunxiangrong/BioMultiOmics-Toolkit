# RNA-seq Workflow

This directory contains the extracted RNA-seq Snakemake workflow from `source_archives/snakemake_workflow_20240813.zip`.

## Layout

- Preserved archive root: `snakemake_workflow/`
- Main pipeline file: `snakemake_workflow/snakefile`
- Source documentation: `snakemake_workflow/README.md`

## Workflow type

Sheep RNA-seq processing and downstream molecular phenotype pipeline with expression, ASE, and imputation-related steps.

## Main stages

1. `fastp` QC
2. `STAR` two-pass alignment
3. Duplicate marking and recalibration outputs
4. Expression quantification for genes, exons, transcripts, and 3' UTR usage
5. GLIMPSE2-based imputation inputs from RNA-seq BAMs
6. WASP remapping
7. `phASER`-based ASE outputs

## Notable files

- `snakemake_workflow/config.yaml`: absolute reference and sample paths from the original environment
- `snakemake_workflow/Rules/`: modular Snakemake rule files
- `snakemake_workflow/deprecated/`: older rule variants and notes
- `snakemake_workflow/workflow.drawio.pdf`: diagram exported from Draw.io

## Current cautions

- The workflow is configured for sheep references and sheep chromosome naming.
- The extracted `snakefile` expects `config["salmonrpidx"]`, but the extracted `config.yaml` does not define it.
- Execution also assumes multiple external tools and cluster-side paths under `<HPC_ROOT>/...`.

## GitHub-oriented notes

- The archived RNA-seq code is preserved mainly for recovery and future adaptation.
- IAS-side sample lists for the `CS401` and `CS743` batches already exist, but this workflow is not yet runnable there.
- The missing pieces are not sample manifests anymore; they are IAS-valid reference and software paths plus any required sample metadata beyond sample ID.

## IAS staging status

- IAS-side input lists:
  `<HPC_ROOT>/RNAseq_for_WGBS/workflow_inputs/wgs-rnaseq-workflows/rnaseq_cs401_cs743/`
- Current blockers:
  missing IAS sheep reference files, missing IAS-side tool paths, and unresolved metadata requirements for the full pipeline
