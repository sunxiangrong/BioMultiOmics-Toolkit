# wgs-rnaseq-workflows

This repository organizes one goat WGS workflow, one sheep RNA-seq workflow, the archived upstream workflow bundles, and project notes for connecting them to real IAS data without modifying the source data tree.

## Repository layout

- `source_archives/`: original workflow bundles kept as imported source artifacts
- `workflows/`: extracted workflow code plus workflow-specific README files
- `manifests/`: local sample manifests derived from the IAS data inventory
- `notes/`: project notes, IAS inventory, and staging status

## Current status

- Both source archives have been extracted and separated into WGS and RNA-seq workflow directories.
- IAS data under `<HPC_ROOT>/data` has been inventoried and converted into workflow-ready sample manifests.
- A staged WGS working directory for the `Daiyungoat` dataset has already been prepared on IAS.
- The RNA-seq workflow is archived and documented, but it still needs a valid IAS-side sheep reference/software stack before execution.

## Data path

- Primary analysis data path: `<HPC_ROOT>/data`

## Current source archives

- `source_archives/wgs_snakemake_20240109.tar.gz`
- `source_archives/snakemake_workflow_20240813.zip`

## Extracted workflows

- WGS workflow: `workflows/wgs/`
- RNA-seq workflow: `workflows/rnaseq/snakemake_workflow/`
- Workflow index and import notes: `workflows/README.md`
- Workflow usage summary: `workflows/wgs/README.md`, `workflows/rnaseq/README.md`

## Data handling rule

- Treat `<HPC_ROOT>/data` as read-only source data.
- Keep generated manifests, workflow working directories, logs, and outputs outside the raw data tree.
- Use absolute-path manifests or symlinks instead of renaming, moving, or rewriting raw FASTQ files.

## Workflow notes

- The WGS workflow is a goat-oriented variant calling pipeline using `bwa`, `samtools`, `gatk`, and `bcftools`.
- The RNA-seq workflow is a sheep-oriented expression and ASE pipeline built around `fastp`, `STAR`, `stringtie`, `featureCounts`, `GLIMPSE2`, `WASP`, and `phASER`.
- The extracted RNA-seq archive keeps its original top-level folder name `snakemake_workflow/` to preserve the source layout.

## IAS staging summary

- WGS manifests on IAS:
  `<HPC_ROOT>/RNAseq_for_WGBS/workflow_inputs/wgs-rnaseq-workflows/wgs_daiyungoat/`
- RNA-seq manifests on IAS:
  `<HPC_ROOT>/RNAseq_for_WGBS/workflow_inputs/wgs-rnaseq-workflows/rnaseq_cs401_cs743/`
- Staged WGS run directory on IAS:
  `<HPC_ROOT>/RNAseq_for_WGBS/workflow_runs/wgs_daiyungoat/`

## Next steps

1. Run `Daiyungoat` WGS preparation and dry-run validation on IAS.
2. Decide whether to normalize the archived workflow code further or keep it archive-faithful.
3. Rebuild the RNA-seq configuration around IAS-available sheep references and software paths.
