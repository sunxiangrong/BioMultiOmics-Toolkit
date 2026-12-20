# Workflows

This directory contains extracted copies of the two source workflow archives kept under `source_archives/`.

## Imported layout

- `wgs/`: extracted from `source_archives/wgs_snakemake_20240109.tar.gz`
- `rnaseq/snakemake_workflow/`: extracted from `source_archives/snakemake_workflow_20240813.zip`

## Provenance

- WGS archive contents extract directly into the target directory without a top-level folder.
- RNA-seq archive contains its own top-level `snakemake_workflow/` directory, which has been preserved as-is.

## How to read this directory

- Start with `wgs/README.md` if you want the currently stageable workflow.
- Start with `rnaseq/README.md` if you want the archived RNA-seq pipeline status and blockers.
- Treat most files here as imported upstream code first and project-owned glue second.

## Documentation

- WGS summary: `wgs/README.md`
- RNA-seq summary: `rnaseq/README.md`

## Immediate cautions

- Both workflows contain hard-coded absolute paths to references, sample lists, and cluster environments from their original compute environments.
- The RNA-seq `snakefile` references `config["salmonrpidx"]`, but the extracted `config.yaml` does not currently define that key.
- No attempt has been made yet to validate runtime execution in this workspace.
