# Manifests

This directory stores sample manifests derived from the IAS raw data inventory.

## Purpose

- Preserve a workflow-friendly view of the raw data without modifying the original FASTQ tree.
- Map project sample IDs to absolute FASTQ paths.
- Provide a stable handoff layer between raw data discovery and workflow execution.

## Files

Manifest TSVs contain absolute cluster paths and are **not** distributed in this public repository; generate them locally under `<HPC_ROOT>` following the format below.

## Format

Each file uses three columns:

1. `sample_id`
2. `read1`
3. `read2`

The extracted `00.mergefq.sh` helpers do not consume this headered TSV directly; IAS-side `mergefq.list` files were generated from the same source data in the exact no-header format expected by the original scripts.
