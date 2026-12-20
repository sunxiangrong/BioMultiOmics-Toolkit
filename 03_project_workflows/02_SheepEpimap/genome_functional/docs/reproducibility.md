# Reproducibility Notes

## Required External Inputs

This repository assumes the following user-provided inputs:

1. sheep `TSR/E5` BED files
2. a sheep-to-human liftOver chain
3. sheep GWAS `STDERR_*.tbl` tables for permutation enrichment
4. Pan-UKB summary statistics and tabix indexes for the curated 152-trait panel

Recommended environment variables:

- `SHEEP_TSR_E5_DIR`
- `SHEEP_TO_HUMAN_CHAIN`
- `PANUKB_SUMSTATS_DIR`
- `PANUKB_TABIX_DIR`

## Workflow

1. Prepare or collect sheep `TSR/E5` BED files.
2. If needed, lift sheep BEDs to human `hg38` with `scripts/liftover_tsr_to_hg38.sh`.
3. Run overlap/permutation enrichment with sheep GWAS `STDERR_*.tbl` tables and sheep BEDs.
4. Refresh the canonical 152-trait metadata with `scripts/refresh_public_metadata.py`.
5. Use the curated metadata in `data/meta/` for cross-species human GWAS interpretation.

## Permutation Enrichment

Core command:

```bash
GWAS_ROOT=/path/to/sheep_gwas \
REG_DIR=/path/to/sheep_tsr_e5 \
bash scripts/run_perm_enrich_tsr_gwas.sh
```

Key environment variables:

- `GWAS_ROOT`
- `REG_DIR`
- `OUTPUT_DIR`
- `OUTPUT_FILE`
- `NPERM`
- `GWAS_PATTERN`
- `REG_PATTERN`
- `PYTHON_BIN`

Outputs default to this repository's `results/` directory.

## liftOver

This workflow expects a `_chr` style chain where sheep BED chromosome names look like `chr1`, `chr2`, and so on.

Example:

```bash
BED_DIR=/path/to/sheep_tsr_e5 \
CHAIN_FILE=/path/to/sheep_to_human.over.chain.gz \
bash scripts/liftover_tsr_to_hg38.sh
```

## tabix

For Pan-UKB `.tsv.bgz` files with a one-line header and `chr`, `pos` as the first two columns:

```bash
tabix -f -S 1 -s 1 -b 2 -e 2 file.tsv.bgz
```

That command is wrapped in `scripts/build_panukb_tabix.sh`.

## Data Policy

- Track code, metadata, and small summaries in git.
- Keep user-specific storage paths outside the repository.
- Rebuild outputs into `results/` when needed.
