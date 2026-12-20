# genome_functional

<p align="center">
  <a href="README.zh.md">中文</a> | <strong>English</strong>
</p>

## Scope

This repository contains the public-safe, reproducible analysis layer for cross-species sheep-to-human regulatory interpretation:

- sheep `TSR/E5` BED processing
- human GWAS metadata for the curated 152-trait panel
- overlap and permutation enrichment workflows
- LDSC preparation and result summarization

Large raw inputs are not versioned here. The repository expects the user to provide local paths to sheep BEDs, liftOver chains, and human GWAS summary statistics.

## Repository Layout

- `src/`: Python analysis code
- `scripts/`: runnable wrappers and metadata refresh utilities
- `data/meta/`: curated metadata tables used by the final analyses
- `docs/`: reproducibility notes and public methods
- `results/`: local output directory for reproduced runs

## Canonical Metadata

- `data/meta/panukb_merged_trait_panel.tsv`
  - canonical 152-trait panel used across overlap and LDSC analyses
- `data/meta/human_gwas_152_inventory.tsv`
  - canonical 152-trait inventory with public-safe path placeholders
- `data/meta/panukb_manifest.xlsx`
  - Pan-UKB manifest workbook used to refresh missing metadata fields
- `data/meta/sheep_human_ultra_merged.tsv`
  - local mapping used to preserve the sheep-to-human trait grouping logic

## Environment Variables

The workflow is designed to run from user-specified local paths. The key path variables are:

- `SHEEP_TSR_E5_DIR`
- `SHEEP_TO_HUMAN_CHAIN`
- `PANUKB_SUMSTATS_DIR`
- `PANUKB_TABIX_DIR`

## Quick Start

Refresh the public metadata tables:

```bash
python3 scripts/refresh_public_metadata.py
```

Run permutation enrichment with local inputs:

```bash
GWAS_ROOT=/path/to/sheep_gwas \
REG_DIR=/path/to/sheep_tsr_e5 \
bash scripts/run_perm_enrich_tsr_gwas.sh
```

Build missing `tabix` indexes for Pan-UKB `.tsv.bgz` files:

```bash
bash scripts/build_panukb_tabix.sh /path/to/file.tsv.bgz
```

Lift sheep BEDs to human `hg38`:

```bash
BED_DIR=/path/to/sheep_tsr_e5 \
CHAIN_FILE=/path/to/sheep_to_human.over.chain.gz \
bash scripts/liftover_tsr_to_hg38.sh
```

## Python Requirements

- `python>=3.9`
- `numpy`
- `pandas`
- `openpyxl`

## Reference Docs

- `docs/reproducibility.md`
- `docs/ldsc_workflow.md`
- `docs/final_methods.md`
- `data/meta/human_gwas_152_summary.zh.md`
