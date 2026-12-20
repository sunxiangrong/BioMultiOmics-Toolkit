# LDSC Workflow

## What LDSC Does Here

This repository supports cross-species LDSC analyses where sheep regulatory annotations are mapped to human coordinates and compared against human GWAS summary statistics.

The analysis logic is:

1. sheep regulatory BEDs
2. liftOver to human coordinates
3. build chromosome-wise annotation tracks
4. compute LD scores for each sheep annotation
5. run stratified LDSC against human GWAS summary statistics
6. summarize tissue-state by trait

## Canonical Inputs

- curated human GWAS panel:
  - `data/meta/panukb_merged_trait_panel.tsv`
- curated human GWAS inventory:
  - `data/meta/human_gwas_152_inventory.tsv`
- Pan-UKB manifest workbook:
  - `data/meta/panukb_manifest.xlsx`

User-provided external inputs:

- sheep BED directory
- lifted sheep BED directory or chain file
- Pan-UKB summary statistics directory
- LDSC software and reference resources

## Added Scripts

- `scripts/build_ldsc_trait_manifest.sh`
  - joins the 152-trait panel with the Pan-UKB phenotype manifest
  - derives an `ldsc_N` field
- `scripts/prepare_panukb_for_ldsc.sh`
  - converts a Pan-UKB `.tsv.bgz` into an LDSC-friendly table with `SNP`, `A1`, `A2`, `P`, `Z`, `N`
- `scripts/refresh_public_metadata.py`
  - refreshes the public-safe 152-trait metadata tables used by the final workflow

## Build the Trait Manifest

```bash
PANEL=data/meta/panukb_merged_trait_panel.tsv \
PHENO_MANIFEST=data/meta/panukb_manifest.xlsx \
bash scripts/build_ldsc_trait_manifest.sh
```

## Prepare One Pan-UKB File For LDSC

```bash
bash scripts/prepare_panukb_for_ldsc.sh \
  /path/to/panukb_sumstats.tsv.bgz \
  results/ldsc/example.ldsc_input.tsv.gz \
  420000
```

## Full Custom LDSC Flow

1. build chromosome-wise `.annot.gz` from each sheep tissue BED
2. compute LD scores with `ldsc.py --l2`
3. run `munge_sumstats.py` on human GWAS files
4. run `ldsc.py --h2` with either:
   - `custom-only`
   - `baseline + custom`
5. summarize tissue-by-trait matrices and draw heatmaps

## Interpretation

- `custom-only`
  - measures the total signal carried by the sheep annotation
- `baseline + custom`
  - tests whether the sheep annotation retains extra signal after controlling for human baseline annotations

For final interpretation, `baseline + custom` is the main result and `custom-only` is the supporting comparison.
