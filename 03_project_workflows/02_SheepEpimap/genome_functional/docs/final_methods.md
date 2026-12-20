# Final Public Methods

## Overview

This repository documents the final public-safe analysis logic used to connect sheep `E5` regulatory annotations with human GWAS traits.

The final analysis has three layers:

1. sheep annotation processing
2. human GWAS metadata curation
3. cross-species enrichment analysis by overlap and LDSC

## Sheep Data

### Input

- sheep `TSR/E5` BED files, organized by tissue
- sheep-to-human liftOver chain

### Processing

1. collect tissue-level sheep `E5` BEDs
2. map sheep BEDs to human coordinates
3. standardize the tissue-level annotation list

### Output

- human-coordinate sheep `E5` BEDs
- tissue annotation manifests used by overlap and LDSC

## Human Data

### Input

- Pan-UKB summary statistics and tabix indexes
- Pan-UKB manifest workbook

### Processing

1. curate the final 152-trait panel
2. refresh trait metadata from `panukb_manifest.xlsx`
3. preserve the local sheep-to-human grouping logic
4. rewrite internal storage paths as public-safe placeholders

### Output

- `data/meta/panukb_merged_trait_panel.tsv`
- `data/meta/human_gwas_152_inventory.tsv`

## Overlap Analysis

### Goal

Test whether significant human GWAS variants overlap sheep `E5` tissue annotations more often than expected.

### Main inputs

- sheep tissue BEDs
- sheep GWAS `STDERR_*.tbl`

### Key parameters

- permutation-based empirical p-values
- BH-FDR correction across tissue-trait combinations

### Output

- overlap result tables
- overlap heatmaps

## LDSC Analysis

### Goal

Quantify whether human GWAS heritability is enriched in human regions defined by sheep tissue `E5` annotations.

### Two modes

#### 1. custom-only

- uses only the sheep custom annotation
- measures the total signal associated with the annotation

Main summary metrics:

- `Total Observed scale h2`
- `Intercept`
- `Ratio`

#### 2. baseline + custom

- uses human baseline annotations plus the sheep custom annotation
- tests whether the sheep annotation retains extra signal after controlling for human baseline structure

Main summary metrics:

- `Prop._SNPs`
- `Prop._h2`
- `Enrichment`
- `Enrichment_p`

This is the primary result used for final biological interpretation.

## Final Figure Logic

### Main figure

- `baseline + custom`
- significance heatmap

This shows which sheep tissues remain significantly enriched for which human traits after baseline adjustment.

### Supporting figure

- `baseline + custom`
- enrichment heatmap

This shows the magnitude of enrichment.

### Comparison figure

- `custom-only`
- total `h2` and `Ratio`

These show the raw total signal and help distinguish strong signal from background-driven signal.

## Public-Safe Reproducibility

The repository intentionally avoids user-specific absolute storage paths.

To rerun the workflow, users should provide their own:

- sheep BED directory
- liftOver chain path
- Pan-UKB sumstats directory
- Pan-UKB tabix directory
- LDSC software and reference resources

The metadata tables retain public download links and canonical filenames so the workflow can be reproduced without exposing private infrastructure details.
