# 01_server_pipelines — HPC Data-Processing & Statistical Analysis Pipelines

English | [中文说明](README.zh-CN.md)

This directory contains compute-intensive pipelines designed for **Linux HPC clusters** (SLURM / LSF / jsub), organised by **analysis stage and statistical method**. `01_`–`04_` hold 24 curated, parameterised scripts (`04b`/`06b`/`10b`/`12b` are companions to their numbered driver scripts). All cluster paths use `<HPC_ROOT>` / `<CLUSTER_HOME>` placeholders.

## Module Index

### 1. [`01_wgs_variant_calling/`](01_wgs_variant_calling/) — WGS Variant Calling & Imputation
| File | Function | Core Tools |
| :--- | :--- | :--- |
| `01_wgs_gatk4_gvcf_and_joint_calling.sh` | Per-sample `fastp` → `BWA-MEM` → `MarkDuplicates` → per-chromosome GATK4 `HaplotypeCaller` (atomic `.done` sentinels) | fastp, BWA, samtools, GATK4 |
| `02_imputation_glimpse2_and_beagle.sh` | GLIMPSE2 reference-panel chunking (buffer vs core window) + Beagle left-aligned VCF imputation | GLIMPSE2, bcftools, Beagle |

### 2. [`02_rnaseq_and_scrna_preprocessing/`](02_rnaseq_and_scrna_preprocessing/) — RNA-seq & Single-Cell Preprocessing
| File | Function | Core Tools |
| :--- | :--- | :--- |
| `01_rnaseq_star2pass_ase_guide.md` | Modular bulk RNA-seq Snakemake guide (`fastp` → `STAR 2-pass` → quantification → `GLIMPSE2` → `WASP/ASE`) | Snakemake, STAR, WASP |
| `02_export_seurat_group_mean.R` | Export group-level mean expression and cell counts from Seurat `.rds` (v4/v5 compatible) | R, Seurat, data.table |
| `03_cross_species_scrna_bridge.py` | Human–sheep pseudobulk ortholog expression bridge & Spearman heatmap (with `log1p` domain checks) | Python, Scanpy, pandas |

### 3. [`03_gwas_and_meta/`](03_gwas_and_meta/) — Cohort GWAS, Meta-Analysis & Candidate Loci
| File | Function | Core Tools |
| :--- | :--- | :--- |
| `01_gcta_fastgwa_parallel_driver.sh` | Load- and memory-gated parallel GCTA `fastGWA` driver (sheep 26 / cattle 29 autosomes) | GCTA64, flock |
| `02_gwas_manhattan_qq_cmplot.R` | Manhattan/QQ plotting and $\lambda_{GC}$ calculation (supports per-chr GCTA and single-file METAL `.tbl`) | R, data.table, CMplot |
| `03_gcta_mlma_metal_cojo_pipeline.sh` | Three-step GCTA `--mlma` → METAL (`SCHEME STDERR` + heterogeneity) → GCTA `--cojo-slct` ±1 Mb locus merge | GCTA64, METAL, Python |

### 4. [`04_post_gwas_methods/`](04_post_gwas_methods/) — Post-GWAS & Multi-Omics Integration Methods
| File | Function | Core Tools |
| :--- | :--- | :--- |
| `01_colocalization_gwas_ieqtl.R` | Per-chromosome Bayesian colocalisation (`coloc.abf`) for GWAS × ieQTL / bulk eQTL | R, data.table, coloc |
| `02_functional_enrichment_sldsc.py` | **[experimental prototype]** Stratified LDSC prototype (0/1-based guardrails + block jackknife + BH-FDR) | Python, NumPy, SciPy, statsmodels |
| `03_enhancer_matched_background_enrichment.py` | Active enhancer (E5) AF + TSS-distance matched permutation enrichment (streaming + Wilson 95% CI) | Python, pandas, NumPy |
| `04_ldak_sumher_matched_heritability.sh` + `04b_match_qtl_background_snps.py` | LDAK `--sum-hers` molQTL SNPs vs MAF/LD matched control heritability comparison | LDAK, Python |
| `05_e5_circular_shift_permutation.py` | Genome-wide 10,000× circular-shift permutation enrichment with BH-FDR | Python, NumPy, statsmodels |
| `06_ieqtl_dwls_and_omiga_driver.sh` + `06b_dwls_deconvolution_from_seurat.R` | Seurat v4/v5 → MAST signature → DWLS `solveDampenedWLS` deconvolution → OmiGA double-precision ieQTL | R, Seurat, DWLS, OmiGA |
| `07_scpagwas_cell_trait_mapping.py` | Stratified downsampling & cell-count audit for `scPagwas` (prevents OOM on million-cell atlases) | Python, Scanpy, pandas |
| `08_mashr_cross_tissue_sharing.R` | Cross-tissue/condition effect sharing via MashR (PCA + Extreme Deconvolution + canonical covariances) | R, mashr, data.table |
| `09_mesusie_multi_ancestry_finemap.R` | Two-population joint fine-mapping (MESuSiE: allele phasing, $N$-scaled LD, high-PIP credible sets) | R, MESuSiE, snpStats, dplyr |
| `10_fastenloc_finemap_coloc.sh` + `10b_fastenloc_bayesian_fdr.py` | fastENLOC fine-mapping colocalisation (`susie2enloc` + genome-wide Bayesian FDR / GRCP summaries) | fastENLOC, Python, pandas |
| `11_twas_spredixcan_smultixcan.sh` | Multi-tissue/multi-QTL TWAS batch driver (S-PrediXcan + S-MultiXcan with `--keep_non_rsid`) | MetaXcan, Python |
| `12_official_sldsc_baseline_pipeline.sh` + `12b_build_and_summarize_sldsc.py` | **Official Bulik `ldsc.py` S-LDSC** (0-based BED → 1-based BIM `BP - 1` annotations, `baselineLD v2.2`, Enrichment & $\tau^*$ BH-FDR) | Official LDSC, Python, SciPy |

### 5. [`wgs_rnaseq_workflows/`](wgs_rnaseq_workflows/SOURCE_README.md) — Archived Snakemake Workflows
| Entry Point | Description |
| :--- | :--- |
| [`wgs_rnaseq_workflows/SOURCE_README.md`](wgs_rnaseq_workflows/SOURCE_README.md) | Overview and data-handling notes (paths parameterised as `<HPC_ROOT>`) |
| [`wgs_rnaseq_workflows/workflows/wgs/`](wgs_rnaseq_workflows/workflows/wgs/README.md) | Goat WGS variant-calling Snakemake workflow (`fastp` → `BWA` → `GATK4`) |
| [`wgs_rnaseq_workflows/workflows/rnaseq/`](wgs_rnaseq_workflows/workflows/rnaseq/README.md) | Sheep RNA-seq / ASE / imputation Snakemake workflow (`STAR 2-pass` → `WASP/ASE`) |
| [`wgs_rnaseq_workflows/manifests/`](wgs_rnaseq_workflows/manifests/README.md) | Sample-manifest schema (private sample lists excluded) |
