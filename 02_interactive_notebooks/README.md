# 02_interactive_notebooks — Colab & Jupyter Interactive Analysis and Plotting Templates

English | [中文说明](README.zh-CN.md)

Every notebook uses standard **`.ipynb` (nbformat 4)** with a consistent, human-first layout:
- A bilingual header overview (purpose, key parameter table, pitfalls/caveats, and I/O schema);
- Automatic environment setup with publication-grade typography (`pdf.fonttype = 42`);
- **`DEMO_MODE = True` by default** so every template runs out of the box on simulated data; switch to `DEMO_MODE = False` and point to your own tables for real analysis.

## 1. [`01_shared_plotting_templates/`](01_shared_plotting_templates/) — Cross-Project Shared Figure Templates

| Notebook | Figure Type | Typical Use Case |
| :--- | :--- | :--- |
| `01_population_pca_and_cohort_overview.ipynb` | Cohort PCA (`PC1–PC2` / `PC1–PC3`) + sample composition bar | Multi-batch sheep / cattle / goat GWAS population structure |
| `02_manhattan_and_qq_plot.ipynb` | Manhattan + QQ plot with genomic inflation ($\lambda_{GC}$) | Any species (parameterised `N_CHR`) GWAS visual QC |
| `03_regional_locus_ld_and_coloc_plot.ipynb` | Two-track regional locus plot (GWAS + QTL/ieQTL + LD $r^2$) | Candidate colocalisation loci |
| `04_cross_species_heatmap_and_upset.ipynb` | Cross-tissue / cross-species correlation heatmap + UpSet plot | Conservation comparisons & multi-modal QTL overlap |
| `05_ml_regression_roc_confusion_matrix.ipynb` | Regression scatter + ROC curve + confusion matrix | Genomic prediction & ML cross-validation evaluation |
| `06_gwas_bulk_ieqtl_joint_locus_plot.ipynb` | Three-track joint locus plot (GWAS + bulk molQTL + cell ieQTL + LD $r^2$) | Multi-layer colocalisation (keeps missing LD distinct from `r² = 0`) |
| `07_ldak_matched_h2_violin_plot.ipynb` | Paired heritability ($\Delta h^2$) violin + matched boxplot (7 molQTL types) | LDAK SumHer molQTL vs matched controls with paired Wilcoxon + BH-FDR |
| `08_scrna_lineage_trait_fdr_dotplot.ipynb` | Lineage-stratified single-cell trait enrichment dot plot (`scPagwas`) | Complex-trait enrichment across 8 cell lineages |

## 2. [`02_analysis_notebooks/`](02_analysis_notebooks/) — Method-Focused Analysis Notebooks

| Notebook | Analysis Method | Main Output |
| :--- | :--- | :--- |
| `01_ieqtl_sharing_and_detectability.ipynb` | Cell-type interaction ieQTL detectability & sharing | Pearson/Spearman detectability stats & scatter fit |
| `02_e5_enhancer_matched_background.ipynb` | Active enhancer (E5) matched-background permutation | Null distribution, fold enrichment & empirical $P$ |
| `03_cross_species_scrna_expression_bridge.ipynb` | Human–sheep 1:1 ortholog single-cell/tissue bridge (`Scanpy`) | Spearman correlation matrix & heatmap |
| `04_post_gwas_evidence_integration.ipynb` | Post-GWAS multi-modal evidence audit | Gene × Evidence Layer matrix table & plot |
