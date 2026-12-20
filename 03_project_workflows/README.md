# 03_project_workflows — End-to-End Workflows by Research Project

English | [中文说明](README.zh-CN.md)

While `01_server_pipelines/` and `02_interactive_notebooks/` provide **cross-project reusable methods and figure templates**, real research progresses by **study/manuscript**. Each folder below documents the complete analysis chain, species/coordinate assumptions, and statistical boundaries for one project.

| Directory | Study / Status | Species & Scale | Analysis Chain |
| :--- | :--- | :--- | :--- |
| **[`01_SheepGTEx/`](01_SheepGTEx/README.md)** | *Nature Genetics* 2026 (published, co-first author, PubMed `43004001`) | Sheep (2,816 animals / 51 tissues / 6,761 RNA-seq / 34 traits) | Bulk RNA-seq → TensorQTL → LDAK/SumHer → GWAS–molQTL coloc/fastENLOC → S-PrediXcan/S-MultiXcan (`twas/`) → MESuSiE |
| **[`02_SheepEpimap/`](02_SheepEpimap/README.md)** | bioRxiv preprint (`10.64898/2026.08.22.746371`), under review at *Nature Genetics* | Sheep (43 tissues / 516 epigenomic profiles, `Oar_v4.0`) | Chromatin states / FAANG E5 enhancers → 10,000× permutation → official cross-species S-LDSC (`genome_functional/`) → matched-background enrichment |
| **[`03_SheepCA/`](03_SheepCA/README.md)** | Manuscript in prep (Zhang, X., Sun, X. co-first, 2nd listed); VIBE 2026 poster | Sheep single-cell (1.46M cells / 42 tissues / 129 cell types) | DWLS deconvolution → OmiGA ieQTL (`12.relaxed_tpm_q001`) → bulk–ieQTL coloc → `scPagwas` → cross-species human disease bridging |
| **[`04_SheepGWAS_and_GoatWGS/`](04_SheepGWAS_and_GoatWGS/README.md)** | Upstream genotype & GWAS foundation | Sheep (8 batches / 2,221 animals / 149 GWAS) + Goat (70 / 226 samples, `ARS1`) | ENA/MD5 → `fastp`/`BWA`/`GATK4` gVCF → Joint Calling → GLIMPSE2/Beagle → PCA/QC → METAL → GCTA-COJO → ML prediction |
| **[`05_Cattle_bTB_PostGWAS/`](05_Cattle_bTB_PostGWAS/README.md)** | UCD bovine tuberculosis cross-species validation | Holstein-Friesian cattle (14,987 cows, `ARS-UCD1.2`) | Multi-model GWAS → heritability → E-MAGMA → COJO/SuSiE → 35×7 CattleGTEx coloc → TWAS → SMR/HEIDI |
| **[`06_Australia_MultiOmics_and_DL_Fusion/`](06_Australia_MultiOmics_and_DL_Fusion/README.md)** | DEECA (Feb–May 2027) visiting research & future fusion modelling | Australian Merino / multi-breed GWAS × sheep atlases | Cross-population meta → SuSiE/SMR/`sc-linker` → developing towards end-to-end multi-omics fusion modelling |
