# 01_server_pipelines｜服务器端数据处理与分析流程

[English](README.md) | 中文说明

本目录收纳需要在 **Linux HPC 集群** 上运行的重计算数据处理与统计分析脚本，**按分析阶段与方法组织**（非按零散项目堆放）。`01_`–`04_` 为 24 个精选脚本（`04b`/`06b`/`10b`/`12b` 为对应编号主脚本的配套脚本）；`wgs_rnaseq_workflows/` 为归档的 Snakemake 流程（见下 §5）。所有集群路径均以 `<HPC_ROOT>` / `<CLUSTER_HOME>` 占位，使用前替换为本地路径。

## 模块索引

### 1. [`01_wgs_variant_calling/`](01_wgs_variant_calling/) — 基因组学 WGS 与填充
| 文件 | 功能 | 核心工具 |
| :--- | :--- | :--- |
| `01_wgs_gatk4_gvcf_and_joint_calling.sh` | 单样本 fastp 质控 → BWA-MEM 比对 → MarkDuplicates → 分染色体 GATK4 HaplotypeCaller（带原子 `.done` 哨兵） | fastp, BWA, samtools, GATK4 |
| `02_imputation_glimpse2_and_beagle.sh` | GLIMPSE2 参考面板分块（严格区分 buffer 与核心区）+ Beagle 目标 VCF 左对齐/拆分与填充 | GLIMPSE2, bcftools, Beagle |

### 2. [`02_rnaseq_and_scrna_preprocessing/`](02_rnaseq_and_scrna_preprocessing/) — 转录组与单细胞前处理
| 文件 | 功能 | 核心工具 |
| :--- | :--- | :--- |
| `01_rnaseq_star2pass_ase_guide.md` | Bulk RNA-seq 模块化 Snakemake 流程指南（fastp → STAR 2-pass → 定量 → GLIMPSE2 → WASP/ASE） | Snakemake, STAR, WASP |
| `02_export_seurat_group_mean.R` | 从 Seurat `.rds` 对象按分组导出平均表达矩阵与细胞数（兼容 Seurat v4/v5） | R, Seurat, data.table |
| `03_cross_species_scrna_bridge.py` | 人–羊跨物种单细胞/组织伪批量表达桥接与 Spearman 相关性热图（含 log1p 值域防御） | Python, Scanpy, pandas |

### 3. [`03_gwas_and_meta/`](03_gwas_and_meta/) — 群体 GWAS、Meta-GWAS 与候选区间
| 文件 | 功能 | 核心工具 |
| :--- | :--- | :--- |
| `01_gcta_fastgwa_parallel_driver.sh` | 带 CPU 负载与可用内存门控的并行 GCTA fastGWA 驱动模板（支持羊 26 / 牛 29 对常染色体） | GCTA64, flock |
| `02_gwas_manhattan_qq_cmplot.R` | 全基因组曼哈顿图、QQ 图与 $\lambda_{GC}$ 计算（同时兼容分染色体 GCTA 与单文件 METAL `MarkerName`/`P-value`，支持 `5e-8` / `1e-5` / `bonf`） | R, data.table, CMplot |
| `03_gcta_mlma_metal_cojo_pipeline.sh` | 多批次 GCTA `--mlma` → METAL 逆方差荟萃（`SCHEME STDERR` + 异质性检验）→ GCTA `--cojo-slct` ±1 Mb 独立位点归并三合一流水线 | GCTA64, METAL, Python |

### 4. [`04_post_gwas_methods/`](04_post_gwas_methods/) — Post-GWAS 核心统计方法
| 文件 | 功能 | 核心工具 |
| :--- | :--- | :--- |
| `01_colocalization_gwas_ieqtl.R` | GWAS 与细胞类型互作 ieQTL（或 bulk eQTL）分染色体贝叶斯共定位 | R, data.table, coloc |
| `02_functional_enrichment_sldsc.py` | **[experimental 原型]** 分层 LD Score 回归（S-LDSC）表观注释遗传力富集（0/1-based 防御 + Block Jackknife + BH-FDR；基准验证通过前不作为官方 LDSC 替代） | Python, NumPy, SciPy, statsmodels |
| `03_enhancer_matched_background_enrichment.py` | 活性增强子（E5）AF + TSS 距离匹配背景置换富集（流式读取 + Wilson 95% CI） | Python, pandas, NumPy |
| `04_ldak_sumher_matched_heritability.sh` + `04b_match_qtl_background_snps.py` | LDAK 6.1 `--sum-hers` 目标 QTL SNP vs MAF/LD 匹配对照遗传力比较 | LDAK 6.1, Python |
| `05_e5_circular_shift_permutation.py` | 全基因组 10,000 次循环平移置换检验（活性增强子/染色质状态富集 + BH-FDR） | Python, NumPy, statsmodels |
| `06_ieqtl_dwls_and_omiga_driver.sh` + `06b_dwls_deconvolution_from_seurat.R` | 细胞类型互作 ieQTL 全链（Seurat v4/v5 → MAST 特征矩阵 → DWLS `solveDampenedWLS` 去卷积 → OmiGA 双精度交互 cis-QTL） | R, Seurat, DWLS, OmiGA |
| `07_scpagwas_cell_trait_mapping.py` | 单细胞 scPagwas 分层下采样预处理与细胞数审计模板（防百万级图谱 OOM） | Python, Scanpy, pandas |
| `08_mashr_cross_tissue_sharing.R` | 多组织/多条件分子 QTL 效应共享与特异性估计（MashR：PCA + Extreme Deconvolution + 经典协方差） | R, mashr, data.table |
| `09_mesusie_multi_ancestry_finemap.R` | 跨群体/双品种联合精细定位（MESuSiE：等位基因对齐、局部 LD 矩阵与高 PIP 可信集分类） | R, MESuSiE, snpStats, dplyr |
| `10_fastenloc_finemap_coloc.sh` + `10b_fastenloc_bayesian_fdr.py` | fastENLOC 精细定位整合共定位（`susie2enloc` + `-go`/`-gwas` 批量运行 + 全基因组 Bayesian FDR / GRCP 双口径汇总） | fastENLOC, Python, pandas |
| `11_twas_spredixcan_smultixcan.sh` | 多组织/多分子表型 TWAS 批量驱动（S-PrediXcan 单组织 + S-MultiXcan 跨组织联合检验，含 `--keep_non_rsid`） | MetaXcan, Python |
| `12_official_sldsc_baseline_pipeline.sh` + `12b_build_and_summarize_sldsc.py` | **官方 Bulik LDSC 分层遗传力富集**（0-based BED → 1-based BIM 无偏移 `.annot.gz` 构建、`--l2` 1 cM LD Score、联合 `baselineLD v2.2` `--h2` + Enrichment/τ* BH-FDR 汇总） | 官方 LDSC, Python, SciPy |

### 5. [`wgs_rnaseq_workflows/`](wgs_rnaseq_workflows/SOURCE_README.md) — 归档 WGS / RNA-seq Snakemake 流程
| 入口 | 功能 |
| :--- | :--- |
| [`wgs_rnaseq_workflows/SOURCE_README.md`](wgs_rnaseq_workflows/SOURCE_README.md) | 归档流程总览、数据处理规则与暂存说明（路径已参数化为 `<HPC_ROOT>`） |
| [`wgs_rnaseq_workflows/workflows/wgs/`](wgs_rnaseq_workflows/workflows/wgs/README.md) | 山羊 WGS 重测序变异检测 Snakemake 流程（fastp → BWA → GATK4） |
| [`wgs_rnaseq_workflows/workflows/rnaseq/`](wgs_rnaseq_workflows/workflows/rnaseq/README.md) | 绵羊 RNA-seq / ASE / 填充 Snakemake 流程（STAR 2-pass → WASP/ASE） |
| [`wgs_rnaseq_workflows/manifests/`](wgs_rnaseq_workflows/manifests/README.md) | 样本清单格式说明（清单本体不随公开仓分发） |
