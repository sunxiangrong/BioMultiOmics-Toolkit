# 01_SheepGTEx｜绵羊多组织遗传调控图谱：性状关联注释与 GWAS–molQTL 应用

> **发表状态**：*Nature Genetics* 2026 已正式发表（并列第一作者，PubMed `43004001`；bioRxiv `10.1101/2025.11.03.686346`）。  
> **数据规模**：2,816 只绵羊、51 种组织、6,761 份 RNA-seq；整合 34 个复杂性状、11 个品种/群体（GWAS 样本量中位数 2,131）。

![SheepGTEx trait annotation: GWAS / bulk molQTL / ieQTL joint regional association](../../assets/toolkit_showcase.png)
*主图说明：文章 Fig. 1 图形摘要见[已发表文章 / bioRxiv 预印本](https://doi.org/10.1101/2025.11.03.686346)；上图 (a) 为本工具箱的共定位三轨联合区域关联图模板（GWAS / bulk molQTL / ieQTL，演示数据），即性状关联位点注释所用的可视化视图，(b)(c) 为匹配对照遗传力比较与单细胞性状富集模板。*

## 贡献与定位

本人在 SheepGTEx 中的贡献以**性状关联注释与 GWAS 结合 molQTL 的应用**为主：以分子 QTL 证据注释 34 个复杂性状的 GWAS 位点，并通过 GWAS–molQTL 共定位与 TWAS 优先排序识别候选调控机制。TWAS 模块（原独立仓 `sheep-twas`）已并入本项目，见 [`twas/`](twas/README.md)；相关 post-GWAS 方法作为 multi-omics 方法的一部分统一维护。

## 1. 完整分析链与公开工具箱映射

下表中 RNA-seq 预处理与 molQTL 映射属数据处理层（`01_server_pipelines/`），共定位、TWAS 与精细定位属 multi-omics 方法维护与应用。

| 阶段 | 分析方法 | 关键参数与统计边界 | 对应公开工具箱模块 |
| :---: | :--- | :--- | :--- |
| 1 | Bulk RNA-seq 预处理与定量 | fastp → STAR 2-pass → 表达/剪接/APA/ASE | `01_server_pipelines/02_rnaseq_and_scrna_preprocessing/01_rnaseq_star2pass_ase_guide.md` |
| 2 | TensorQTL cis-molQTL & MashR | 7 类 molQTL：`eQTL / eeQTL / isoQTL / enQTL / sQTL / stQTL / 3'aQTL`（`enQTL` 为增强子表达 QTL，非 `caQTL`；`sig.txt.gz` 去重集 ≠ `*.indep.txt` 独立位点集）；跨组织效应共享采用 MashR（PCA + Extreme Deconvolution） | `01_server_pipelines/04_post_gwas_methods/08_mashr_cross_tissue_sharing.R` |
| 3 | LDAK / SumHer 遗传力比较 | `--sum-hers --cutoff 0.01 --check-sums NO`；**研究中三套匹配对照方案均已实施并分别保留**：① **MAF-only**（显著 SNP 去重，MAF 保留 2 位小数同桶抽样，主分析核心参照）；② **MAF + LD score**（independent SNP，`MAF ±0.02` + `LD ±0.1 SD`，主分析联合参照）；③ **LD-only**（`LD ±0.1 SD`，3,680 成对结果与配对小提琴图）。**统计边界**：目标与对照子集分别拟合用于配对遗传力比较，不等同联合分区 S-LDSC | `01_server_pipelines/04_post_gwas_methods/04_ldak_sumher_matched_heritability.sh` + `04b_match_qtl_background_snps.py` + `07_ldak_matched_h2_violin_plot.ipynb` |
| 4 | GWAS–molQTL 共定位 | R `coloc.abf`（COJO 独立位点 ±1 Mb 切片）+ `fastENLOC`（`susie2enloc` + `-go -s 0.1` + 全基因组 Bayesian FDR / GRCP 汇总；代表案例：垂体 *FXYD1* isoQTL 与多羔 `PPH4 = 0.95`） | `01_server_pipelines/04_post_gwas_methods/01_colocalization_gwas_ieqtl.R` + `10_fastenloc_finemap_coloc.sh` + `10b_fastenloc_bayesian_fdr.py` |
| 5 | TWAS（S-PrediXcan / S-MultiXcan） | PredictDB elastic net 单组织 S-PrediXcan + 跨组织 S-MultiXcan（`--cutoff_condition_number 30`、`--keep_non_rsid`）；TWAS 汇总/比较/作图模块：[`twas/`](twas/README.md) | `01_server_pipelines/04_post_gwas_methods/11_twas_spredixcan_smultixcan.sh` |
| 6 | 跨群体精细定位（SuSiE / MESuSiE） | 单群体 SuSiE 与双群体联合精细定位 MESuSiE（自动等位基因对齐、局部样本 LD 矩阵与高 PIP 可信集分类）；注：SheepGTEx 主线未运行 SMR/HEIDI | `01_server_pipelines/04_post_gwas_methods/09_mesusie_multi_ancestry_finemap.R` |
