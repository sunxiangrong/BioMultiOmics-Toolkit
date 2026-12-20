# 04_SheepGWAS_and_GoatWGS｜西农绵羊 GWAS 与 iAS/西农山羊 WGS 底座

> **定位**：为 SheepGTEx、SheepEpimap 与 SheepCA 提供上游基因型、群体结构与 GWAS 汇总统计输入。

## 1. 山羊 WGS 与基因型填充（已完成 `09｜iAS WGS` 本地 + `ias` 集群双轮核验）
- **完整链条（31 条染色体：`chr1–29` + `chrX1` + `chrX2`，ARS1）**：ENA manifest → Aspera/FTP 断点续传与逐文件 ENA MD5 门控（`download_ena_ascp_resilient.sh`）→ `fastp` → `BWA-MEM` → 坐标排序 → `GATK MarkDuplicates` → 分染色体 `HaplotypeCaller -ERC GVCF` → `GenomicsDBImport` / `GenotypeGVCFs` → `bcftools` 质控与全基因组拼接 → **两条独立填充路线**：
  - **GLIMPSE2**：用于低深度 BAM/CRAM（分块 → phase → ligate → QC）；
  - **Beagle**：用于已有 VCF（`bcftools norm` → `conform-gt` → phase/impute → QC）。
- **已核验状态与对应模块**：
  - 地方山羊 70 样本 × 31 染色体全套拼接产物（`filtered / marked / raw` 全染色体 VCF、`.tbi` 索引、70 样本清单与 MD5）已在 `ias` 核验齐备；公开 WGS 批次 `118 / 122` 个样本运行（`3,658` 份分染色体 GVCF）已完成；
  - 通用参数化流水线：`01_server_pipelines/01_wgs_variant_calling/01_wgs_gatk4_gvcf_and_joint_calling.sh` 与 `02_imputation_glimpse2_and_beagle.sh`。

## 2. 西农绵羊 GWAS、Meta-GWAS 与 SNP 表型预测（已完成 `08｜西农 GWAS` 本地 + `xinong` 双轮核验）
- **核心规模**：
  - 联合群体结构：8 批次联合 PCA（2,221 只羊；PLINK `--indep-pairwise 50 5 0.2 --pca 20`，剪枝前 5,619,883 共享 SNP，剪枝后 220,464 SNP）；
  - GWAS 与位点汇总：6 大类精选目标性状、149 次校正后批次 GWAS 运行；COJO + ±1 Mb 归并后汇总 2,236 个全基因组候选区域，衔接下游 `scPagwas` 与 `SheepGTEx coloc`（未纳入终版 Meta/locus 的个别历史表型属按研究设计主动筛选，无需额外追查）。
- **四段式标准计算主线（对应 `01_server_pipelines/03_gwas_and_meta/`）**：
  1. **单批次混合线性模型（GCTA `--mlma`）**：分染色体 `MAF >= 0.01` bfile + 合并 GRM + 前 2 主成分（`qcovar_pc2`）运行 `gcta64 --mlma`，标准化为 METAL 输入；
  2. **跨批次逆方差荟萃（METAL）**：`SCHEME STDERR` + `AVERAGEFREQ ON` + `MINMAXFREQ ON` + `ANALYZE HETEROGENEITY`；
  3. **条件独立信号与候选区间（GCTA COJO + ±1 Mb 归并）**：`gcta64 --cojo-slct --cojo-p 1e-5` 并将独立 lead SNP 两侧 ±1 Mb（1-based 闭区间）归并为 `genomic_loci.tsv`（三步统一封装于 `03_gcta_mlma_metal_cojo_pipeline.sh`）；
  4. **可视化与预测验证**：
     - 全基因组曼哈顿/QQ 图：`02_gwas_manhattan_qq_cmplot.R`（兼容分染色体 GCTA 与单文件 METAL `MarkerName`/`P-value`）；
     - 群体概览与局部区域图：`01_population_pca_and_cohort_overview.ipynb`、`03_regional_locus_ld_and_coloc_plot.ipynb`、`06_gwas_bulk_ieqtl_joint_locus_plot.ipynb`；
     - SNP 表型预测验证：回归 279 样本 CV $R^2=0.605$，分类 140 样本 CV AUC 0.97 / F1 0.90（对应 `05_ml_regression_roc_confusion_matrix.ipynb`）。
