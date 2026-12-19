# 04_SheepGWAS_and_GoatWGS｜西农绵羊 GWAS 与 iAS/西农山羊 WGS 底座

> **定位**：为 SheepGTEx、SheepEpimap 与 SheepCA 提供上游基因型、群体结构与 GWAS 汇总统计输入。

## 1. 山羊 WGS 与基因型填充（经 `09｜iAS WGS` Codex 核验）
- **完整链条（31 条染色体，ARS1）**：ENA manifest → Aspera/FTP 下载与逐文件 MD5 → `fastp` → `BWA-MEM` → 坐标排序 → `GATK MarkDuplicates` → 分染色体 `HaplotypeCaller -ERC GVCF` → `GenomicsDBImport` / `GenotypeGVCFs` → `bcftools` 质控 → **两条独立填充路线**：
  - **GLIMPSE2**：用于低深度 BAM/CRAM（分块 → phase → ligate → QC）；
  - **Beagle**：用于已有 VCF（`bcftools norm` → `conform-gt` → phase/impute → QC）。
- **本地权威脚本**：
  - `<project:ias-wgs>/scripts/public_wgs_gvcf/{00_build_download_manifest.sh..06_repair_md5_failures.sbatch}`
  - `<project:ias-wgs>/scripts/setup_batch_gdb_joint_xinong.sh`、`scripts/qc/`、`scripts/imputation/{glimpse2,beagle}/`
  - 通用参数化模板已抽离至 `01_server_pipelines/01_wgs_variant_calling/`。
- **挂起核验**：福建地方山羊 70 样本×31 染色体拼接（`ias_concat_final_vcf.sh`）及西农 226 样本联合分型最终验收状态待连 `ias` / `xinong` 核实；`submit_89_sra_bwa_all_v2..v6.sh` 等调试脚本已列为挂起归档候选。

## 2. 西农绵羊 GWAS 与 SNP 表型预测（`08｜西农 GWAS`）
- **核心规模**：8 批次联合 PCA（2,221 只羊；LD 剪枝前 5,619,883 SNP，剪枝后 220,464 SNP）；6 大类性状、149 次最终校正 GWAS 运行；历史 COJO ±1 Mb 汇总 2,236 位点；GWAS → scPagwas 71 性状全链追踪（67 匹配到位点目录，4 个 `MISSING_LOCUS` 待远端核验）。
- **本地权威脚本**：
  - 总览图包：`<project:xinong-gwas-results>/scripts/make_publication_gwas_overview_figures.py`（`POP-01`）
  - SNP 表型预测验证报告：`<project:xinong-gwas-results>/make_ml_report_revised.py`（`ML-01`；回归 279 样本 CV $R^2=0.605$，分类 140 样本 CV AUC 0.97 / F1 0.90）
  - 通用作图已抽离至 Colab Notebook `01_population_pca_and_cohort_overview.ipynb` 与 `05_ml_regression_roc_confusion_matrix.ipynb`。
