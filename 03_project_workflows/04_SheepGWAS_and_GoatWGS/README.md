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

## 2. 西农绵羊 GWAS、Meta-GWAS 与 SNP 表型预测（经 `08｜西农 GWAS` 本地 + 远端双核验）
- **核心规模**：
  - 联合群体结构：8 批次联合 PCA（2,221 只羊；PLINK `--indep-pairwise 50 5 0.2 --pca 20`，剪枝前 5,619,883 共享 SNP，剪枝后 220,464 SNP）；
  - GWAS 与位点汇总：6 大类性状、149 次校正后批次 GWAS 运行；COJO + ±1 Mb 合并后汇总 2,236 个全基因组候选区域；
  - 下游衔接：GWAS → COJO ±1 Mb locus → `scPagwas` / `SheepGTEx coloc` 全链追踪（71 性状中 67 个已匹配位点目录；`BLHR`、`DBL`、`MLS_rint`、`TLWR` 4 个性状在当前终版 Meta manifest / `.tbl` / `genomic_loci.tsv` 路径缺失，列为待溯源项，不可直接判定为无遗传关联）。
- **四段式标准计算主线（已抽离通用模板至 `01_server_pipelines/03_gwas_and_meta/`）**：
  1. **单批次混合线性模型（GCTA `--mlma`）**：分染色体 `MAF >= 0.01` bfile + 合并 GRM + 前 2 主成分（`qcovar_pc2`）运行 `gcta64 --mlma`，按批次单性状 Bonferroni（`0.05 / M`）质控后标准化为 METAL 输入；
  2. **跨批次逆方差荟萃（METAL）**：`SCHEME STDERR` + `AVERAGEFREQ ON` + `MINMAXFREQ ON` + `ANALYZE HETEROGENEITY` 生成 `*.tbl`；
  3. **条件独立信号与候选区间（GCTA COJO + ±1 Mb 归并）**：按染色体转为 `.ma`，运行 `gcta64 --cojo-slct --cojo-p 1e-5`（区域构建阈值，不等同全基因组显著线），将独立 lead SNP 两侧 ±1 Mb（1-based 闭区间）归并为 `genomic_loci.tsv`；
  4. **可视化与预测验证**：
     - 全基因组曼哈顿/QQ 图：`02_gwas_manhattan_qq_cmplot.R`（兼容分染色体 GCTA 与单文件 METAL `MarkerName`/`P-value`，支持 `5e-8` / `1e-5` / `0.05/M` 阈值配置）；
     - 总体群体概览与表型重处理汇总图：`make_publication_gwas_overview_figures.py`（对应通用模板 `01_population_pca_and_cohort_overview.ipynb`）；
     - 局部 PLINK LD 区域关联图：对应通用模板 `03_regional_locus_ld_and_coloc_plot.ipynb` 与三轨版 `06_gwas_bulk_ieqtl_joint_locus_plot.ipynb`；
     - SNP 表型预测验证：`make_ml_report_revised.py`（回归 279 样本 CV $R^2=0.605$，分类 140 样本 CV AUC 0.97 / F1 0.90；对应通用模板 `05_ml_regression_roc_confusion_matrix.ipynb`）。
- **待补核项**：候选基因自动化注释与优先级排序规则须先明确参考基因组注释版本与多证据合并权重后再抽象为独立通用脚本；原始表型离群值直方图目录待与汇总图包建立索引映射。
