# 02_SheepEpimap｜绵羊多组织表观调控注释与跨物种遗传力富集

> **发表状态**：*Nature Genetics* 在审（并列第一作者；bioRxiv `10.64898/2026.08.22.746371`）。  
> **数据规模**：43 种成年组织、516 份 CUT&Tag/ATAC/RNA 数据集；本地衔接核心资产为 FAANG/SheepEpimap E5 活性增强子（`TSR_tissue_specific_E5_union.bed.gz`，坐标 `Oar_v4.0 / UCSC oviAri4`）。

## 1. 完整分析链（三大核心富集/注释分支，经 `02｜eQTL/ieQTL` 与 `12｜SheepGTEx` 双重核验）

| 分支 | 分析方法 | 关键参数与统计边界 | 本地 / 远端入口 |
| :---: | :--- | :--- | :--- |
| **分支 1** | **羊 GWAS × E5 全基因组循环平移置换（10,000 次）** | 观测统计量为命中 SNP 效应平方和，沿全基因组 SNP 序列循环平移 10,000 次输出经验 P 与 BH FDR。IAS 原批次 `20 × 53`，西农后续批次 `41 × 53`（另有全染色质状态置换分支） | 挂起 `ias`：`<hpc-cluster-root>`、`plot_perm_enrich_heatmap.R`；挂起 `xinong`：`<hpc-cluster-root>` |
| **分支 2** | **羊 E5 投影人类 × Pan-UKB 分层 LDSC（`43 × 152 = 6,536`）** | 绵羊 E5 投影至 hg38 → hg19，1000G Phase 3 EUR + 1 cM 窗口 + HapMap3 回归 SNP，每次与 `human baselineLD v2.2` 联合拟合（另有 custom-only 对照）。区分 Enrichment P 与条件回归系数 P；本批次解释人类性状遗传力 | 挂起 `ias`：`<hpc-cluster-root>`（对应 GitHub 私有仓 `sunxiangrong/genome_functional`） |
| **分支 3** | **GWAS–ieQTL 候选位点 E5 匹配背景与轨迹注释** | 严格 0/1-based 转换（`pos - 1` 对齐 0-based BED）；AF + TSS 距离匹配背景。**红线**：9 个 PPH3-high 位点直接重叠 E5 属**案例级调控注释证据**，全局 PPH3 vs PPH4 不显著，严禁宣称全局增强子富集 | 本地通用脚本：`01_server_pipelines/04_post_gwas_methods/03_enhancer_matched_background_enrichment.py` + Colab Notebook `02_e5_enhancer_matched_background.ipynb` |
