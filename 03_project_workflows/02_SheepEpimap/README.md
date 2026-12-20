# 02_SheepEpimap｜绵羊多组织表观调控注释与跨物种遗传力富集

> **发表状态**：*Nature Genetics* 在审（并列第一作者、共同通讯作者；bioRxiv `10.64898/2026.08.22.746371`）。  
> **数据规模**：43 种成年组织、516 份 CUT&Tag/ATAC/RNA 数据集；核心调控资产为 FAANG/SheepEpimap E5 活性增强子（`Oar_v4.0 / UCSC oviAri4`）及全染色质状态注释（`E1–E11`）。

![SheepEpimap Fig. 1 graphical overview](../../assets/sheep_epimap_fig1.jpg)
*Fig. 1（引自 CC-BY [bioRxiv 预印本](https://doi.org/10.64898/2026.08.22.746371)）：43 种成年组织 / 11 大器官系统（516 份 CUT&Tag、ATAC-seq 与 RNA-seq）、染色质状态、ChromBPNet 调控网络与跨物种遗传力富集全景。*

本项目的富集与注释方法作为 multi-omics 方法的一部分统一维护（含 post-GWAS 分析）；上游数据处理见工具箱数据处理层 [`01_server_pipelines/`](../../01_server_pipelines/README.md)。

**代码入口**：跨物种调控注释与 LDSC 准备见 [`genome_functional/`](genome_functional/README.zh.md)（英文说明见 [`genome_functional/SOURCE_README.md`](genome_functional/SOURCE_README.md)，方法见 [`genome_functional/docs/ldsc_workflow.md`](genome_functional/docs/ldsc_workflow.md)）；官方 LDSC 分层遗传力富集（含 0-based BED → 1-based BIM 无 1-bp 偏移的 `.annot.gz` 构建）见 [`01_server_pipelines/04_post_gwas_methods/12_official_sldsc_baseline_pipeline.sh`](../../01_server_pipelines/04_post_gwas_methods/12_official_sldsc_baseline_pipeline.sh) 与 [`12b_build_and_summarize_sldsc.py`](../../01_server_pipelines/04_post_gwas_methods/12b_build_and_summarize_sldsc.py)。旧的 `build_sheep_custom_ldsc_annots.py` 已 superseded，不再随仓分发，请勿使用其 1-bp 偏移的注释构建逻辑。

## 1. 三大核心富集/注释分支

| 分支 | 分析方法 | 关键参数与统计边界 | 对应公开工具箱模块 |
| :---: | :--- | :--- | :--- |
| **分支 1** | **羊 GWAS × E5 / 全染色质状态循环平移置换（10,000 次）** | 观测统计量为命中 SNP 效应平方和（或 $-\log_{10}P$ / $\chi^2$），沿全基因组 SNP 序列循环平移 10,000 次输出经验 $P$ 与全局 BH-FDR（涵盖 `20 × 53` 与 `41 × 53` 批次及 `E1–E11` 全状态比较；严格执行 `1-based GWAS BP -> 0-based BED` 的 `-1` 转换） | `01_server_pipelines/04_post_gwas_methods/05_e5_circular_shift_permutation.py` |
| **分支 2** | **羊 E5 投影人类 × Pan-UKB 官方分层 LDSC（`43 × 152 = 6,536`）** | 绵羊 E5 投影至 hg38 → hg19（0-based BED 严格以 `BP - 1` 对齐 1000G Phase 3 EUR 1-based `.bim`），1 cM 窗口 + HapMap3 回归 SNP，调用**官方 Bulik `ldsc.py`** 每次与 `human baselineLD v2.2` 联合拟合（含 custom-only 对照）。同时汇报边际 `Enrichment P` 与条件回归系数 `Coefficient z-score (τ*)` 并做 BH-FDR；解释进化保守调控区在人类复杂性状中的遗传力贡献 | `01_server_pipelines/04_post_gwas_methods/12_official_sldsc_baseline_pipeline.sh` + `12b_build_and_summarize_sldsc.py` |
| **分支 3** | **GWAS–ieQTL 候选位点 E5 匹配背景与轨迹注释** | 严格 0/1-based 转换（`pos - 1` 对齐 0-based BED）；AF + TSS 距离匹配背景 + Wilson 95% CI。**统计边界**：9 个 PPH3-high 位点直接重叠 E5 属**案例级调控注释证据**，全局 PPH3 vs PPH4 差异不显著，不宣称全局增强子富集 | `01_server_pipelines/04_post_gwas_methods/03_enhancer_matched_background_enrichment.py` + `02_e5_enhancer_matched_background.ipynb` |
