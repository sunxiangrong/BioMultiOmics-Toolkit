# 03_SheepCA｜绵羊单细胞图谱、细胞类型互作 ieQTL 与跨物种疾病映射

> **作者**：Zhang, X., Sun, X. (co-first, 2nd listed) et al.；已于 **VIBE 2026** 进行海报展示。  
> **数据规模**：146.6 万细胞/细胞核、42 种组织、129 种细胞类型；正式采用 **`12.relaxed_tpm_q001`** 口径（980 条显著 ieQTL、879 个唯一 ieGenes、949 个唯一 lead 变异、35 个有显著信号的组织–细胞类型对 / 覆盖 19 种组织）；15 个复杂/跨物种疾病性状映射。

> **主图占位**：SheepCA 概览示意图（schematic forthcoming）将置于此处，涵盖单细胞图谱、细胞类型互作 ieQTL 与跨物种性状映射。*Overview schematic forthcoming.*

本项目的性状映射方法作为 multi-omics 方法的一部分统一维护（含 post-GWAS 分析）；上游数据处理见工具箱数据处理层 `01_server_pipelines/`。

## 1. 三条核心分析主线

### 主线 A：细胞类型互作 ieQTL（Fig. 5 及补充图）
1. **DWLS 细胞比例去卷积**：从单细胞 Seurat 图谱构建 MAST 特征矩阵，基于 `solveDampenedWLS` 对 36 组织 Bulk TPM 表达矩阵（6,405 样本行）估计细胞组分比例（对应模块：`06b_dwls_deconvolution_from_seurat.R`）。
2. **OmiGA 基因型 × 细胞比例交互模型（正式定稿分支：`12.relaxed_tpm_q001`）**：
   - 采用双精度 `--normalized-interaction --force-double-precision` 拟合 cis 交互效应（对应模块：`06_ieqtl_dwls_and_omiga_driver.sh`，同时保留 `strict` 分支作为敏感性对照）；
   - **口径边界**：此为 bulk 去卷积交互 ieQTL，**不是** direct single-cell eQTL；基因层显著性取自 OmiGA 输出 `*.cis_qtl.iegene.txt.gz` 的 `pval_g2_acat` 与 `qval_g2`，不用单 SNP 名义 `pval_g2` 替代。
3. **Bulk eQTL–ieQTL 与 GWAS–ieQTL 共定位**：645 条同基因 bulk–ieQTL 比较（`PPH4 ≥ 0.8` 占 138 条）；GWAS–ieQTL 共定位与三轨联合区域可视化分别对应 `01_colocalization_gwas_ieqtl.R` 与 `06_gwas_bulk_ieqtl_joint_locus_plot.ipynb`。

### 主线 B：绵羊复杂性状单细胞定位（Fig. 6）
- 羊 Meta-GWAS COJO ±1 Mb 位点 → 单细胞分层下采样（`07_scpagwas_cell_trait_mapping.py`）→ **scPagwas** 谱系/组织/细胞定位 → 8 大细胞谱系分层 FDR 点图（`08_scrna_lineage_trait_fdr_dotplot.ipynb`）→ PCC 候选基因排序与 KEGG 通路分析。

### 主线 C：人类疾病跨物种单细胞映射（Fig. 8）
- 人类疾病 GWAS 500 kb 位点窗口 → Seurat 分组均值导出（`02_export_seurat_group_mean.R`）→ 人–羊 1:1 直系同源表达桥接（`03_cross_species_scrna_bridge.py` + `03_cross_species_scrna_expression_bridge.ipynb`）→ 银屑病 / 特应性皮炎 / 哮喘跨物种细胞保守性验证。

## 2. 公开专仓互链
- 独立专仓：`https://github.com/sunxiangrong/SheepCellAtlas/`
