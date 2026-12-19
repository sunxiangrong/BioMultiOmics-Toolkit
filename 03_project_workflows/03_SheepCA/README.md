# 03_SheepCA｜绵羊单细胞图谱、细胞类型互作 ieQTL 与跨物种疾病映射

> **项目状态**：在研待投稿；已于 **VIBE 2026** 国际会议进行海报展示（`<manuscript-archive>`）。  
> **数据规模**：146.6 万细胞/细胞核、42 种组织、129 种细胞类型；980 条显著 ieQTL、879 个唯一 ieGenes、949 个唯一 lead 变异、35 个组织–细胞类型对；15 个跨物种疾病性状映射。

## 1. 三条核心分析主线（经 `02｜eQTL/ieQTL` Codex 与 `sheepca-genetics-public-code` 核验）

### 主线 A：细胞类型互作 ieQTL（Fig. 5 及补充图）
1. **DWLS 细胞比例去卷积**：基于 `solveDampenedWLS`，输入 36 组织 × 样本（6,405 样本行）。
   - **待核冲突（已挂起 `xinong`）**：当前作图指向 `04.summary/12.relaxed_tpm_q001`，但远端 README 曾将 `strict` 标为正式、`relaxed` 标为 legacy，连 `xinong` 后必须首要核对 `interaction_to_iegene_6branches_overall.tsv`。
2. **OmiGA 基因型 × 细胞比例交互模型**：
   - **口径红线**：此为 bulk 去卷积交互 ieQTL，**不是** direct single-cell eQTL；本地 `Source_19` 缺少 gene-level OmiGA q/p 值，严禁用 nominal SNP p 值替代 gene-level q value。
3. **Bulk eQTL–ieQTL 比较与共定位**：`Source_21` 收录 645 条同基因比较（`PPH4 ≥ 0.8` 占 138 条）；GWAS–ieQTL coloc 入口为 `scripts/gwas_ieqtl_coloc.R`（已通用化至 `01_server_pipelines/04_post_gwas_methods/01_colocalization_gwas_ieqtl.R`）。
4. **权威作图目录**：`<project:sheepgtex-eqtl-ieqtl>/figure_assembly_assets/FINAL_iEQTL_supplementary/`（UpSet、相关性热图、检出率图）；Circos 推荐 `scripts/plot_gene_level_ieqtl_circos_system_symbols.R`（`v2/v3` 已淘汰）。

### 主线 B：绵羊复杂性状单细胞定位（Fig. 6）
- 羊 GWAS → 谱系/组织/细胞定位（**scPagwas**）→ PCC 候选基因排序（`00_rank_candidate_contexts.py`）→ KEGG 通路与代表性虚拟扰动。
- 本地权威图脚本见 `bio-scripts/FIGURE_LIBRARY/figure_manifest.tsv` 中 `SC-05`~`SC-07`；上游 scPagwas 主运行、KEGG 生成与虚拟敲除脚本挂起在 `xinong`。

### 主线 C：人类疾病跨物种单细胞映射（Fig. 8）
- 人类疾病 GWAS → 500 kb 位点窗口（`00_prepare_500kb_gwas_loci.py`）→ Seurat 分组均值导出（`02_export_seurat_group_mean.R`）→ 人羊 1:1 直系同源表达桥接（`03_cross_species_scrna_bridge.py`）→ 银屑病 / 特应性皮炎 / 哮喘保守案例分析（`SC-08`~`SC-12`）。

## 2. 公开代码候选包
- 已整理独立发布候选仓：`https://github.com/sunxiangrong/SheepCellAtlas/`（30 个步骤中 14 项已纳入、4 项已适配，其余上游挂起于 `PENDING_SERVER_AUDIT.md`）。
