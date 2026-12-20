# BioMultiOmics Toolkit

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Academic Homepage](https://img.shields.io/badge/Homepage-sunxiangrong.github.io-17324D)](https://sunxiangrong.github.io)
[![Colab Ready](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/06_gwas_bulk_ieqtl_joint_locus_plot.ipynb)

English | [中文说明](#中文说明)

A reusable toolkit for **animal genomics, transcriptomics / single-cell,
GWAS and multi-omics trait interpretation** by Xiangrong Sun (CAAS &
University College Dublin joint PhD candidate, expected Sep 2028). It
consolidates the analysis code behind three sheep regulatory-atlas projects —
**SheepGTEx** (multi-tissue molQTL), **SheepEpimap**
(multi-tissue epigenomic annotation)
and **SheepCA** (single-cell atlas; Zhang, X.\*, **Sun, X.\*** — second co-first author — et al.) — and has been validated for cross-species transfer in cattle
(bovine tuberculosis, bTB) and goat cohorts.

The repository follows the three parts of the research programme:

1. **Regulatory atlases** — reusable code and tools from SheepGTEx /
   SheepEpimap / SheepCA. The pipelines in `01_server_pipelines/` are the
   **data-processing layer** (WGS variant calling and imputation,
   RNA-seq/scRNA-seq preprocessing, GWAS/METAL/COJO) that produces the
   analysis-ready inputs for the atlases and methods below.
2. **Multi-omics methods and applications** — the maintained methods that
   connect the atlases to complex traits: 12 method groups including
   GWAS–molQTL colocalisation (coloc, fastENLOC), TWAS, MashR, MESuSiE,
   LDAK/SumHer, S-LDSC and scPagwas, plus 12 Colab-ready notebooks
   (8 shared plotting templates + 4 analysis notebooks, all runnable with
   `DEMO_MODE=True` on simulated data) and end-to-end project workflow maps.
   Post-GWAS analysis is maintained as part of this multi-omics methods
   work; its applications include interpreting
   Australian sheep GWAS with the sheep multi-omics resources during a Feb–May 2027
   (~3 months) visiting research stay at Agriculture Victoria (DEECA), Australia (see
   [`03_project_workflows/06_Australia_MultiOmics_and_DL_Fusion/`](03_project_workflows/06_Australia_MultiOmics_and_DL_Fusion/README.md)).
   The SheepGTEx TWAS module, formerly the standalone `sheep-twas`
   repository, is now part of the SheepGTEx project at
   [`03_project_workflows/01_SheepGTEx/twas/`](03_project_workflows/01_SheepGTEx/twas/README.md).
3. **Multi-omics fusion modelling** — the longer-term direction the atlas and
   methods work builds towards: an end-to-end multi-omics deep-learning
   fusion model with biological priors in latent space — developing towards that end-to-end model.

## Project entry points

- **[SheepGTEx](03_project_workflows/01_SheepGTEx/README.md)** — multi-tissue
  molQTL atlas (*Nature Genetics*, 2026, published; **X. Sun\***, co-first author). My
  contribution centred on annotating GWAS loci for the 34 complex traits
  with molecular-QTL evidence and on GWAS–molQTL integration
  (colocalisation and TWAS-based prioritisation); the TWAS module is
  maintained within this project. The article's Fig. 1 graphical summary is
  in the [published paper / preprint](https://doi.org/10.1101/2025.11.03.686346);
  panel (a) of the showcase below is the colocalisation view used for trait
  annotation.
- **[SheepEpimap](03_project_workflows/02_SheepEpimap/README.md)** —
  multi-tissue epigenomic atlas ([bioRxiv preprint](https://doi.org/10.64898/2026.08.22.746371),
  under review at *Nature Genetics*; **X. Sun\*†**, co-first author and co-corresponding author):
  43 tissues, 516 epigenomic profiles, enhancer permutation enrichment and
  cross-species partitioned heritability (`S-LDSC`).
- **[SheepCA](03_project_workflows/03_SheepCA/README.md)** — single-cell
  atlas (manuscript in preparation; VIBE 2026 poster; X. Zhang\*, **X. Sun\***, second co-first author);
  public code is in [`SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas).

*\* Equal contribution (co-first authors) · † Corresponding author (co-corresponding author where marked).*

![Toolkit Representative Plots](assets/toolkit_showcase.png)
*Representative plotting templates (generated in one click from built-in `DEMO_MODE=True` simulated data): **(a)** three-track joint regional association plot across GWAS, bulk molQTL and cell-interaction ieQTL; **(b)** paired heritability differences ($\Delta h^2$) for 7 molQTL modalities vs matched controls; **(c)** `scPagwas` complex-trait enrichment across 8 cell lineages.*

| Directory | Environment | Contents |
| :--- | :--- | :--- |
| **[`01_server_pipelines/`](01_server_pipelines/README.md)** | Linux HPC (SLURM / LSF / jsub) | **Data-processing layer**: 24 curated pipeline scripts (Shell / R / Python) for variant calling, RNA-seq/scRNA-seq preprocessing, GWAS/meta-analysis and the maintained multi-omics methods, plus the archived [`wgs_rnaseq_workflows/`](01_server_pipelines/wgs_rnaseq_workflows/SOURCE_README.md) Snakemake workflows |
| **[`02_interactive_notebooks/`](02_interactive_notebooks/README.md)** | Google Colab / JupyterLab | 8 plotting templates + 4 analysis notebooks |
| **[`03_project_workflows/`](03_project_workflows/README.md)** | Per project | SheepGTEx (incl. TWAS module) / SheepEpimap / SheepCA / SheepGWAS & Goat WGS / Cattle bTB / Australia multi-omics application & DL fusion |

**Related repositories:** [`SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas)
(public SheepCA genetics code) · [`bio-plotting`](https://github.com/sunxiangrong/bio-plotting)
(publication figure catalog & QA guide) · [Academic homepage](https://sunxiangrong.github.io)

**Contact:** [xiangrong.sun@ucdconnect.ie](mailto:xiangrong.sun@ucdconnect.ie) · **GitHub:** [github.com/sunxiangrong](https://github.com/sunxiangrong)

---

<details>
<summary><strong>中文说明 (Chinese documentation)</strong> — click to expand</summary>


> 一套面向人类阅读、GitHub 展示与跨端复用的**动物基因组学、转录组/单细胞、GWAS 与多组学性状解读工具集**。
> 以**绵羊（Sheep）**多组织/单细胞图谱研究（`SheepGTEx` / `SheepEpimap` / `SheepCA`）为核心沉淀，并已在**奶牛（Cattle bTB）**与**山羊（Goat WGS）**队列验证跨物种可迁移性。
> 三个部分：①调控图谱（SheepGTEx/SheepEpimap/SheepCA）代码固定为可复用工具；②multi-omics 方法维护与应用——post-GWAS 分析归入此部分，应用包括 2027 年 DEECA 澳洲羊 GWAS 解读；③multi-omics 深度学习融合模型（未来方向，developing towards an end-to-end model）。`01_server_pipelines/` 为数据处理层。

## 全链路分析架构

```mermaid
flowchart LR
    S1["1. 基因组学 WGS<br/>fastp → BWA → GATK4 → GLIMPSE2/Beagle"]
    S2["2. 转录组 & 单细胞<br/>STAR 2-pass / ASE / Seurat / Scanpy"]
    S3["3. 群体结构与 Meta-GWAS<br/>PCA/QC → PLINK/GCTA/REGENIE/LDAK → METAL/COJO"]
    S4["4. Multi-omics 方法与应用（含 post-GWAS）<br/>coloc / fastENLOC / TWAS / MashR / MESuSiE / SuSiE / LDAK / E5 / scPagwas"]
    S5["5. 交互分析与发表级出图<br/>12 套 Colab / Jupyter 通用作图与证据审计"]
    S1 --> S3
    S1 --> S4
    S2 --> S4
    S3 --> S4
    S4 --> S5
```

---

## 目录导航（双轨分离设计）

本项目严格区分**服务器端大规模数据处理**与**交互式分析/发表级作图**：

| 目录 | 适用运行环境 | 核心定位 |
| :--- | :--- | :--- |
| **[`01_server_pipelines/`](01_server_pipelines/README.md)** | Linux HPC（SLURM / LSF / jsub） | **数据处理层**：24 个精选脚本，覆盖变异检测、基因型填充、RNA-seq/scRNA-seq 预处理、GWAS/METAL/COJO 及维护中的 12 组 multi-omics 方法（Shell / R / Python），另含归档的 [`wgs_rnaseq_workflows/`](01_server_pipelines/wgs_rnaseq_workflows/SOURCE_README.md) Snakemake 流程 |
| **[`02_interactive_notebooks/`](02_interactive_notebooks/README.md)** | Google Colab / JupyterLab | 8 套跨项目通用发表级作图模板（文件名即图型）+ 4 套专题交互分析 Notebook（`.ipynb`，全部支持 `DEMO_MODE=True/False`） |
| **[`03_project_workflows/`](03_project_workflows/README.md)** | 按具体课题组织 | **SheepGTEx / SheepEpimap / SheepCA / SheepGWAS & Goat WGS / Cattle bTB / Multi-Omics DL** 六大课题端到端流程与统计边界 |

---

## 一键在 Google Colab 体验代表性绘图模板

| 模板 | 图型定位 | 一键运行 |
| :--- | :--- | :---: |
| `06_gwas_bulk_ieqtl_joint_locus_plot.ipynb` | 三轨联合区域关联图（GWAS + bulk molQTL + ieQTL + LD $r^2$） | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/06_gwas_bulk_ieqtl_joint_locus_plot.ipynb) |
| `07_ldak_matched_h2_violin_plot.ipynb` | 7 类分子 QTL vs 匹配对照配对遗传力（$\Delta h^2$）小提琴图 | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/07_ldak_matched_h2_violin_plot.ipynb) |
| `08_scrna_lineage_trait_fdr_dotplot.ipynb` | 单细胞 8 大谱系 × 细胞类型复杂性状富集图（`scPagwas`） | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/08_scrna_lineage_trait_fdr_dotplot.ipynb) |
| `02_manhattan_and_qq_plot.ipynb` | 跨物种参数化曼哈顿图 + QQ 图 + $\lambda_{GC}$ | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/02_manhattan_and_qq_plot.ipynb) |

---

## 工程与代码规范

1. **双语注释标准**：每个脚本/Notebook 顶部均有完整的**中文总览注释**（做什么、关键参数清单、注意事项/踩坑提示、输入输出契约），代码内部穿插**英文行内注释**。
2. **参数化与零硬编码**：所有物种染色体数（绵羊 26 / 牛与山羊 29 / 人 22）、文件路径、随机种子均已参数化，不包含任何个人服务器路径或敏感凭据。
3. **生信防御底线**：
   - 严格区分 **0-based half-open（BED）** 与 **1-based closed（VCF / GTF / BIM）** 坐标转换；
   - 大文件读取采用列裁剪或分块流式读取（`chunksize` / `fread(select=...)`）；
   - 所有批量检验显式执行多重检验校正（BH-FDR / Bonferroni / 全基因组 Bayesian FDR），随机过程固定随机种子。

</details>

---

## Related Public Repositories & Homepage

- **Academic Homepage** — [https://sunxiangrong.github.io](https://sunxiangrong.github.io)
- **[`sunxiangrong/SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas)** — Public analysis code for the Sheep Cell Atlas (`SheepCA`): cell-type interaction eQTLs (`ieQTL`), complex-trait cell mapping (`scPagwas`), and cross-species disease analysis.
- **[`sunxiangrong/bio-plotting`](https://github.com/sunxiangrong/bio-plotting)** — Publication figure catalog (28 figure types), statistical QA checklists, and CLI search helper.
- **SheepGTEx project (incl. TWAS module)** — [`03_project_workflows/01_SheepGTEx/`](03_project_workflows/01_SheepGTEx/README.md): trait-locus annotation and GWAS–molQTL integration, including multi-tissue TWAS (`S-PrediXcan` / `S-MultiXcan`) summarisation, fair benchmarking and TWAS × coloc UpSet workflows (TWAS formerly the standalone `sheep-twas` repository, now merged into this project).
- **GitHub profile** — [github.com/sunxiangrong](https://github.com/sunxiangrong)

**Contact:** [xiangrong.sun@ucdconnect.ie](mailto:xiangrong.sun@ucdconnect.ie) · **GitHub:** [github.com/sunxiangrong](https://github.com/sunxiangrong)

— Xiangrong
