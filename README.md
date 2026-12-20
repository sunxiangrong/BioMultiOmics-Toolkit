# BioMultiOmics Toolkit

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Academic Homepage](https://img.shields.io/badge/Homepage-sunxiangrong.github.io-17324D)](https://sunxiangrong.github.io)
[![Colab Ready](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sunxiangrong/BioMultiOmics-Toolkit/blob/main/02_interactive_notebooks/01_shared_plotting_templates/06_gwas_bulk_ieqtl_joint_locus_plot.ipynb)

English | [中文说明](#中文说明)

A reusable toolkit for **animal genomics, transcriptomics / single-cell, GWAS and post-GWAS multi-omics** by Xiangrong Sun (CAAS & University College
Dublin joint PhD candidate, expected Sep 2028). It consolidates the analysis
code behind three sheep regulatory-atlas projects — **SheepGTEx**
(multi-tissue molQTL), **SheepEpimap** (multi-tissue epigenomic annotation)
and **SheepCA** (single-cell atlas; Zhang, X., Sun, X. (co-first, 2nd listed)
et al.) — and has been validated for cross-species transfer in cattle
(bovine tuberculosis, bTB) and goat cohorts.

The repository follows the three threads of the research programme:

1. **Established atlas analyses** — fixed, reusable code and tools from
   SheepGTEx / SheepCA / SheepEpimap: 24 HPC pipeline scripts (WGS variant
   calling and imputation, RNA-seq/scRNA-seq preprocessing, GWAS/METAL/COJO,
   and 12 post-GWAS method groups including coloc, fastENLOC, TWAS, MashR,
   MESuSiE, LDAK/SumHer, S-LDSC and scPagwas), 12 Colab-ready notebooks
   (8 shared plotting templates + 4 analysis notebooks, all runnable with
   `DEMO_MODE=True` on simulated data), and end-to-end project workflow maps.
   The SheepGTEx TWAS summarisation/benchmarking module lives in
   [`03_project_workflows/01_SheepGTEx/twas/`](03_project_workflows/01_SheepGTEx/twas/README.md).
2. **Post-GWAS integration** — applying the sheep multi-omics resources to
   Australian sheep GWAS during a 2027 visiting research stay at DEECA
   (Victoria, Australia); see
   [`03_project_workflows/06_Australia_MultiOmics_and_DL_Fusion/`](03_project_workflows/06_Australia_MultiOmics_and_DL_Fusion/README.md).
3. **Multi-omics fusion modelling** — the longer-term direction the atlas and
   post-GWAS work builds towards: an end-to-end multi-omics deep-learning
   fusion model with biological priors in latent space (developing towards).

![Toolkit Representative Plots](assets/toolkit_showcase.png)
*Representative plotting templates (generated in one click from built-in `DEMO_MODE=True` simulated data): **(a)** three-track joint regional association plot across GWAS, bulk molQTL and cell-interaction ieQTL; **(b)** paired heritability differences ($\Delta h^2$) for 7 molQTL modalities vs matched controls; **(c)** `scPagwas` complex-trait enrichment across 8 cell lineages.*

| Directory | Environment | Contents |
| :--- | :--- | :--- |
| **[`01_server_pipelines/`](01_server_pipelines/README.md)** | Linux HPC (SLURM / LSF / jsub) | 24 reusable pipeline scripts in Shell / R / Python |
| **[`02_interactive_notebooks/`](02_interactive_notebooks/README.md)** | Google Colab / JupyterLab | 8 plotting templates + 4 analysis notebooks |
| **[`03_project_workflows/`](03_project_workflows/README.md)** | Per project | SheepGTEx (incl. TWAS module) / SheepEpimap / SheepCA / SheepGWAS & Goat WGS / Cattle bTB / Australia post-GWAS & DL fusion |

**Related repositories:** [`SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas)
(public SheepCA genetics code) · [Academic homepage](https://sunxiangrong.github.io)

**Contact:** xiangrong.sun@ucdconnect.ie · sxr3339856719@gmail.com

---

## 中文说明

> 一套面向人类阅读、GitHub 展示与跨端复用的**动物基因组学、转录组/单细胞、GWAS 与 Post-GWAS 多组学分析工具集**。
> 以**绵羊（Sheep）**多组织/单细胞图谱研究（`SheepGTEx` / `SheepEpimap` / `SheepCA`）为核心主线沉淀，并已在**奶牛（Cattle bTB）**与**山羊（Goat WGS）**队列验证跨物种可迁移性。
> 三条主线：①已有图谱分析固定为可复用代码与工具（SheepGTEx/SheepCA/SheepEpimap）；②post-GWAS 整合（2027 年 DEECA 澳洲访问研究）；③multi-omics 深度学习融合模型（未来方向，developing towards）。

## 全链路分析架构

```mermaid
flowchart LR
    S1["1. 基因组学 WGS<br/>fastp → BWA → GATK4 → GLIMPSE2/Beagle"]
    S2["2. 转录组 & 单细胞<br/>STAR 2-pass / ASE / Seurat / Scanpy"]
    S3["3. 群体结构与 Meta-GWAS<br/>PCA/QC → PLINK/GCTA/REGENIE/LDAK → METAL/COJO"]
    S4["4. Post-GWAS 多组学融合<br/>coloc / fastENLOC / TWAS / MashR / MESuSiE / SuSiE / LDAK / E5 / scPagwas"]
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
| **[`01_server_pipelines/`](01_server_pipelines/README.md)** | Linux HPC（SLURM / LSF / jsub） | 24 个跨项目通用脚本：变异检测、基因型填充、GWAS/METAL/COJO 与 12 组 Post-GWAS 统计方法（Shell / R / Python） |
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

---

---

## Related Public Repositories & Homepage

- **Academic Homepage** — [https://sunxiangrong.github.io](https://sunxiangrong.github.io)
- **[`sunxiangrong/SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas)** — Public analysis code for the Sheep Cell Atlas (`SheepCA`): cell-type interaction eQTLs (`ieQTL`), complex-trait cell mapping (`scPagwas`), and cross-species disease analysis.
- **SheepGTEx TWAS module** — [`03_project_workflows/01_SheepGTEx/twas/`](03_project_workflows/01_SheepGTEx/twas/README.md): multi-tissue TWAS (`S-PrediXcan` / `S-MultiXcan`) summarisation, fair benchmarking and TWAS × coloc UpSet workflows (formerly the standalone `sheep-twas` repository).

**Contact:** xiangrong.sun@ucdconnect.ie · sxr3339856719@gmail.com
