# BioMultiOmics Toolkit

> 一套面向人类阅读、GitHub 展示与跨端复用的**动物基因组学、转录组/单细胞、GWAS 与 Post-GWAS 多组学分析工具集**。  
> 以**绵羊（Sheep）**多组织/单细胞图谱研究（`SheepGTEx` / `SheepEpimap` / `SheepCA`）为核心主线沉淀，并已在**奶牛（Cattle bTB）**与**山羊（Goat WGS）**队列验证跨物种可迁移性。

---

## 全链路分析架构

```mermaid
flowchart LR
    S1["1. 基因组学 WGS<br/>fastp → BWA → GATK4 → GLIMPSE2/Beagle"]
    S2["2. 转录组 & 单细胞<br/>STAR 2-pass / ASE / Seurat / Scanpy"]
    S3["3. 群体结构与 GWAS<br/>PCA/QC → PLINK/GCTA/REGENIE/LDAK → METAL/COJO"]
    S4["4. Post-GWAS 多组学融合<br/>coloc / TWAS / SMR / SuSiE / S-LDSC / E5 / scPagwas"]
    S5["5. 交互分析与发表级出图<br/>Colab / Jupyter 通用作图与证据审计"]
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
| **[`01_server_pipelines/`](01_server_pipelines/README.md)** | Linux HPC（SLURM / LSF / jsub） | 跨项目通用的底层数据处理、变异检测、基因型填充、GWAS 与 Post-GWAS 统计计算（Shell / R / Python / Snakemake） |
| **[`02_interactive_notebooks/`](02_interactive_notebooks/README.md)** | Google Colab / JupyterLab | 跨项目通用发表级作图模板（文件名即图型）+ 按方法拆分的交互式分析 Notebook（`.ipynb`，全部支持 `DEMO_MODE=True/False`） |
| **[`03_project_workflows/`](03_project_workflows/README.md)** | 按具体课题组织 | **SheepGTEx / SheepEpimap / SheepCA / SheepGWAS & Goat WGS / Cattle bTB Post-GWAS** 五大项目的完整端到端分析链、权威脚本入口与统计口径红线 |
| **
---

## 工程与代码规范

1. **双语注释标准**：每个脚本/Notebook 顶部均有完整的**中文总览注释**（做什么、关键参数清单、注意事项/踩坑提示、输入输出契约），代码内部穿插**英文行内注释**。
2. **参数化与零硬编码**：所有物种染色体数（绵羊 26 / 牛与山羊 29 / 人 22）、文件路径、随机种子均已参数化，不包含任何个人服务器路径或敏感凭据。
3. **生信防御底线**：
   - 严格区分 **0-based half-open（BED）** 与 **1-based closed（VCF / GTF / BIM）** 坐标转换；
   - 大文件读取采用列裁剪或分块流式读取（`chunksize` / `fread(select=...)`）；
   - 所有批量检验显式执行多重检验校正（BH-FDR / Bonferroni），随机过程固定随机种子。

---

## 快速上手

- **在 Google Colab 上出图/复现分析**：直接上传 `02_interactive_notebooks/` 下任意 `.ipynb` 至 Colab，保持 `DEMO_MODE = True` 即可一键运行内置演示数据查看出图效果；替换为真实 TSV/H5AD 路径并设 `DEMO_MODE = False` 即可用于正式数据。
- **在 Linux 集群上跑批处理**：参考 `01_server_pipelines/` 下各模块脚本顶部的参数说明，通过环境变量或命令行参数传入参考基因组与输入目录。

---

## Related Public Repositories

- **[`sunxiangrong/SheepCellAtlas`](https://github.com/sunxiangrong/SheepCellAtlas)** — Public analysis code for the Sheep Cell Atlas (`SheepCA`): cell-type interaction eQTLs (`ieQTL`), complex-trait cell mapping (`scPagwas`), and cross-species disease analysis.
- **[`sunxiangrong/sheep-twas`](https://github.com/sunxiangrong/sheep-twas)** — Multi-tissue transcriptome-wide association study (`TWAS`) workflows for sheep complex traits (`SheepGTEx`).
