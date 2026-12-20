# 03_project_workflows｜按具体项目组织的完整分析链

[English](README.md) | 中文说明

> `01_server_pipelines/` 与 `02_interactive_notebooks/` 沉淀的是**跨项目通用方法与通用作图模板**；本目录则以**具体课题/文章**为单位，记录每项研究的完整分析链路、物种/坐标系假设与统计口径边界。

## 项目目录总览

| 目录 | 对应课题 / 状态 | 核心物种与规模 | 涵盖方法链 |
| :--- | :--- | :--- | :--- |
| **[`01_SheepGTEx/`](01_SheepGTEx/README.md)** | *Nature Genetics* 2026（已发表，并列一作，PubMed `43004001`） | 绵羊（2,816 羊 / 51 组织 / 6,761 RNA-seq / 34 性状） | Bulk RNA-seq → TensorQTL → LDAK/SumHer → GWAS–molQTL coloc/fastENLOC → S-PrediXcan/S-MultiXcan（`twas/`）→ MESuSiE |
| **[`02_SheepEpimap/`](02_SheepEpimap/README.md)** | bioRxiv 预印本（`10.64898/2026.08.22.746371`），*Nature Genetics* 在审 | 绵羊（43 组织 / 516 组学数据，`Oar_v4.0`） | 染色质状态 / FAANG E5 活性增强子 → 10,000 次循环平移置换 → 官方跨物种 S-LDSC（`genome_functional/`）→ 匹配背景富集 |
| **[`03_SheepCA/`](03_SheepCA/README.md)** | 准备投稿（Zhang, X., Sun, X. 并列一作第二位）；VIBE 2026 海报 | 绵羊单细胞（146.6 万细胞 / 42 组织 / 129 细胞类型） | DWLS 去卷积 → OmiGA ieQTL（`12.relaxed_tpm_q001`）→ bulk–ieQTL coloc → `scPagwas` → 人羊跨物种表达桥接与疾病映射 |
| **[`04_SheepGWAS_and_GoatWGS/`](04_SheepGWAS_and_GoatWGS/README.md)** | 上游群体基因型与 GWAS 底座 | 绵羊（8 批 / 2,221 羊 / 149 GWAS）+ 山羊（70 / 226 样本，`ARS1`） | ENA/MD5 → fastp/BWA/GATK4 gVCF → Joint Calling → GLIMPSE2/Beagle → PCA/QC → METAL → GCTA-COJO → 表型预测 |
| **[`05_Cattle_bTB_PostGWAS/`](05_Cattle_bTB_PostGWAS/README.md)** | UCD 牛结核跨物种 Post-GWAS 验证 | 荷斯坦-弗里西安奶牛（14,987 头，`ARS-UCD1.2`） | 多模型 GWAS → 遗传力 → E-MAGMA → COJO/SuSiE → 35×7 CattleGTEx coloc → TWAS → SMR/HEIDI |
| **[`06_Australia_MultiOmics_and_DL_Fusion/`](06_Australia_MultiOmics_and_DL_Fusion/README.md)** | 2027.02–05 DEECA 澳洲访问研究与多组学融合方向 | 澳洲 Merino / 多品种 GWAS × 三套绵羊图谱 | 跨群体 Meta → SuSiE/SMR/`sc-linker` → 探索性端到端多组学深度学习融合（in active development） |
