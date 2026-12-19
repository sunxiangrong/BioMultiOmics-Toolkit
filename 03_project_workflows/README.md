# 03_project_workflows｜按具体项目组织的完整分析链

> **为什么需要这一层？**  
> `01_server_pipelines/` 与 `02_interactive_notebooks/` 沉淀的是**跨项目通用方法与通用作图模板**；而真实科研推进是以**具体课题/文章**为单位的（例如 `SheepGTEx`、`SheepEpimap`、`SheepCA`、`SheepGWAS / Goat WGS`、`Cattle bTB Post-GWAS`）。  
> 本目录把每个具体项目的**完整分析链路、专属参数/物种坐标系、权威本地脚本入口、统计口径红线及远端挂起缺口**逐一写清，做到“既能按方法查通用工具，又能按项目看完整故事”。

## 项目目录总览

| 目录 | 对应课题 / 论文 | 核心物种与规模 | 涵盖方法链 | 协同核验来源 |
| :--- | :--- | :--- | :--- | :--- |
| **[`01_SheepGTEx/`](01_SheepGTEx/README.md)** | *Nature Genetics* 2026（已发表，并列一作，PubMed `43004001`） | 绵羊（2,816 羊 / 51 组织 / 6,761 RNA-seq / 34 性状） | Bulk RNA-seq → TensorQTL → LDAK/SumHer → GWAS–molQTL coloc → S-PrediXcan/S-MultiXcan → SuSiE（含 SMR 扩展接口） | `12｜SheepGTEx` + 本地稿件 |
| **[`02_SheepEpimap/`](02_SheepEpimap/README.md)** | *Nature Genetics* 在审（bioRxiv `10.64898/2026.08.22.746371`） | 绵羊（43 组织 / 516 组学数据，Oar_v4.0 / oviAri4） | 表观调控注释 / ChromHMM / FAANG E5 活性增强子 → 遗传力/匹配背景富集 → GWAS–ieQTL 候选位点轨迹衔接 | `02｜eQTL/ieQTL`（已复核） |
| **[`03_SheepCA/`](03_SheepCA/README.md)** | 准备投稿；VIBE 2026 国际会议展示 | 绵羊单细胞（146.6 万细胞 / 42 组织 / 129 细胞类型） | DWLS 去卷积 → OmiGA ieQTL（980 记录 / 879 ieGenes）→ bulk–ieQTL coloc → scPagwas → 人羊跨物种表达桥接与疾病映射 | `02｜eQTL/ieQTL` + `bio-scripts/sheepca-genetics-public-code` |
| **[`04_SheepGWAS_and_GoatWGS/`](04_SheepGWAS_and_GoatWGS/README.md)** | 上游群体基因型与 GWAS 底座 | 绵羊（8 批 / 2,221 羊 / 149 GWAS）+ 福建山羊（70 / 226 样本，ARS1） | ENA 下载/MD5 → fastp/BWA/GATK4 gVCF → Joint Calling → GLIMPSE2/Beagle 填充 → PCA/QC → METAL → GCTA-COJO → SNP 表型预测 | `09｜iAS WGS`（已复核）+ `08｜西农 GWAS` |
| **[`05_Cattle_bTB_PostGWAS/`](05_Cattle_bTB_PostGWAS/README.md)** | UCD 牛结核跨物种 Post-GWAS（Paper 1 & Paper 2 蓝图） | 荷斯坦-弗里西安奶牛（14,987 头，UMD3.1.1 → ARS-UCD1.2） | 多模型 GWAS（GCTA/PLINK2/REGENIE/LDAK）→ 遗传力/A+D 异方差 → E-MAGMA → COJO/SuSiE → FAANG/S-LDSC（实验原型）→ 35×7 coloc → TWAS → SMR/HEIDI | `19｜UCD Attila`（已复核，214/214 SHA-256 OK） |
| **[`06_Australia_MultiOmics_and_DL_Fusion/`](06_Australia_MultiOmics_and_DL_Fusion/README.md)** | 澳洲跨群体绵羊多组学整合与前沿深度学习融合（设计阶段） | 澳洲 Merino / 多品种 GWAS × 三套绵羊图谱 | 跨群体 Meta → SuSiE/SMR/sc-linker → SIQReg / CellGemma / 底层多组学深度学习融合 | `绵羊 GWAS × FarmGTEx`（已复核） |
