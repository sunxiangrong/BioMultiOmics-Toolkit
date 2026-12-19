# 02_interactive_notebooks｜面向 Colab / Jupyter 的交互分析与通用作图

本目录全部采用标准 **`.ipynb`（nbformat 4）** 格式，遵循统一的 Colab 友好结构：
- 顶部 `# 0.` 中文总览（功能定位 + 关键参数表 + 踩坑提示）；
- `# 1.` 自动识别 Google Colab / 本地环境，挂载路径并配置出版级字体（`pdf.fonttype=42`）；
- 所有 Notebook 默认开启 **`DEMO_MODE = True`**，使用内置仿真数据即可一键跑通出图；改为 `DEMO_MODE = False` 并指向真实数据表即可用于正式分析。

---

## 一、 [`01_shared_plotting_templates/`](01_shared_plotting_templates/) — 跨项目通用作图模板（文件名即图型）

| Notebook 文件名 | 绘制图型 | 典型适用场景 |
| :--- | :--- | :--- |
| `01_population_pca_and_cohort_overview.ipynb` | 群体 PCA（PC1–PC2 / PC1–PC3）+ 样本构成柱状三联图 | 绵羊/奶牛/山羊多批次 GWAS 群体结构展示 |
| `02_manhattan_and_qq_plot.ipynb` | GWAS 曼哈顿图 + QQ 图 + $\lambda_{GC}$ 标注 | 任意物种（参数化 `N_CHR`）GWAS 快速交互出图 |
| `03_regional_locus_ld_and_coloc_plot.ipynb` | 区域位点双轨图（GWAS + QTL/ieQTL + LD $r^2$ 着色） | 候选共定位基因座（如 *FXYD1* / *STXBP1* / *RIGI*）局部展示 |
| `04_cross_species_heatmap_and_upset.ipynb` | 跨组织/跨物种相关性热图 + 多模态信号共享 UpSet 图 | 组织/细胞类型保守性比较、多模态 QTL 交集展示（附 R Circos 入口） |
| `05_ml_regression_roc_confusion_matrix.ipynb` | 回归预测散点 + ROC 曲线 + 混淆矩阵三联图 | SNP 表型预测、基因组选择与深度学习模型 CV 评估 |
| `06_gwas_bulk_ieqtl_joint_locus_plot.ipynb` | 三轨联合区域关联图（GWAS + bulk molQTL + 细胞互作 ieQTL + LD $r^2$） | 候选共定位位点跨 bulk 与单细胞互作层面的三轨展示（严格区分 LD 缺失与 0） |
| `07_ldak_matched_h2_violin_plot.ipynb` | 配对遗传力对比小提琴图（molQTL vs 匹配对照 $h^2$ 与 $\Delta h^2$） | LDAK SumHer 多类分子 QTL 遗传力比较与配对 Wilcoxon + BH-FDR 检验 |
| `08_scrna_lineage_trait_fdr_dotplot.ipynb` | 单细胞谱系 × 细胞类型性状富集图（scPagwas $-\log_{10}(\mathrm{FDR})$） | 单细胞图谱跨谱系复杂性状关联显著性与细胞规模展示 |

## 二、 [`02_analysis_notebooks/`](02_analysis_notebooks/) — 按分析方法拆分的交互式 Notebook

| Notebook 文件名 | 对应分析方法 | 核心产出 |
| :--- | :--- | :--- |
| `01_ieqtl_sharing_and_detectability.ipynb` | 细胞类型互作 ieQTL 检出率与跨组织共享分析 | Pearson/Spearman 检出率检验与散点拟合图 |
| `02_e5_enhancer_matched_background.ipynb` | 活性增强子（E5）匹配背景置换富集复核 | 置换零分布直方图、富集倍数与经验 $P$ 值 |
| `03_cross_species_scrna_expression_bridge.ipynb` | 人–羊跨物种单细胞/组织表达桥接（Scanpy） | 1:1 直系同源表达相关性矩阵与热图 |
| `04_post_gwas_evidence_integration.ipynb` | Post-GWAS 多模态证据汇总审计 | Gene × Evidence Layer 汇总表与证据支持矩阵图 |
