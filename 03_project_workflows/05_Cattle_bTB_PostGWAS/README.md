# 05_Cattle_bTB_PostGWAS｜牛结核（bTB）跨物种 GWAS 与全套 Post-GWAS 验证

> **定位**：验证绵羊多组学 Post-GWAS 整合方法在奶牛（14,987 头 Irish Holstein-Friesian）中的跨物种可迁移性。  
> **唯一权威终稿**：`<private-project:ucd-attila>/analysis/ICBF_PostGWAS/Post_GWAS/`（Report 09–13 DOCX/PDF、33 套图、`SHA256SUMS.txt` **214/214 校验通过**，经 `19｜UCD Attila` Codex 实测核验）。

## 1. 完整 9 步方法链（可直接作为标准 Post-GWAS 教科书级范例）

| 步骤 | 分析模块 | 本地权威源码入口（`P = <project:ucd-attila>/analysis/ICBF_PostGWAS`） | 关键统计边界与红线 |
| :---: | :--- | :--- | :--- |
| 1 | 样本/表型与 PCA/ERC 质控 | `analysis/pca_PC_selection/plot_pca_grouping_schemes.R`（`POP-02/03`）、`plot_hf_gcta_erc_distribution.R` | 锁定 14,987 HF；`HO=1` 质控子集不等同主分析 HF |
| 2 | 参考升级与多模型 GWAS 基准 | `ICBF_PostGWAS_verified_2026-11-24/input/genotype_and_gwas_sources.tsv` | UMD3.1.1（11.86M）→ ARS-UCD1.2（10.92M）是两套重填充数据，非简单 liftOver；主 GCTA fastGWA-MLM 检出 12 峰，PLINK2/REGENIE/LDAK-KVIK 做敏感性 |
| 3 | 遗传力与非加性异方差检验 | `nonadditive_2026-12-13/{run_dominance.sh,run_regenie.sh,audit_diagonal.sh,audit_peaks.sh}` | DRP 尺度加性遗传力 ~5.5–6.7%；加入对角异方差核后显性遗传力不显著，排除了显性假象 |
| 4 | 基因级与通路（MAGMA / E-MAGMA） | `regulatory_emagma_2026-11-27/scripts/{prepare_emagma.py,run_emagma_checked.sh,summarize_emagma.py}`、`enrichment_upgrade_2026-11-27/run_fgsea.R` | AAG 为合并样本，不作为独立复制；原生 BH 与共同受检集 BH 分列 |
| 5 | 条件独立性与精细定位（COJO / SuSiE） | `cojo_twas_2026-11-28/scripts/{run_cojo.py,verify_dosage.py}`、`pan_tissue_coloc_finemap_2026-11-27/scripts/{run_finemap.R,run_vep.sh}` | **hard-call COJO 与 signed dosage SuSiE 不共享同一 LD 定义** |
| 6 | 表观调控富集 & 实验性 S-LDSC | `regulatory_emagma_2026-11-27/snp_enrichment_abc_2026-11-28/scripts/{enrichment.py,map_abc.py,sldsc.py}`、`Post_GWAS/scripts/matched_pip.py` | **S-LDSC 明确标为 `experimental`（原型）**，不与循环置换或 matched bootstrap 混为一谈 |
| 7 | 泛组织多模态共定位（35×7 = 245） | `pan_tissue_coloc_finemap_2026-11-27/scripts/{coloc_regional.R,aggregate_coloc.py}`、`ogrady_aag_ieqtl_2026-11-29/` | 未受检/覆盖不足 ≠ 零后验；ieQTL 不套边际 coloc |
| 8 | TWAS & SMR/HEIDI & 宿主感染 DE | `cojo_twas_2026-11-28/scripts/run_twas.py`、`bams_smr_2026-11-28/scripts/{smr_regions.py,smr_sensitivity.py,bams.py}` | 原生 SMR 1.3.1 区分多效性/因果与连锁；Hall 2/6/24/48h DE 属描述呼应，非机制验证 |
| 9 | 终稿作图与报告验收 | `Post_GWAS/scripts/{coloc_atlas.py,case_atlas_1mb.py,matched_pip_report.py,journal_figure_cleanup.py,validate.py}` | 禁止用 `dropbox_reports_2026-11-28` 历史旧图替代 `Post_GWAS/` 终稿 |

## 2. 隐私与开源安全红线
- 仅公开脱敏后的通用方法模板、汇总级可视化与示范数据；**严禁将个体 DRP、BGEN 基因型、私人绝对路径或凭据上传至 GitHub / Colab**。
