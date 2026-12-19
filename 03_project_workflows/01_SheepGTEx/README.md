# 01_SheepGTEx｜绵羊多组织遗传调控图谱与 Post-GWAS 整合

> **发表状态**：*Nature Genetics* 2026 已正式发表（并列第一作者，PubMed `43004001`；bioRxiv `10.1101/2025.11.03.686346`）。  
> **数据规模**：2,816 只绵羊、51 种组织、6,761 份 RNA-seq；整合 34 个复杂性状、11 个品种/群体（GWAS 样本量中位数 2,131）。  
> **协同核验**：已吸收 `12｜SheepGTEx` Codex 第 1 轮完整盘点（`SheepGTEx_round1_inventory.md`）。

## 1. 完整分析链（已区分本地可复现 vs 远端挂起核验）

| 阶段 | 分析方法 | 关键参数与统计边界 | 对应入口 / 挂起位置（`H = <hpc-cluster-root>`） |
| :---: | :--- | :--- | :--- |
| 1 | Bulk RNA-seq 预处理与定量 | fastp → STAR 2-pass → 表达/剪接/APA/ASE | 本地参考模板：`01_server_pipelines/02_rnaseq_and_scrna_preprocessing/01_rnaseq_star2pass_ase_guide.md` |
| 2 | TensorQTL cis-molQTL | 7 类 molQTL：`eQTL / eeQTL / isoQTL / enQTL / sQTL / stQTL / 3'aQTL`（注：`enQTL` 为增强子表达 QTL，勿改称 `caQTL`；`sig.txt.gz` 去重集 ≠ `*.indep.txt` 独立位点集） | 挂起 `xinong`：`H/03.QTL/01.eQTL/v1.min40_split/` |
| 3 | LDAK 6.1 / SumHer 遗传力比较 | `--sum-hers --cutoff 0.01 --check-sums NO`；**三套独立匹配方案**：① MAF-only（显著 SNP 去重，MAF 保留 2 位小数同桶抽样）；② MAF + LD score（independent SNP，`MAF ±0.02` + `LD ±0.1 SD`）；③ LD-only（3,680 成对结果）。**红线**：目标与对照分别拟合不可作联合分区富集检验 | 挂起 `xinong`：`H/04.gwas_coloc/LDAK-main/`、`H/04.gwas_coloc.gtex/heritability/`、`H/04.gwas_coloc/LDAK-ldmatch/` |
| 4 | GWAS–molQTL 共定位 | R `coloc.abf` + `fastEnloc`（代表案例：垂体 *FXYD1* isoQTL 与多羔 `PPH4 = 0.95`；强证据 `PPH4 ≥ 0.8 且 > PPH3`，提示证据 `0.5–0.8`；两两共定位不可替代三方检验） | 本地通用脚本：`01_server_pipelines/04_post_gwas_methods/01_colocalization_gwas_ieqtl.R`；远端：`H/04.gwas_coloc/{QTL_results,fastEnloc}/` |
| 5 | TWAS（S-PrediXcan / S-MultiXcan） | PredictDB elastic net 单组织 + 跨组织整合；公开参考仓：`github.com/sunxiangrong/sheep-twas` | 挂起 `xinong`：`H/04.gwas_coloc/twas/01.makeModels/predictDB_elastic_net/TWAS_SMulTiXcan_pipeline/` |
| 6 | 精细定位（SuSiE）与 SMR/HEIDI | `susier` 分组产物待核验 LD 参考与最大效应数 `L`；**SMR/HEIDI 在 SheepGTEx 中未定位到正式运行证据**（绝不借用 Cattle bTB 同名产物） | 挂起 `xinong`：`H/03.QTL/` 与 `H/04.gwas_coloc/` |

## 2. 第 2 轮远端验收清单（连 `xinong` 后逐项勾选）
- [ ] 核实 TensorQTL 正式命令、cis 窗口、置换、协变量与 FDR 门槛；
- [ ] 用定稿图/图注反查 LDAK 实际采用的匹配方案（MAF-only / MAF+LD / LD-only）、QTL SNP 清单与结果表；
- [ ] 核实 bulk coloc、fastEnloc、S-PrediXcan/S-MultiXcan 与 SuSiE 的正式产物与日志，单独登记 SMR/HEIDI 证据状态；
- [ ] 补齐 `Source_19` 缺失的 gene-level OmiGA ACAT P/q 值。
