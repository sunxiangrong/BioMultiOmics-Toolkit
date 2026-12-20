# 06_Australia_MultiOmics_and_DL_Fusion｜澳洲跨群体绵羊多组学整合与前沿融合设计

> **状态**：2027 年 DEECA（Victoria, Australia）访问研究计划——以澳洲绵羊 GWAS 为对象做 post-GWAS 多组学整合；多组学深度学习融合模型为后续方向（in active development），尚在方法准备阶段。  

## 1. 端到端整合路线图

```text
澳洲个体基因型/表型（Bolormaa 2021 Merino 16性状 / Bolormaa 2016 多品种 56性状；存在 Information Nucleus 重叠，不可直接相加）+ 中国可比队列
  → 数据许可 / 个体重叠 / 坐标与等位基因 / 填充审计
  → 联合混合模型 GWAS / 品种内 GWAS / 分层 Meta
  → COJO / 匹配 LD 精细定位（SuSiE / coloc.susie；多性状备选 mvSuSiE / flashfm）
  → 三套绵羊功能资源协同解释：
       • SheepGTEx（49组织+2细胞背景，7类 molQTL：eQTL/eeQTL/isoQTL/enQTL/sQTL/stQTL/3'aQTL）
       • SheepEpimap（43成年组织，516数据集，染色质状态 / E-G 链接 / TF motif / ChromBPNet）
       • SheepCA（146.6万细胞，42组织，129细胞类型，scPagwas + DWLS/OmiGA ieQTL）
  → 探索性多组学融合与可解释深度学习建模（SIQReg / CellGemma / 底层多组学融合）
```

## 2. 必须严守的统计与设计红线
1. **跨层级边界**：SheepGTEx、SheepEpimap、SheepCA 来自不同动物与实验层级，**不能把组织/细胞均值硬拼成澳洲个体的“实测多组学矩阵”**；动物是 GWAS/QTL/预测统计单位，细胞是参考解释层。
2. **术语精确性**：`enQTL` 为增强子表达 QTL，严禁改称 `caQTL`；组织 ATAC 不等同于单细胞 ATAC；TWAS、coloc、SMR 取交集不等同于因果认证。
3. **富集方法区分**：羊 GWAS × 元件/程序注释的 S-LDSC 必须使用**羊匹配 LD 与校准验证**，不能直接套人类 baseline-LD；`sc-linker`（RNA 程序 → 元件链接 → SNP 注释）是贴近现有输入的优先参照路线。
4. **前沿复现工作台**：
   - `SIQReg`（*Nat Genet* 2026）：方法复现
   - `CellGemma`（`google/cellgemma-e4b`）：方法复现
