# genome_functional

<p align="center">
  <strong>中文</strong> | <a href="README.md">English</a>
</p>

## 项目范围

本仓库保存的是跨物种 sheep-to-human 调控解释分析的公开版、可复现分析层，主要包括：

- 羊 `TSR/E5` BED 处理
- 人类 GWAS 152 性状元数据整理
- overlap / permutation enrichment 工作流
- LDSC 预处理、汇总和结果解释

仓库不直接纳入大体量原始数据。用户需要在本地环境中自行指定羊 BED、liftOver chain 和人类 GWAS summary statistics 的路径。

## 目录结构

- `src/`: Python 分析代码
- `scripts/`: 可运行脚本与元数据刷新脚本
- `data/meta/`: 最终使用的人类 GWAS 元数据表
- `docs/`: 复现说明与最终方法文档
- `results/`: 本地复现实验输出目录

## 核心元数据

- `data/meta/panukb_merged_trait_panel.tsv`
  - 152 个性状的主面板
- `data/meta/human_gwas_152_inventory.tsv`
  - 152 个性状的完整盘点表，内部路径已改为公开占位符
- `data/meta/panukb_manifest.xlsx`
  - 用于补齐缺失 trait 元数据的 Pan-UKB manifest
- `data/meta/sheep_human_ultra_merged.tsv`
  - 保留羊-人性状分组逻辑的本地映射表

## 关键环境变量

推荐通过环境变量指定外部输入目录：

- `SHEEP_TSR_E5_DIR`
- `SHEEP_TO_HUMAN_CHAIN`
- `PANUKB_SUMSTATS_DIR`
- `PANUKB_TABIX_DIR`

## 快速开始

刷新公开版元数据表：

```bash
python3 scripts/refresh_public_metadata.py
```

使用本地输入运行 permutation enrichment：

```bash
GWAS_ROOT=/path/to/sheep_gwas \
REG_DIR=/path/to/sheep_tsr_e5 \
bash scripts/run_perm_enrich_tsr_gwas.sh
```

为 Pan-UKB `.tsv.bgz` 补建 `tabix` 索引：

```bash
bash scripts/build_panukb_tabix.sh /path/to/file.tsv.bgz
```

将羊 BED liftOver 到 human `hg38`：

```bash
BED_DIR=/path/to/sheep_tsr_e5 \
CHAIN_FILE=/path/to/sheep_to_human.over.chain.gz \
bash scripts/liftover_tsr_to_hg38.sh
```

## Python 依赖

- `python>=3.9`
- `numpy`
- `pandas`
- `openpyxl`

## 参考文档

- `docs/reproducibility.md`
- `docs/ldsc_workflow.md`
- `docs/final_methods.md`
- `data/meta/human_gwas_152_summary.zh.md`
