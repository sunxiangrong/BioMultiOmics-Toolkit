# 人类 GWAS 数据说明

## 当前状态

- 主面板总数: `152`
- 当前建议: 后续分析统一使用 `152` 版，不再使用旧的 `81/85` 版作为主入口

## 最终入口文件

- 主面板: `data/meta/panukb_merged_trait_panel.tsv`
- 羊-人对应精简面板: `data/meta/sheep_human_ultra_merged.tsv`
- 完整盘点表: `data/meta/human_gwas_152_inventory.tsv`
- 官方 manifest: `data/meta/panukb_manifest.xlsx`

## 文件用途

- `panukb_merged_trait_panel.tsv`: 152 个 trait 的正式总面板
- `sheep_human_ultra_merged.tsv`: 更贴近羊项目的人-羊性状对应入口
- `human_gwas_152_inventory.tsv`: 每个 trait 对应的文件名、公开下载链接和本地路径占位符
- `panukb_manifest.xlsx`: 官方原始下载清单，用于回填缺失元数据

## 来源构成

- `original_81`: `72`
- `expanded_80`: `71`
- `both`: `9`

## 备注

- 仓库内不保存用户私有服务器绝对路径
- `human_gwas_152_inventory.tsv` 中的 `sumstats_path` 和 `tabix_path` 使用环境变量占位符
- 可通过 `python3 scripts/refresh_public_metadata.py` 重新生成这两张元数据表
