# 羊-人类 Ultra 合并性状面板说明

## 目的
这个面板将原始的 sheep-human ultra 性状列表，与扩展的人类 Pan-UKB 组织相关性状面板合并在一起。目的不是简单增加数量，而是在保留原始核心疾病/表型锚点的基础上，补充与组织、免疫、代谢、内分泌、心血管和呼吸系统相关的人类性状，用于更全面地解释羊的组织和细胞类型水平结果。

## 输入来源
- 原始 81 性状面板：项目内部早期整理表
- 扩展 80 性状面板：项目内部扩展的人类 Pan-UKB 组织相关性状表
- 合并后的分析面板：`data/meta/sheep_human_ultra_merged.tsv`

## 合并结果
- 仅原始列表包含的性状：`72`
- 仅扩展列表包含的性状：`71`
- 两个列表共有的性状：`9`
- 合并后总性状数：`152`

## 为什么要合并
- 原始的 81 性状面板更加精简，偏向疾病或人工筛选后的核心表型，适合做初步解释，但覆盖面不够广。
- 扩展面板补充了更多与羊组织结果相关的人类性状，包括免疫、血液、代谢、脂质、肝肾功能、内分泌、生殖、心血管、呼吸和脑相关性状。
- 合并后既保留了原始列表中已经建立好的 sheep-human 对应关系，也能提高后续对羊分子结果的解释能力。

## 选取思路
1. 保留原始 sheep-human ultra 列表，作为基础人工整理面板。
2. 在此基础上，扩展加入与羊分析组织相关的人类 Pan-UKB 性状。
3. 优先纳入能够解释羊组织和细胞类型信号的性状，主要包括：
- 免疫和血液细胞相关性状：用于解释 blood、PBMC、spleen、thymus 以及炎症相关组织结果
- 代谢和脂质相关性状：用于解释 adipose、liver 等组织结果
- 肝脏和肾脏功能指标：用于器官功能层面的结果解读
- 生殖和内分泌相关性状：用于解释 ovary、uterus、pituitary 以及繁殖性状
- 脑和精神相关性状：用于解释脑区相关结果
- 心血管相关性状：用于解释 heart 和血管相关组织结果
- 呼吸相关性状：用于解释 lung、trachea 等组织结果
4. 去重时以 `GWAS filename` 为单位，因为这是后续下载和分析的实际输入单元。
5. 为每个性状保留来源标签，标记为 `original_81`、`expanded_80` 或 `both`。

## 输出文件
- `sheep_human_ultra_merged.tsv`：合并后的总表，格式与旧版 `sheep_human_ultra.tsv` 类似，并增加了来源与分组信息
- `panukb_merged_trait_panel.tsv`：保留 Pan-UKB 元数据的原始合并表
- `panukb_merged_trait_panel.summary.tsv`：两个列表合并后的统计汇总表

## 合并面板中的主要分组
- `body_size_musculoskeletal`：`4`
- `brain_psych`：`3`
- `cardiovascular`：`7`
- `hair_skin_wool`：`1`
- `immune_blood`：`27`
- `liver_kidney`：`17`
- `metabolic_lipid`：`9`
- `multi_group`：`6`
- `other_relevant`：`72`
- `reproduction_endocrine`：`6`

## 建议用法
- 后续如果继续补充或筛选 GWAS 性状，建议统一以 `sheep_human_ultra_merged.tsv` 作为总入口，不再长期维护多份彼此独立的列表。
- 如果后面需要一个更精简的分析版本，可以在这个合并总表基础上再筛出一份“优先分析版”，而不是重新回到两套原始列表分别维护。
