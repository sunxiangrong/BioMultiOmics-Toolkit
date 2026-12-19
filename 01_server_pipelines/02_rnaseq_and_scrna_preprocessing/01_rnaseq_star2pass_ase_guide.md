# Bulk RNA-seq 预处理与 ASE 流程指南（Snakemake 模板）

> **原始本地模板**：`<private-project:bio-scripts>/PIPELINES/rnaseq-snakemake-20240617/`  
> **适用场景**：大规模多组织 Bulk RNA-seq（如 SheepGTEx 级别队列）在 Linux HPC（SLURM / jsub）上的标准化端到端预处理。

## 模块化执行步骤（对应 `Rules/*.smk`）

| 顺序 | Rule 文件 | 核心功能 | 关键注意项 |
| :---: | :--- | :--- | :--- |
| 1 | `01.fastpQC.smk` | 原始双端 FASTQ 质控与去接头 | 保留 `.json`/`.html` 报告用于批次异常排查 |
| 2 | `02.STAR2pass.smk` | STAR two-pass 比对至参考基因组 | 需提前准备与 GTF 版本严格一致的 `staridx` |
| 3 | `03.mkdup.smk` | 标记 PCR 重复（MarkDuplicates） | 决定下游定量或 SNP/ASE 模块是否过滤重复 |
| 4 | `04.MP1.smk` | 基因/转录本/剪接等多模态分子表型定量 | 下游接 TensorQTL / eQTL / sQTL / isoQTL |
| 5 | `05.GLIMPSE2impute.smk` | 基于 RNA-seq reads 的基因型填充 | 依赖对应参考面板分块与遗传图谱 |
| 6 | `06.recalINFO.smk` | 重算填充 INFO 分数（`Scripts/recalINFO.py`） | 过滤低置信度填充位点 |
| 7 | `07.WASP_STAR.smk` | WASP 消除等位基因参考偏倚重比对 | 做等位基因特异表达（ASE）必做步骤 |
| 8 | `08.ASE.smk` | 等位基因特异表达（ASE）定量 | 需严格核对杂合位点覆盖深度 |

## 安全启动前检查清单
1. 复制 `config.yaml` 与 `cluster.yaml` 到独立运行目录，**严禁直接修改归档模板**；
2. 替换全部绝对路径、样本清单、参考基因组与 GTF 版本；
3. 先执行 `snakemake --dry-run --printshellcmds` 核对 DAG 依赖后再提交集群任务；
4. `deprecated/` 仅作历史溯源，不参与当前主流程。
