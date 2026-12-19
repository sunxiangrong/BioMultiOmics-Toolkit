#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】02_export_seurat_group_mean.R
# 【功能定位】从已注释的 Seurat 单细胞对象按指定分组列导出基因平均表达矩阵与细胞数元数据
# 【原始来源】整理自 <project:bio-scripts>/sheepca-genetics-public-code/03_cross_species_disease_analysis/02_conserved_expression_and_enrichment/00_export_seurat_group_mean.R
#
# 【关键参数（命令行传入）】
#   1. rds_file   : 已注释的 Seurat .rds 文件路径
#   2. group_col  : meta.data 中用于分组的列名（例如 cell_type / tissue / lineage）
#   3. out_prefix : 输出前缀（生成 <prefix>.group_mean.tsv 与 <prefix>.group_counts.tsv）
#   4. assay_name : [可选] Assay 名称（默认 "RNA"）
#   5. layer_name : [可选] 表达层名（Seurat v5 为 layer="data"，v4 自动兼容 slot="data"）
#
# 【注意事项 / 踩坑提示】
#   1. 统计口径声明：本脚本导出的是组内细胞均值（AverageExpression），用于跨物种表达桥接与相关性比较；不是按生物学重复汇总的 count-level pseudobulk（后者用于 DESeq2 差异表达）。
#   2. Seurat v4/v5 兼容：通过检测 AverageExpression 参数签名自动适配 layer vs slot。
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 5L) {
  stop("Usage: 02_export_seurat_group_mean.R <rds_file> <group_col> <out_prefix> [assay=RNA] [layer=data]")
}

rds_file   <- args[[1]]
group_col  <- args[[2]]
out_prefix <- args[[3]]
assay_name <- if (length(args) >= 4L) args[[4]] else "RNA"
layer_name <- if (length(args) >= 5L) args[[5]] else "data"

if (!file.exists(rds_file)) stop("Seurat RDS file not found: ", rds_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(rds_file)
if (!group_col %in% colnames(obj@meta.data)) {
  stop("Column '", group_col, "' not found in meta.data.")
}

# Export per-group cell counts for downstream filtering and audit
counts_dt <- as.data.table(table(group = as.character(obj@meta.data[[group_col]])))
setnames(counts_dt, "N", "n_cells")
fwrite(counts_dt, paste0(out_prefix, ".group_counts.tsv"), sep = "\t")

# Handle Seurat v5 (layer) vs Seurat v4 (slot) gracefully
avg_formals <- names(formals(AverageExpression))
if ("layer" %in% avg_formals) {
  avg_list <- AverageExpression(obj, assays = assay_name, group.by = group_col, layer = layer_name)
} else {
  avg_list <- AverageExpression(obj, assays = assay_name, group.by = group_col, slot = layer_name)
}

mat <- as.matrix(avg_list[[assay_name]])
out_dt <- data.table(gene = rownames(mat), mat)
fwrite(out_dt, paste0(out_prefix, ".group_mean.tsv"), sep = "\t")
message(sprintf("[OK] Exported %d genes x %d groups to %s.group_mean.tsv", nrow(mat), ncol(mat), out_prefix))
