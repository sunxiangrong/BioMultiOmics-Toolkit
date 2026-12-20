#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】06b_dwls_deconvolution_from_seurat.R
# 【功能定位】从单细胞 Seurat (.rds) 构建或复用 MAST 特征矩阵，并对 Bulk 表达矩阵执行 DWLS 细胞组分去卷积
# 【原始来源】整理自 SheepCA 单细胞去卷积上游脚本（DWLS_CellComponents_deconvolution.R）
#
# 【关键参数（命令行传入）】
#   1. sc_rds        : 单细胞参考图谱 Seurat 对象（.rds，兼容 Seurat v4 与 v5 Assay5）
#   2. bulk_file     : 组织 Bulk 表达矩阵（TSV/CSV，首列为基因 ID，其余列为样本名，通常为 TPM 或 count）
#   3. out_tsv       : 输出细胞组分比例矩阵路径（首列 sample_id，其余列为清洗后的细胞类型，按行归一化）
#   4. celltype_col  : [可选] Seurat meta.data 中的细胞类型列名（默认 "cell_type"）
#   5. sig_cache_rds : [可选] 特征矩阵缓存 .rds 路径（若已存在则直接读取跳过 MAST 差异基因计算）
#
# 【注意事项 / 踩坑提示】
#   1. 兼容 Seurat v4/v5 且防基因名篡改：使用 GetAssayData 提取稀疏矩阵后转为数值矩阵，严禁使用
#      data.frame(sc@assays$RNA@counts)（会篡改含连字符 "-" 的基因/细胞名并在 v5 Assay5 下报错）。
#   2. 表头对齐与行归一化：将极小负值/噪声（< 1e-5）截断为 0 后对正和行重归一化为 1.0，并通过
#      data.table::fwrite 写出显式 sample_id 首列，避免 write.table(row.names=TRUE) 造成表头错位。
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(DWLS)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 5L) {
  stop(paste(
    "Usage: 06b_dwls_deconvolution_from_seurat.R <sc_rds> <bulk_file> <out_tsv>",
    "[celltype_col=cell_type] [sig_cache_rds='']"
  ))
}

sc_file       <- args[[1]]
bulk_file     <- args[[2]]
out_tsv       <- args[[3]]
celltype_col  <- if (length(args) >= 4L) args[[4]] else "cell_type"
sig_cache_rds <- if (length(args) == 5L) args[[5]] else ""

if (!file.exists(sc_file)) stop("Seurat .rds not found: ", sc_file)
if (!file.exists(bulk_file)) stop("Bulk expression matrix not found: ", bulk_file)
dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)

clean_celltype_names <- function(x) {
  x <- as.character(x)
  x <- gsub("\\+", "_plus_", x)
  x <- gsub("/", "_slash_", x)
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

extract_counts_matrix <- function(seu, max_elements = 2e8) {
  # Support both Seurat v5 (layer = 'counts') and Seurat v4 (slot = 'counts')
  mat <- tryCatch(
    GetAssayData(seu, assay = DefaultAssay(seu), layer = "counts"),
    error = function(e) GetAssayData(seu, assay = DefaultAssay(seu), slot = "counts")
  )
  if (nrow(mat) == 0L || ncol(mat) == 0L) stop("Extracted single-cell counts matrix is empty.")
  n_elem <- as.numeric(nrow(mat)) * as.numeric(ncol(mat))
  if (n_elem > max_elements) {
    stop(sprintf(
      "Single-cell reference (%d genes x %d cells = %.2e elements) exceeds dense MAST budget (%.2e); run stratified downsampling first.",
      nrow(mat), ncol(mat), n_elem, max_elements
    ))
  }
  as.matrix(mat)
}

validate_signature_matrix <- function(sig_mat) {
  if (!is.matrix(sig_mat) || !is.numeric(sig_mat)) stop("Signature object must be a numeric matrix.")
  if (nrow(sig_mat) < 20L || ncol(sig_mat) < 2L) stop("Signature matrix must have >=20 genes and >=2 cell types.")
  if (is.null(rownames(sig_mat)) || anyNA(rownames(sig_mat)) || anyDuplicated(rownames(sig_mat)) > 0L) {
    stop("Signature matrix has missing or duplicate gene rownames.")
  }
  if (is.null(colnames(sig_mat)) || anyNA(colnames(sig_mat)) || anyDuplicated(colnames(sig_mat)) > 0L) {
    stop("Signature matrix has missing or duplicate cell-type colnames.")
  }
  if (!all(is.finite(sig_mat))) stop("Signature matrix contains non-finite values.")
  sig_mat
}

if (nzchar(sig_cache_rds) && file.exists(sig_cache_rds)) {
  message("[1/3] Reusing cached DWLS signature matrix: ", sig_cache_rds)
  Signature <- validate_signature_matrix(as.matrix(readRDS(sig_cache_rds)))
} else {
  message("[1/3] Loading Seurat reference and building DWLS signature matrix...")
  sc <- readRDS(sc_file)
  meta <- sc@meta.data
  if (!celltype_col %in% colnames(meta)) {
    stop("Column '", celltype_col, "' not found in Seurat meta.data.")
  }
  keep_cells <- !is.na(meta[[celltype_col]]) & !(as.character(meta[[celltype_col]]) %in% c("", "Unknown", "Unknown cells"))
  if (sum(keep_cells) < 10L) stop("Too few valid annotated cells (<10) after filtering Unknown cells.")
  sc <- sc[, keep_cells]

  orig_vec <- as.character(sc@meta.data[[celltype_col]])
  uniq_orig <- unique(orig_vec)
  uniq_clean <- clean_celltype_names(uniq_orig)
  if (any(!nzchar(uniq_clean))) {
    stop("Cell-type label became empty after sanitization: ", paste(uniq_orig[!nzchar(uniq_clean)], collapse = ", "))
  }
  if (anyDuplicated(uniq_clean) > 0L) {
    dup_targets <- unique(uniq_clean[duplicated(uniq_clean)])
    colliding <- uniq_orig[uniq_clean %in% dup_targets]
    stop("Distinct raw cell-type labels collide after sanitization: ", paste(colliding, collapse = " vs "))
  }
  raw_labels <- clean_celltype_names(orig_vec)
  counts_mat <- extract_counts_matrix(sc)

  sig_work_dir <- tempfile("dwls_mast_")
  dir.create(sig_work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(sig_work_dir, recursive = TRUE), add = TRUE)

  Signature <- buildSignatureMatrixMAST(
    scdata = counts_mat,
    id = raw_labels,
    path = sig_work_dir,
    diff.cutoff = 0.5,
    pval.cutoff = 0.01
  )
  Signature <- validate_signature_matrix(as.matrix(Signature))
  if (nzchar(sig_cache_rds)) {
    dir.create(dirname(sig_cache_rds), recursive = TRUE, showWarnings = FALSE)
    saveRDS(Signature, sig_cache_rds)
    message("[INFO] Cached signature matrix -> ", sig_cache_rds)
  }
}

message("[2/3] Loading bulk expression matrix: ", bulk_file)
bulk_dt <- fread(bulk_file, header = TRUE)
if (ncol(bulk_dt) < 2L) stop("Bulk matrix must have gene ID in column 1 and >=1 sample columns.")
gene_ids <- as.character(bulk_dt[[1]])
if (anyNA(gene_ids) || anyDuplicated(gene_ids) > 0L) {
  stop("Bulk matrix column 1 contains missing or duplicate gene IDs; deduplicate upstream first.")
}
bulk_mat <- data.matrix(bulk_dt[, -1, with = FALSE])
rownames(bulk_mat) <- gene_ids
keep_genes <- rowSums(!is.finite(bulk_mat)) == 0L
bulk_mat <- bulk_mat[keep_genes, , drop = FALSE]

shared_genes <- intersect(rownames(Signature), rownames(bulk_mat))
if (length(shared_genes) < 20L) {
  stop("Too few overlapping genes between Signature and Bulk matrix: ", length(shared_genes))
}

message(sprintf("[3/3] Running solveDampenedWLS across %d samples (%d shared signature genes)...",
                ncol(bulk_mat), length(shared_genes)))
sample_names <- colnames(bulk_mat)
prop_list <- vector("list", length(sample_names))
zero_sum_samples <- character(0)

for (j in seq_along(sample_names)) {
  b_vec <- setNames(as.numeric(bulk_mat[, j]), rownames(bulk_mat))
  tr <- trimData(Signature, b_vec)
  est <- as.numeric(solveDampenedWLS(tr$sig, tr$bulk))
  est[!is.finite(est) | est < 1e-5] <- 0.0
  s <- sum(est)
  if (!is.finite(s) || s <= 0) {
    zero_sum_samples <- c(zero_sum_samples, sample_names[[j]])
    next
  }
  est <- est / s
  names(est) <- colnames(tr$sig)
  prop_list[[j]] <- as.list(est)
}

if (length(zero_sum_samples) > 0L) {
  stop("DWLS produced zero/non-finite total cell proportions for sample(s): ",
       paste(head(zero_sum_samples, 20L), collapse = ", "))
}

res_dt <- rbindlist(prop_list, fill = TRUE)
for (col_nm in names(res_dt)) {
  set(res_dt, which(is.na(res_dt[[col_nm]])), col_nm, 0.0)
}
res_dt <- cbind(data.table(sample_id = sample_names), res_dt)
fwrite(res_dt, out_tsv, sep = "\t")
message("[OK] DWLS proportions written -> ", out_tsv)
