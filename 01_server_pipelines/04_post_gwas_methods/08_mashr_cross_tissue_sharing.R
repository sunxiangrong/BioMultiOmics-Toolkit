#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】08_mashr_cross_tissue_sharing.R
# 【功能定位】多组织/多条件分子 QTL 效应共享与特异性估计（MashR：数据驱动 ED + 经典协方差矩阵）
# 【原始来源】整理自 SheepGTEx 跨组织共享流程（run_MashR.R）
#
# 【关键参数（命令行传入）】
#   1. file_strong : 强信号基因–变异对 Z 值矩阵（.tsv 或 .RDS，首列 pair_id，其余列为组织/条件）
#   2. file_random : 全基因组随机抽样背景对 Z 值矩阵（约 100 万对，列顺序必须与 strong 一致）
#   3. dropna      : 1 = 删除含缺失值的行；0 = 缺失值补 0（配合 zero_Bhat_Shat_reset=1e6）
#   4. dir_output  : 输出目录（自动保存 U.ed.RDS, m.r.RDS, m.s_zval.RDS, lfsr, pm, psd, pairwise_sharing）
#   5. seed        : [可选] 固定随机种子（默认 9823）
#
# 【注意事项 / 踩坑提示】
#   1. 列顺序严格对齐：random 与 strong 矩阵的组织列名与顺序必须完全一致，否则脚本直接中止报错。
#   2. 相关性结构 Vhat：使用 random 子集估计组织间零相关矩阵（处理样本重叠导致的误差相关性）。
#   3. 断点复用：若输出目录已存在 U.ed.RDS，将直接复用数据驱动协方差矩阵，大幅节省重跑耗时。
# ==============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(mashr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 5L) {
  stop("Usage: 08_mashr_cross_tissue_sharing.R <file_strong> <file_random> <dropna:0|1> <dir_output> [seed=9823]")
}

file_strong <- args[[1]]
file_random <- args[[2]]
dropna      <- as.logical(as.integer(args[[3]]))
dir_output  <- args[[4]]
seed_val    <- if (length(args) == 5L) as.integer(args[[5]]) else 9823L

read_matrix_file <- function(path) {
  if (!file.exists(path)) stop("Input file not found: ", path)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(as.data.frame(readRDS(path)))
  }
  return(as.data.frame(fread(path, sep = "\t", header = TRUE)))
}

dir.create(dir_output, recursive = TRUE, showWarnings = FALSE)
set.seed(seed_val)

# Load strong signal Z-score matrix
message("[1/5] Loading strong pairs: ", file_strong)
z_strong <- read_matrix_file(file_strong)
if (!"pair_id" %in% colnames(z_strong)) stop("Missing 'pair_id' column in strong matrix.")
rownames(z_strong) <- z_strong$pair_id
z_strong$pair_id <- NULL

if (isTRUE(dropna)) {
  z_strong <- z_strong[rowSums(is.na(z_strong)) == 0, , drop = FALSE]
} else {
  z_strong[is.na(z_strong)] <- 0
}
z_strong <- as.matrix(z_strong)

# Load random background Z-score matrix for null correlation and mixture fitting
message("[2/5] Loading random background pairs: ", file_random)
z_random <- read_matrix_file(file_random)
if (!"pair_id" %in% colnames(z_random)) stop("Missing 'pair_id' column in random matrix.")
rownames(z_random) <- z_random$pair_id
z_random$pair_id <- NULL
z_random <- as.matrix(z_random)

if (!identical(colnames(z_random), colnames(z_strong))) {
  stop("Column names or ordering differ between random and strong matrices.")
}

# Estimate sample-overlap null correlation structure (Vhat) from random pairs
message("[3/5] Estimating null correlation structure (Vhat)...")
data_tmp <- mash_set_data(Bhat = z_random, alpha = 1, zero_Bhat_Shat_reset = 1e6)
Vhat <- estimate_null_correlation_simple(data_tmp)
rm(data_tmp)

data_random <- mash_set_data(Bhat = z_random, alpha = 1, V = Vhat, zero_Bhat_Shat_reset = 1e6)
data_strong <- mash_set_data(Bhat = z_strong, alpha = 1, V = Vhat, zero_Bhat_Shat_reset = 1e6)

# Compute or reload data-driven covariance matrices via PCA + Extreme Deconvolution
ued_path <- file.path(dir_output, "U.ed.RDS")
if (file.exists(ued_path)) {
  message("[4/5] Reusing cached data-driven covariances: ", ued_path)
  U_ed <- readRDS(ued_path)
} else {
  message("[4/5] Fitting PCA (npc=5) + Extreme Deconvolution covariances...")
  U_pca <- cov_pca(data_strong, 5)
  U_ed  <- cov_ed(data_strong, U_pca)
  saveRDS(U_ed, ued_path)
}

# Fit mash model on random subset using canonical + data-driven covariances
message("[5/5] Fitting mash model and computing posterior summaries...")
U_c <- cov_canonical(data_random)
m_r <- mash(data_random, Ulist = c(U_ed, U_c), outputlevel = 1)
saveRDS(m_r, file.path(dir_output, "m.r.RDS"))

# Compute posterior summaries on strong pairs using fitted prior g
m_s <- mash(data_strong, g = get_fitted_g(m_r), fixg = TRUE)

saveRDS(m_s, file.path(dir_output, "m.s_zval.RDS"))
saveRDS(get_lfsr(m_s), file.path(dir_output, "lfsr_m.s.RDS"))
saveRDS(get_pm(m_s), file.path(dir_output, "pm_m.s.RDS"))
saveRDS(get_psd(m_s), file.path(dir_output, "psd_m.s.RDS"))
saveRDS(get_significant_results(m_s), file.path(dir_output, "significant_results_m.s.RDS"))
saveRDS(get_pairwise_sharing(m_s), file.path(dir_output, "pairwise_sharing_m.s.RDS"))
saveRDS(get_pairwise_sharing(m_s, factor = 0), file.path(dir_output, "pairwise_sharing_factor0_m.s.RDS"))
saveRDS(get_loglik(m_s), file.path(dir_output, "loglik_m.s.RDS"))
saveRDS(get_estimated_pi(m_s), file.path(dir_output, "estimated_pi_m.s.RDS"))

message("[OK] MashR completed successfully -> ", dir_output)
