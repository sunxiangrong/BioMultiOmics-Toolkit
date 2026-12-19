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
#   1. 输入契约（alpha=1）：输入矩阵必须是已标准化为单位标准误（SE=1）的 Z 值（Z = beta / SE）；
#      若直接传入未标准化的原始 beta，请勿使用本脚本默认的 alpha=1（Shat 缺省为 1）。
#   2. 列顺序与唯一性严格对齐：random 与 strong 矩阵均不得含重复 pair_id，且组织列名与顺序必须完全一致。
#   3. 相关性结构 Vhat：使用 random 子集估计组织间零相关矩阵（处理样本重叠导致的误差相关性）。
#   4. 断点复用：若输出目录已存在 U.ed.RDS，将直接复用数据驱动协方差矩阵，大幅节省重跑耗时。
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
if (!args[[3]] %in% c("0", "1")) {
  stop("Invalid <dropna> argument '", args[[3]], "': must be exactly '0' or '1'.")
}
dropna      <- args[[3]] == "1"
dir_output  <- args[[4]]
seed_val    <- if (length(args) == 5L) as.integer(args[[5]]) else 9823L
if (is.na(seed_val)) stop("Invalid integer <seed>: ", args[[5]])

read_matrix_file <- function(path) {
  if (!file.exists(path)) stop("Input file not found: ", path)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(as.data.frame(readRDS(path)))
  }
  return(as.data.frame(fread(path, sep = "\t", header = TRUE)))
}

validate_z_df <- function(df, label, drop_na_rows) {
  if (!"pair_id" %in% colnames(df)) stop("Missing 'pair_id' column in ", label, " matrix.")
  if (anyNA(df$pair_id) || anyDuplicated(df$pair_id) > 0L) {
    stop(label, " matrix contains missing or duplicate 'pair_id' entries.")
  }
  rn <- as.character(df$pair_id)
  df$pair_id <- NULL
  if (ncol(df) < 2L) stop(label, " matrix must contain at least 2 conditions/tissues.")
  mat <- data.matrix(df)
  rownames(mat) <- rn
  # Reject +/-Inf before handling NA
  if (any(is.infinite(mat))) stop(label, " matrix contains +/-Inf values.")
  if (isTRUE(drop_na_rows)) {
    mat <- mat[rowSums(is.na(mat)) == 0L, , drop = FALSE]
  } else {
    mat[is.na(mat)] <- 0.0
  }
  if (nrow(mat) == 0L || !all(is.finite(mat))) {
    stop(label, " matrix is empty or contains non-finite values after NA handling.")
  }
  return(mat)
}

dir.create(dir_output, recursive = TRUE, showWarnings = FALSE)
set.seed(seed_val)

# Load strong signal Z-score matrix
message("[1/5] Loading strong pairs: ", file_strong)
z_strong <- validate_z_df(read_matrix_file(file_strong), "strong", dropna)

# Load random background Z-score matrix for null correlation and mixture fitting
message("[2/5] Loading random background pairs: ", file_random)
z_random <- validate_z_df(read_matrix_file(file_random), "random", dropna)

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
