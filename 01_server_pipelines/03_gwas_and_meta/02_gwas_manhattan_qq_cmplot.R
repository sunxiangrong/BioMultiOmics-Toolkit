#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】02_gwas_manhattan_qq_cmplot.R
# 【功能定位】GWAS / Meta-GWAS 全基因组结果绘制曼哈顿图与 QQ 图，并计算基因组膨胀系数 λGC
# 【原始来源】整合自奶牛分染色体 fastGWA 绘图脚本与西农绵羊 METAL Meta-GWAS CMplot CLI
#
# 【两种兼容调用模式】
#   模式 A（分染色体目录）：
#     02_gwas_manhattan_qq_cmplot.R <gwas_dir> <file_pattern_with_%d> <n_chr> <out_dir> <prefix> [thr1=5e-8] [thr2=bonf]
#   模式 B（单一合并表 / METAL .tbl，将第 2 参数设为 SINGLE）：
#     02_gwas_manhattan_qq_cmplot.R <single_gwas_or_metal_file> SINGLE <n_chr> <out_dir> <prefix> [thr1=5e-8] [thr2=1e-5]
#
# 【自动表头识别】
#   - 标准 GCTA/PLINK 格式：支持 CHR/Chr + SNP + POS/bp/BP + P/p/pvalue
#   - METAL Meta-GWAS 格式：支持 MarkerName（自动从 chr_pos / chr:pos / chr_pos_ref_alt 解析染色体与物理位置）+ P-value/P.value
#
# 【注意事项 / 踩坑提示】
#   1. 严格拦截 P = 0：若出现精确 P = 0 直接报错中止，防止 -log10(0)=Inf 静默破坏图像。
#   2. 显著阈值可配置：thr1 默认 5e-8；thr2 支持传 "bonf"（0.05 / M）或具体数值（如西农 Meta 常用 1e-5）。
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(CMplot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L || length(args) > 7L) {
  stop(paste(
    "Usage:",
    "  Per-chr : 02_gwas_manhattan_qq_cmplot.R <gwas_dir> <pattern_%d> <n_chr> <out_dir> <prefix> [thr1=5e-8] [thr2=bonf]",
    "  Single  : 02_gwas_manhattan_qq_cmplot.R <gwas_file> SINGLE <n_chr> <out_dir> <prefix> [thr1=5e-8] [thr2=1e-5]",
    sep = "\n"
  ))
}

input_target <- normalizePath(args[[1]], mustWork = TRUE)
file_pattern <- args[[2]]
n_chr        <- as.integer(args[[3]])
out_dir      <- args[[4]]
prefix       <- args[[5]]
thr1_raw     <- if (length(args) >= 6L) args[[6]] else "5e-8"
thr2_raw     <- if (length(args) == 7L) args[[7]] else if (identical(file_pattern, "SINGLE")) "1e-5" else "bonf"

if (!is.finite(n_chr) || n_chr < 1L) stop("Invalid n_chr: ", args[[3]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)

read_and_standardize <- function(fpath, max_chr) {
  hdr <- names(fread(fpath, nrows = 0, showProgress = FALSE))
  pick_col <- function(cands) {
    hit <- intersect(cands, hdr)
    if (length(hit) > 0L) hit[[1]] else NA_character_
  }
  snp_c <- pick_col(c("SNP", "MarkerName", "variant_id", "ID"))
  p_c   <- pick_col(c("P", "p", "P-value", "P.value", "pvalue", "PVAL"))
  chr_c <- pick_col(c("CHR", "Chr", "chrom", "Chromosome"))
  pos_c <- pick_col(c("POS", "bp", "BP", "Position", "pos"))

  if (is.na(snp_c) || is.na(p_c)) {
    stop("Cannot locate SNP/MarkerName or P-value column in: ", fpath)
  }
  sel <- unique(na.omit(c(chr_c, snp_c, pos_c, p_c)))
  d <- fread(fpath, select = sel, showProgress = FALSE)
  setnames(d, snp_c, "SNP")
  setnames(d, p_c, "P")

  if (!is.na(chr_c) && !is.na(pos_c)) {
    setnames(d, chr_c, "CHR")
    setnames(d, pos_c, "POS")
    d[, CHR := as.integer(gsub("^chr", "", as.character(CHR), ignore.case = TRUE))]
    d[, POS := as.numeric(POS)]
  } else {
    # Parse chr_pos, chr:pos, or chr_pos_ref_alt from MarkerName
    clean_id <- sub("^(chr|CHR)", "", as.character(d$SNP))
    parts <- tstrsplit(clean_id, "[:_]", keep = c(1L, 2L))
    d[, CHR := suppressWarnings(as.integer(parts[[1]]))]
    d[, POS := suppressWarnings(as.numeric(parts[[2]]))]
  }
  d[, P := suppressWarnings(as.numeric(P))]
  d <- d[!is.na(CHR) & CHR >= 1L & CHR <= max_chr & is.finite(POS) & POS > 0 & is.finite(P) & P >= 0 & P <= 1]
  d[, .(CHR, SNP, POS, P)]
}

if (identical(file_pattern, "SINGLE")) {
  dt <- read_and_standardize(input_target, n_chr)
} else {
  files <- file.path(input_target, sprintf(file_pattern, seq_len(n_chr)))
  missing_files <- files[!file.exists(files) | file.info(files)$size == 0]
  if (length(missing_files) > 0L) {
    stop("Missing or empty chromosome files: ", paste(basename(missing_files), collapse = ", "))
  }
  chunks <- lapply(seq_len(n_chr), function(chr) {
    sub <- read_and_standardize(files[[chr]], n_chr)
    sub[CHR == chr]
  })
  dt <- rbindlist(chunks, use.names = TRUE)
}

if (!nrow(dt)) stop("No valid SNP rows retained after QC filtering.")
zero_p_count <- sum(dt$P == 0)
if (zero_p_count > 0L) {
  stop("Detected ", zero_p_count, " SNPs with exact P = 0; inspect upstream GWAS output before plotting.")
}

setorder(dt, CHR, POS)

# Compute genomic inflation factor (lambda_GC) and resolve thresholds
lambda_gc <- median(qchisq(dt$P, df = 1, lower.tail = FALSE), na.rm = TRUE) /
  qchisq(0.5, df = 1, lower.tail = FALSE)
bonf_thr <- 0.05 / nrow(dt)

resolve_thr <- function(val_str) {
  if (tolower(val_str) == "bonf") return(bonf_thr)
  v <- suppressWarnings(as.numeric(val_str))
  if (!is.finite(v) || v <= 0 || v >= 1) stop("Invalid significance threshold: ", val_str)
  v
}
thr1 <- resolve_thr(thr1_raw)
thr2 <- resolve_thr(thr2_raw)

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(out_dir)

pmap <- data.frame(SNP = dt$SNP, Chromosome = dt$CHR, Position = dt$POS, Pvalue = dt$P)

CMplot(
  pmap, plot.type = "m", LOG10 = TRUE,
  threshold = c(thr1, thr2),
  threshold.col = c("#C64545", "#4B5563"),
  threshold.lty = c(2, 3), threshold.lwd = c(1.2, 1.0),
  col = c("#4197D8", "#F8C120", "#413496", "#495226", "#D60B6F",
          "#E66519", "#D581B7", "#83D3AD", "#7C162C", "#26755D"),
  pch = 19, cex = c(0.55, 0.8, 0.8), amplify = FALSE,
  chr.labels = as.character(seq_len(n_chr)), chr.labels.angle = 45,
  main = paste0(prefix, " | Manhattan"),
  file = "png", file.name = paste0(prefix, "_Manhattan"),
  file.output = TRUE, verbose = FALSE, width = 14, height = 6
)

CMplot(
  pmap, plot.type = "q", LOG10 = TRUE, threshold = NULL,
  col = "#4197D8", pch = 19, cex = c(0.55, 0.8, 0.8),
  main = sprintf("%s | QQ | lambdaGC = %.3f", prefix, lambda_gc),
  file = "png", file.name = paste0(prefix, "_QQ"),
  file.output = TRUE, verbose = FALSE, width = 7, height = 6,
  conf.int = TRUE
)

summary_dt <- data.table(
  prefix = prefix,
  n_chromosomes = n_chr,
  n_snps = nrow(dt),
  lambda_gc = round(lambda_gc, 4),
  threshold_1 = thr1,
  threshold_2 = thr2,
  bonferroni_threshold = bonf_thr,
  n_pass_thr1 = sum(dt$P < thr1),
  n_pass_thr2 = sum(dt$P < thr2)
)
fwrite(summary_dt, file.path(out_dir, paste0(prefix, "_gwas_qc_summary.tsv")), sep = "\t")
message(sprintf("[OK] %s: %d SNPs, lambdaGC=%.4f, pass_thr1=%d, pass_thr2=%d",
                prefix, nrow(dt), lambda_gc, sum(dt$P < thr1), sum(dt$P < thr2)))
