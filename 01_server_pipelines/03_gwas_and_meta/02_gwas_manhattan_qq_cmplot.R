#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】02_gwas_manhattan_qq_cmplot.R
# 【功能定位】GWAS 全基因组结果批量绘制曼哈顿图（Manhattan）与 QQ 图，并计算基因组膨胀系数 λGC
# 【原始来源】整理自 <project:ucd-attila>/analysis/plot_hf_gcta_cmplot.R
#
# 【关键参数（命令行传入）】
#   1. gwas_dir     : 分染色体 GWAS 结果目录（包含 chr1..chrN 文件）
#   2. file_pattern : 文件名模板（含 %d 占位符，例如 "chr%d_fastGWA.fastGWA"）
#   3. n_chr        : 常染色体数量（绵羊 26 / 牛或山羊 29 / 人 22）
#   4. out_dir      : 输出目录（生成 Manhattan PNG、QQ PNG 与 λGC 汇总 TSV）
#   5. prefix       : 输出文件前缀与图题标签
#
# 【注意事项 / 踩坑提示】
#   1. 严格拦截 P = 0：若 GWAS 结果中出现精确 P = 0，脚本直接报错中止，防止 -log10(0)=Inf 静默破坏图像。
#   2. 双显著阈值线：默认同时绘制全基因组显著线（5e-8）与 Bonferroni 校正线（0.05 / 有效 SNP 数）。
#   3. 内存友好读取：使用 data.table::fread(select=...) 仅加载 CHR/SNP/POS/P 四列，避免千万级 SNP 爆内存。
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(CMplot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: 02_gwas_manhattan_qq_cmplot.R <gwas_dir> <file_pattern> <n_chr> <out_dir> <prefix>")
}

gwas_dir     <- normalizePath(args[[1]], mustWork = TRUE)
file_pattern <- args[[2]]
n_chr        <- as.integer(args[[3]])
out_dir      <- args[[4]]
prefix       <- args[[5]]

if (!is.finite(n_chr) || n_chr < 1L) stop("Invalid n_chr: ", args[[3]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

# Validate all chromosome files exist and are non-empty before loading
files <- file.path(gwas_dir, sprintf(file_pattern, seq_len(n_chr)))
missing_files <- files[!file.exists(files) | file.info(files)$size == 0]
if (length(missing_files) > 0L) {
  stop("Missing or empty chromosome files: ", paste(basename(missing_files), collapse = ", "))
}

# Read only required columns per chromosome to keep peak RAM low
chunks <- vector("list", n_chr)
zero_p_count <- 0L
for (chr in seq_len(n_chr)) {
  d <- fread(files[[chr]], select = c("CHR", "SNP", "POS", "P"), showProgress = FALSE)
  d[, `:=`(CHR = as.integer(CHR), POS = as.numeric(POS), P = as.numeric(P))]
  d <- d[CHR == chr & is.finite(POS) & is.finite(P) & P >= 0 & P <= 1]
  zero_p_count <- zero_p_count + sum(d$P == 0)
  chunks[[chr]] <- d
}

dt <- rbindlist(chunks, use.names = TRUE)
if (!nrow(dt)) stop("No valid SNP rows retained after QC filtering.")
if (zero_p_count > 0L) {
  stop("Detected ", zero_p_count, " SNPs with exact P = 0; inspect upstream GWAS output before plotting.")
}

setorder(dt, CHR, POS)

# Compute genomic inflation factor (lambda_GC) and Bonferroni threshold
lambda_gc <- median(qchisq(dt$P, df = 1, lower.tail = FALSE), na.rm = TRUE) /
  qchisq(0.5, df = 1, lower.tail = FALSE)
bonf_thr <- 0.05 / nrow(dt)
gws_thr  <- 5e-8

pmap <- data.frame(SNP = dt$SNP, Chromosome = dt$CHR, Position = dt$POS, Pvalue = dt$P)

# Render publication-style Manhattan plot
CMplot(
  pmap, plot.type = "m", LOG10 = TRUE,
  threshold = c(gws_thr, bonf_thr),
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

# Render QQ plot with 95% confidence band and lambda_GC in title
CMplot(
  pmap, plot.type = "q", LOG10 = TRUE, threshold = NULL,
  col = "#4197D8", pch = 19, cex = c(0.55, 0.8, 0.8),
  main = sprintf("%s | QQ | lambdaGC = %.3f", prefix, lambda_gc),
  file = "png", file.name = paste0(prefix, "_QQ"),
  file.output = TRUE, verbose = FALSE, width = 7, height = 6,
  conf.int = TRUE
)

# Export QC summary table for downstream audit
summary_dt <- data.table(
  prefix = prefix,
  n_chromosomes = n_chr,
  n_snps = nrow(dt),
  lambda_gc = round(lambda_gc, 4),
  bonferroni_threshold = bonf_thr,
  n_gws_5e8 = sum(dt$P < gws_thr),
  n_bonf = sum(dt$P < bonf_thr)
)
fwrite(summary_dt, file.path(out_dir, paste0(prefix, "_gwas_qc_summary.tsv")), sep = "\t")
message(sprintf("[OK] %s: %d SNPs, lambdaGC=%.4f, GWS=%d", prefix, nrow(dt), lambda_gc, sum(dt$P < gws_thr)))
