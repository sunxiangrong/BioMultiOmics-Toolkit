#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】01_colocalization_gwas_ieqtl.R
# 【功能定位】GWAS 汇总统计与细胞类型互作 ieQTL（或 bulk eQTL）的分染色体贝叶斯共定位（coloc.abf）
# 【原始来源】整理自 <project:sheepgtex-eqtl-ieqtl>/scripts/gwas_ieqtl_coloc.R
#
# 【关键参数（命令行传入）】
#   1. gwas_base_dir   : 按性状分子目录的 GWAS 根目录（每个性状下包含 chr1.tsv .. chrN.tsv）
#   2. ieqtl_file      : ieQTL 汇总表（必需列：pheno_id, variant_id, af, beta_g2, beta_se_g2, pval_g2）
#   3. tissue          : 组织名标签
#   4. cell_type       : 细胞类型标签
#   5. n_ieqtl         : ieQTL 样本量（正整数）
#   6. out_dir         : 输出目录（按性状生成 GWAS_<trait>_ieQTL.pph4）
#   7. min_shared_snps : 单个基因最少共享 SNP 数阈值（建议 >= 20 或 >= 50）
#   8. n_chr           : 常染色体数量（绵羊 26 / 牛或山羊 29 / 人 22，默认 26）
#   9. trait_filter    : [可选] 仅运行指定单个性状
#
# 【注意事项 / 踩坑提示】
#   1. 坐标系与变异 ID 对齐：GWAS 的 SNP 列必须与 ieQTL 的 variant_id 格式完全一致（如 chr_pos_ref_alt），且基于同一参考基因组。
#   2. 等位基因方向：coloc.abf 使用 beta^2 / varbeta，对单边翻转不敏感，但下游方向一致性判断前仍须完成等位基因对齐。
#   3. 阈值解释：通常以 PPH4 >= 0.8 判定强共定位；PPH3 >= 0.8 表示同区域存在独立双信号而非共享因果变异。
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(7L, 8L, 9L)) {
  stop(paste(
    "Usage: 01_colocalization_gwas_ieqtl.R <gwas_base_dir> <ieqtl_file>",
    "<tissue> <cell_type> <n_ieqtl> <out_dir> <min_shared_snps> [n_chr=26] [trait]"
  ))
}

gwas_base_dir   <- args[[1]]
ieqtl_file      <- args[[2]]
tissue          <- args[[3]]
cell_type       <- args[[4]]
n_ieqtl         <- as.integer(args[[5]])
out_dir         <- args[[6]]
min_shared_snps <- as.integer(args[[7]])
n_chr           <- if (length(args) >= 8L) as.integer(args[[8]]) else 26L
trait_filter    <- if (length(args) == 9L) args[[9]] else NULL

# Validate required ieQTL columns and sample size before processing
required_ieqtl <- c("pheno_id", "variant_id", "af", "beta_g2", "beta_se_g2", "pval_g2")
ieqtl <- fread(ieqtl_file)
missing_ieqtl <- setdiff(required_ieqtl, names(ieqtl))
if (length(missing_ieqtl) > 0L) stop("Missing ieQTL columns: ", paste(missing_ieqtl, collapse = ", "))
if (!is.finite(n_ieqtl) || n_ieqtl <= 0L) stop("Invalid n_ieqtl: ", args[[5]])
if (!is.finite(min_shared_snps) || min_shared_snps < 1L) stop("Invalid min_shared_snps: ", args[[7]])
if (!is.finite(n_chr) || n_chr < 1L) stop("Invalid n_chr: ", n_chr)

ieqtl[, chrom := sub("_.*$", "", variant_id)]
ieqtl <- ieqtl[
  is.finite(af) & af > 0 & af < 1 &
    is.finite(beta_g2) & is.finite(beta_se_g2) & beta_se_g2 > 0 &
    is.finite(pval_g2)
]
setkey(ieqtl, variant_id)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
trait_dirs <- list.dirs(gwas_base_dir, recursive = FALSE, full.names = TRUE)
if (!is.null(trait_filter)) {
  trait_dirs <- trait_dirs[basename(trait_dirs) == trait_filter]
  if (length(trait_dirs) == 0L) {
    stop("Requested trait_filter '", trait_filter, "' not found under ", gwas_base_dir)
  }
}

for (trait_dir in trait_dirs) {
  trait <- basename(trait_dir)
  outfile <- file.path(out_dir, paste0("GWAS_", trait, "_ieQTL.pph4"))
  if (file.exists(outfile)) file.remove(outfile)
  wrote_header <- FALSE

  for (chr_num in seq_len(n_chr)) {
    gwas_file <- file.path(trait_dir, paste0("chr", chr_num, ".tsv"))
    if (!file.exists(gwas_file) || file.info(gwas_file)$size <= 30) next

    gwas <- fread(gwas_file)
    # Require explicit sample size column N to avoid biased se/MAF-based N approximations
    required_gwas <- c("SNP", "Freq", "b", "se", "p", "N")
    missing_gwas <- setdiff(required_gwas, names(gwas))
    if (length(missing_gwas) > 0L) {
      stop("Missing GWAS columns in ", gwas_file, ": ", paste(missing_gwas, collapse = ", "))
    }

    # Filter out invalid summary statistics and deduplicate by SNP ID
    gwas <- unique(gwas[
      is.finite(Freq) & Freq > 0 & Freq < 1 &
        is.finite(b) & is.finite(se) & se > 0 &
        is.finite(p) & is.finite(N) & N > 0
    ], by = "SNP")
    if (nrow(gwas) == 0L) next

    gwas[, maf := pmin(Freq, 1 - Freq)]
    n_gwas <- as.integer(round(median(gwas$N, na.rm = TRUE)))
    if (!is.finite(n_gwas) || n_gwas <= 0L) next

    iq <- ieqtl[chrom == as.character(chr_num)]
    if (nrow(iq) == 0L) next
    merged <- merge(gwas, iq, by.x = "SNP", by.y = "variant_id")
    if (nrow(merged) == 0L) next

    for (gene in unique(merged$pheno_id)) {
      x <- unique(merged[pheno_id == gene], by = "SNP")
      if (nrow(x) < min_shared_snps) next

      d1 <- list(beta = x$b, varbeta = x$se^2, snp = x$SNP, type = "quant",
                 N = rep(n_gwas, nrow(x)), MAF = x$maf)
      d2 <- list(beta = x$beta_g2, varbeta = x$beta_se_g2^2, snp = x$SNP, type = "quant",
                 N = rep(n_ieqtl, nrow(x)), MAF = pmin(x$af, 1 - x$af))

      res <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
      if (is.null(res)) next

      out <- as.data.table(as.list(res$summary))
      out[, `:=`(
        SNP = x$SNP[which.min(x$p)],
        phenotype = gene,
        chrom = paste0("chr", chr_num),
        tissue = tissue,
        cell_type = cell_type,
        trait = trait,
        n_gwas = n_gwas,
        n_ieqtl = n_ieqtl
      )]
      fwrite(out, outfile, sep = "\t", append = wrote_header, col.names = !wrote_header)
      wrote_header <- TRUE
    }
  }
  message("[OK] Finished coloc for trait=", trait, " -> ", outfile)
}
