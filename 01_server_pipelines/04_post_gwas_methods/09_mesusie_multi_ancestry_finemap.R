#!/usr/bin/env Rscript
# ==============================================================================
# 【脚本名称】09_mesusie_multi_ancestry_finemap.R
# 【功能定位】跨群体/双品种联合精细定位（MESuSiE）：自动等位基因对齐、局部 LD 矩阵构建与可信集分类
# 【原始来源】整理自 SheepGTEx 跨群体精细定位脚本（MESuSiE.R），并修复了高 PIP 索引对齐至最终共同 SNP 集的问题
#
# 【关键参数（命令行传入）】
#   1. sumfile1     : 群体 1 区域 GWAS 汇总统计（必需列：CHR_POS, CHR, POS, REF, ALT, MAF, BETA, SE, Z, N）
#   2. sumfile2     : 群体 2 区域 GWAS 汇总统计（同上）
#   3. plinkprefix1 : 群体 1 PLINK 基因型前缀（.bed/.bim/.fam）
#   4. plinkprefix2 : 群体 2 PLINK 基因型前缀（.bed/.bim/.fam）
#   5. outprefix    : 输出前缀（生成 <prefix>.pip_cs.tsv 与 <prefix>.high_pip.tsv）
#   6. pop1_label   : [可选] 群体 1 标签（默认 "Pop1"）
#   7. pop2_label   : [可选] 群体 2 标签（默认 "Pop2"）
#   8. max_L        : [可选] 最大因果效应数 L（默认 10）
#
# 【注意事项 / 踩坑提示】
#   1. 等位基因翻转：脚本自动调用 MESuSiE::allele_flip 对齐群体 2 的 BETA 与 Z 方向至群体 1 参考等位基因。
#   2. LD 矩阵与索引一致性：仅保留两群体汇总统计与两套 BIM 四方共同 SNP，并按相同顺序计算 LD 相关矩阵与输出 PIP/CS。
#   3. 缺失基因型插补：计算局部 LD 矩阵时对缺失基因型按位点均值填充，避免出现 NA 相关系数。
# ==============================================================================

suppressPackageStartupMessages({
  library(MESuSiE)
  library(data.table)
  library(dplyr)
  library(snpStats)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L || length(args) > 8L) {
  stop(paste(
    "Usage: 09_mesusie_multi_ancestry_finemap.R <sumfile1> <sumfile2>",
    "<plinkprefix1> <plinkprefix2> <outprefix> [pop1=Pop1] [pop2=Pop2] [L=10]"
  ))
}

sumfile1     <- args[[1]]
sumfile2     <- args[[2]]
plinkprefix1 <- args[[3]]
plinkprefix2 <- args[[4]]
outprefix    <- args[[5]]
pop1_label   <- if (length(args) >= 6L) args[[6]] else "Pop1"
pop2_label   <- if (length(args) >= 7L) args[[7]] else "Pop2"
max_L        <- if (length(args) == 8L) as.integer(args[[8]]) else 10L

for (f in c(sumfile1, sumfile2, paste0(plinkprefix1, ".bed"), paste0(plinkprefix2, ".bed"))) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}
dir.create(dirname(outprefix), recursive = TRUE, showWarnings = FALSE)

# 1. Load & MAF-filter GWAS summary statistics
maf_thr <- 0.001
req_cols <- c("CHR_POS", "CHR", "POS", "REF", "ALT", "MAF", "BETA", "SE", "Z", "N")
sum1 <- fread(sumfile1)
sum2 <- fread(sumfile2)
for (nm in c("sumfile1", "sumfile2")) {
  df_chk <- if (nm == "sumfile1") sum1 else sum2
  miss <- setdiff(req_cols, names(df_chk))
  if (length(miss) > 0L) stop("Missing columns in ", nm, ": ", paste(miss, collapse = ", "))
}

sum1 <- sum1 %>% filter(MAF > maf_thr, MAF < 1 - maf_thr)
sum2 <- sum2 %>% filter(MAF > maf_thr, MAF < 1 - maf_thr)

# Intersect common SNPs and harmonize alleles of population 2 to population 1
common_sum <- find_common_snps(sum1, sum2)
sum1_sub <- sum1 %>% filter(CHR_POS %in% common_sum) %>% arrange(match(CHR_POS, common_sum))
sum2_sub <- sum2 %>% filter(CHR_POS %in% common_sum) %>% arrange(match(CHR_POS, common_sum))
sum2_flip <- allele_flip(sum1_sub, sum2_sub)

# 2. Harmonize with both PLINK reference panels
bim1 <- fread(paste0(plinkprefix1, ".bim")) %>% rename(CHR = V1, CHR_POS = V2, POS = V4, ALT = V5, REF = V6)
bim2 <- fread(paste0(plinkprefix2, ".bim")) %>% rename(CHR = V1, CHR_POS = V2, POS = V4, ALT = V5, REF = V6)

common_bim  <- find_common_snps(bim1, bim2)
bim1_sub    <- bim1 %>% filter(CHR_POS %in% common_bim)
common_all  <- find_common_snps(sum1_sub, bim1_sub)
if (length(common_all) < 5L) stop("Too few shared SNPs across GWAS and both LD panels: ", length(common_all))

sum1_used <- sum1_sub %>% filter(CHR_POS %in% common_all) %>% arrange(match(CHR_POS, common_all))
sum2_used <- sum2_flip %>% filter(CHR_POS %in% common_all) %>% arrange(match(CHR_POS, common_all))

# 3. Build per-population in-sample LD correlation matrices
create_ld_matrix <- function(geno_prefix, snp_list) {
  geno_data <- read.plink(paste0(geno_prefix, ".bed"), select.snps = snp_list)
  mat <- as(geno_data$genotypes, "numeric")
  mat <- mat[, match(snp_list, geno_data$map$snp.name), drop = FALSE]
  mat <- apply(mat, 2, function(col) {
    col[is.na(col)] <- mean(col, na.rm = TRUE)
    col
  })
  ld <- cov2cor(crossprod(scale(mat)))
  rownames(ld) <- snp_list
  colnames(ld) <- snp_list
  return(ld)
}

ld1 <- create_ld_matrix(plinkprefix1, common_all)
ld2 <- create_ld_matrix(plinkprefix2, common_all)

# 4. Run MESuSiE core joint fine-mapping
summ_list <- organize_gwas(
  sum1_used %>% rename(SNP = CHR_POS),
  sum2_used %>% rename(SNP = CHR_POS),
  c(pop1_label, pop2_label)
)
ld_list <- organize_ld(ld1, ld2, summ_list)
res <- meSuSie_core(ld_list, summ_list, L = max_L)

# 5. Export full PIP + credible-set annotations and high-PIP (>0.5) classifications
out_df <- as.data.frame(cbind(
  SNP = rownames(ld1), cs = NA_character_, category = NA_character_,
  PIP = res$pip, res$pip_config
))
for (cs_name in names(res$cs$cs)) {
  cs_snps <- rownames(ld1)[res$cs$cs[[cs_name]]]
  out_df$cs[out_df$SNP %in% cs_snps] <- cs_name
  out_df$category[out_df$SNP %in% cs_snps] <- res$cs$cs_category[[cs_name]]
}
fwrite(out_df, paste0(outprefix, ".pip_cs.tsv"), sep = "\t")

# High-PIP (> 0.5) configuration classification aligned strictly to sum1_used
high_idx <- which(res$pip > 0.5)
if (length(high_idx) > 0L) {
  cfg_sub <- res$pip_config[high_idx, , drop = FALSE]
  max_val <- apply(cfg_sub, 1, max)
  max_col <- apply(cfg_sub, 1, function(x) colnames(cfg_sub)[which.max(x)])
  high_df <- data.frame(
    SNP = sum1_used$CHR_POS[high_idx],
    PIP = res$pip[high_idx],
    MaxConfigProb = max_val,
    TopConfig = max_col,
    Classification = ifelse(max_val > 0.5, max_col, "none")
  )
  fwrite(high_df, paste0(outprefix, ".high_pip.tsv"), sep = "\t")
}

message(sprintf("[OK] MESuSiE finished (%d SNPs, L=%d, high-PIP=%d) -> %s.pip_cs.tsv",
                length(common_all), max_L, length(high_idx), outprefix))
