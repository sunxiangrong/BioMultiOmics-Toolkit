#!/usr/bin/env Rscript

# ========================================
# 高质量 GWAS 绘图脚本（Manhattan + QQ）
# 支持外部参数输入与栅格化选项
# ========================================
# 输入文件示例（制表符分隔）
# | Chr | SNP  | bp    | p      |
# | --- | ---- | ----- | ------ |
# | 1   | rs1  | 10234 | 0.003  |
# | 1   | rs2  | 45000 | 0.0005 |
# | 2   | rs10 | 30000 | 1e-6   |
# ========================================
# # 1. 运行（普通绘图）
# Rscript plot_GWAS.R -i gwas.txt -o manhattan.pdf
# 
# # 2. 栅格化绘图（推荐大数据集）
# Rscript plot_GWAS.R -i gwas.txt -o manhattan_raster.png -r
# 
# # 3. 自定义标题
# Rscript plot_GWAS.R -i gwas.txt -o result.pdf -t "Ear Length GWAS"
# ========================================
# 加载包
suppressMessages({
  library(ggplot2)
  library(ggrastr)
  library(dplyr)
  library(optparse)
})

# ----------------------------------------
# 命令行参数设置
# ----------------------------------------
option_list <- list(
  make_option(c("-i", "--input"), type="character", help="输入 GWAS 文件路径 (含列: Chr, SNP, bp, p)", metavar="character"),
  make_option(c("-o", "--output"), type="character", default="GWAS_plot.pdf", help="输出图像路径 [默认: %default]", metavar="character"),
  make_option(c("-r", "--raster"), action="store_true", default=FALSE, help="是否使用栅格化绘图 [默认: FALSE]"),
  make_option(c("-t", "--title"), type="character", default="GWAS Manhattan Plot", help="图标题 [默认: %default]", metavar="character")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ----------------------------------------
# 参数检查
# ----------------------------------------
if (is.null(opt$input)) {
  stop("❌ 必须提供输入文件路径，例如: Rscript plot_GWAS.R -i data.txt [-o out.pdf] [-r]")
}

# ----------------------------------------
# 数据读取
# ----------------------------------------
gwas_data <- read.table(opt$input, header=TRUE, sep="\t", stringsAsFactors=FALSE)
if (!all(c("Chr", "bp", "p") %in% colnames(gwas_data))) {
  stop("❌ 输入文件必须包含列: Chr, bp, p")
}

# ----------------------------------------
# 数据准备
# ----------------------------------------
gwas_data <- gwas_data %>%
  arrange(Chr, bp) %>%
  mutate(chr = as.factor(Chr)) %>%
  group_by(chr) %>%
  mutate(pos_cum = bp + cumsum(c(0, diff(bp)))) %>%
  ungroup()

axis_df <- gwas_data %>%
  group_by(chr) %>%
  summarize(center = mean(pos_cum))

# ----------------------------------------
# 绘制 Manhattan 图
# ----------------------------------------
manhattan_plot <- ggplot(gwas_data, aes(x=pos_cum, y=-log10(p), color=as.factor(chr))) +
  {
    if (opt$raster) ggrastr::geom_point_rast(size=0.6, alpha=0.8) else geom_point(size=0.6, alpha=0.8)
  } +
  scale_color_manual(values=rep(c("#276FBF", "#183059"), length.out=length(unique(gwas_data$chr)))) +
  scale_x_continuous(label=axis_df$chr, breaks=axis_df$center) +
  labs(x="Chromosome", y=expression(-log[10](p)), title=opt$title) +
  theme_bw(base_size=14) +
  theme(
    legend.position="none",
    panel.border=element_blank(),
    panel.grid.major.x=element_blank(),
    panel.grid.minor.x=element_blank(),
    axis.text.x=element_text(angle=45, hjust=1)
  )

# ----------------------------------------
# 输出图像
# ----------------------------------------
ggsave(opt$output, manhattan_plot, width=10, height=5, dpi=300)
cat(paste0("✅ 图像已保存至: ", normalizePath(opt$output), "\n"))
