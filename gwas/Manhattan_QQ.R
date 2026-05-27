#!/usr/bin/env Rscript

# =========================================================================
# Object: Publication-ready Manhattan & QQ Plot (Powered by patchwork)
# Output: Simultaneous High-Res PNG (300 DPI) and Vector PDF
# Dependency: ggplot2, dplyr, patchwork
# =========================================================================

# 1. 加载必备包 (换回无缝依赖的 patchwork)
packages <- c("ggplot2", "dplyr", "patchwork")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# 2. 接收命令行参数
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("用法错误！请提供参数: Rscript script.R <pvalue.txt> <sites_number> <traits_name>")
}

input_file   <- args[1]
sites_number <- as.numeric(args[2])
trait_name   <- args[3]

sig_threshold <- -log10(0.05 / sites_number)

# 3. 读取并清洗数据
cat("=> 正在读取并处理 GWAS 数据...\n")
data <- read.table(input_file, header = TRUE)
data <- data %>% filter(!is.na(P) & P > 0 & P <= 1)

# =========================================================================
# ������ 核心 Bug 修复：将任何形式的 CHR 强制转换为数字因子，完美解决 %% 2 报错
# =========================================================================
data$CHR_factor <- as.numeric(as.factor(data$CHR))

# 4. 数据变换：Manhattan X轴累计位置
data_manhattan <- data %>%
  group_by(CHR) %>%
  summarise(chr_len = max(BP), .groups = 'drop') %>%
  mutate(tot = cumsum(as.numeric(chr_len)) - chr_len) %>%
  select(-chr_len) %>%
  left_join(data, ., by = c("CHR" = "CHR")) %>%
  arrange(CHR_factor, BP) %>%
  mutate(BPcum = BP + tot,
         logP = -log10(P),
         # 使用转换后的纯数字求余数，绝不报错
         color_group = CHR_factor %% 2) 

axis_df <- data_manhattan %>% 
  group_by(CHR) %>% 
  summarize(center = (max(BPcum) + min(BPcum)) / 2, .groups = 'drop')

sci_colors <- c("#2C3E50", "#3498DB") 

# =========================================================================
# 5. 绘制主图 (Manhattan Plot)
# =========================================================================
cat("=> 正在绘制 Manhattan 图...\n")
p_manhattan <- ggplot(data_manhattan, aes(x = BPcum, y = logP)) +
  # 映射刚刚计算好的纯数字颜色分组
  geom_point(aes(color = as.factor(color_group)), alpha = 0.7, size = 1.2, shape = 16) +
  scale_color_manual(values = sci_colors) +
  scale_x_continuous(label = axis_df$CHR, breaks = axis_df$center, expand = c(0.01, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  geom_hline(yintercept = sig_threshold, color = "#E74C3C", linetype = "twodash", linewidth = 0.8) +
  labs(x = "Chromosome", y = expression(paste("-log"[10], "(", italic("P"), ")")), title = trait_name) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

# =========================================================================
# 6. 绘制副图 (QQ Plot)
# =========================================================================
cat("=> 正在绘制 QQ 图...\n")
qq_df <- data.frame(
  Observed = sort(-log10(data$P), decreasing = FALSE),
  Expected = -log10(ppoints(length(data$P)))
)

p_qq <- ggplot(qq_df, aes(x = Expected, y = Observed)) +
  geom_abline(intercept = 0, slope = 1, color = "#E74C3C", linetype = "dashed", linewidth = 0.8) +
  geom_point(color = "#2C3E50", alpha = 0.7, size = 1.2, shape = 16) +
  labs(x = expression(paste("Expected -log"[10], "(", italic("P"), ")")),
       y = expression(paste("Observed -log"[10], "(", italic("P"), ")")), 
       title = "Q-Q Plot") +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

# =========================================================================
# 7. patchwork 魔法：稳定拼图并导出
# =========================================================================
cat("=> 正在利用 patchwork 合并图像并导出...\n")

# 完美的 3:1 宽度拼接
final_plot <- p_manhattan + p_qq + plot_layout(widths = c(3, 1))

# 定义输出文件名
out_pdf <- paste0(trait_name, "_Manhattan_QQ.pdf")
out_png <- paste0(trait_name, "_Manhattan_QQ.png")

# 导出
ggsave(filename = out_pdf, plot = final_plot, width = 16, height = 5, dpi = 300)
ggsave(filename = out_png, plot = final_plot, width = 16, height = 5, dpi = 300, bg = "white")

cat(paste0("✅ 绘图圆满完成！结果已保存至:\n  - ", out_pdf, "\n  - ", out_png, "\n"))
