library(ggplot2)
library(tidyr)
library(ggview)

# 创建数据框（基于更新后的数据）
data <- data.frame(
  rank = c("Phylum", "Class", "Order", "Family", "Genus", "Species"),
  known = c(100, 109/110*100, 292/305*100, 529/602*100, 974/1384*100, 373/1681*100),
  unclassified = c(0, 1/110*100, 13/305*100, 73/602*100, 410/1384*100, 1308/1681*100)
)

# 定义赢家和输家的颜色（固定分配给每个数据集）
known_colors <- c(
  "Phylum" = "#F37171",
  "Class" = "#F37171",
  "Order" = "#F37171",
  "Family" = "#F37171",
  "Genus" = "#F37171",
  "Species" = "#F37171"
)

unclassified_colors <- c(
  "Phylum" = "#8CBAE0",
  "Class" = "#8CBAE0",
  "Order" = "#8CBAE0",
  "Family" = "#8CBAE0",
  "Genus" = "#8CBAE0",
  "Species" = "#8CBAE0"
)

data_long <- pivot_longer(data, cols = c(known, unclassified), names_to = "Category", values_to = "Count")

# 根据数据集和类别分配颜色
data_long$Color <- NA # 初始化颜色列
for (otu in unique(data_long$rank)) {
  data_long$Color[data_long$rank == otu & data_long$Category == "known"] <- known_colors[otu]
  data_long$Color[data_long$rank == otu & data_long$Category == "unclassified"] <- unclassified_colors[otu]
}

data_long$rank <- factor(data_long$rank, levels = c("Phylum", "Class", "Order", "Family", "Genus", "Species"))

# 绘制堆叠柱状图
p <- ggplot(data_long, aes(x = rank, y = Count, fill = interaction(rank, Category))) +
  geom_bar(stat = "identity", position = "stack", width = 0.5, color = "black", size = 0.2) + # 使用堆叠模式
  scale_fill_manual(
    values = setNames(data_long$Color, 
                      paste(data_long$rank, data_long$Category, sep = ".")) # 确保颜色映射与数据一致
  ) +
  scale_y_continuous(
    expand = c(0, 0),     # 移除默认的扩展空间
    limits = c(0, NA)      # 强制 y 轴从 0 开始
  ) +
  labs(y = "Relative contribution (%)") + 
  labs(x = "") +# 设置y轴标签
  theme_minimal() + # 使用简洁主题
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # 调整x轴标签角度
    legend.position = "none", # 不显示图例
    panel.grid.major = element_blank(), # 删除主网格线
    panel.grid.minor = element_blank(), # 删除次网格线
    axis.line = element_line(color = "black", linewidth = 0.2), # 添加x轴和y轴的轴线
    axis.ticks = element_line(color = "black", linewidth = 0.2), # 增加刻度线
  )

view_plot <- p + canvas(width =7, height =7)
print(view_plot)

ggsave("/mnt/c/Users/16376/Desktop/博士课题/图片绘制/Fig2/FigS3_all_lineages.pdf", plot = p, width = 7, height = 7)

