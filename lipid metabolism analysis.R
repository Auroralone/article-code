setwd("")
#合并数据
# 读取三个CSV文件（假设第一列为行名）
df_vip <- read.csv("RP17all_oplsda_vip.csv", row.names = 1, check.names = FALSE)
df_scale <- read.csv("RP17all_scale.csv", row.names = 1, check.names = FALSE)
df_ttest <- read.csv("RP17all_t_test.csv", row.names = 1, check.names = FALSE)

# 检查行名是否一致（可选，用于诊断）
common_rows <- intersect(intersect(rownames(df_vip), rownames(df_scale)), rownames(df_ttest))
cat("共同行数:", length(common_rows), "\n")

# 按行名合并三个数据框
# 先合并两个，再合并第三个
df_combined <- merge(df_vip, df_scale, by = 0, all = TRUE, suffixes = c("_vip", "_scale"))
row.names(df_combined)=df_combined[,1]
df_combined=df_combined[,-1] 
df_combined <- merge(df_combined, df_ttest, by = 0, all = TRUE, suffixes = c("", "_ttest"))

# 将行名从Row.names列还原
rownames(df_combined) <- df_combined$Row.names
df_combined$Row.names <- NULL

# 检查并处理可能的重复列名（如果没有重复可跳过此步）
# colnames(df_combined) <- make.unique(colnames(df_combined))

# 查看结果摘要
dim(df_combined)
head(df_combined)

# 保存合并后的数据
write.csv(df_combined, "RP17all_combined.csv", quote = FALSE)
write.table(df_combined, file = "RP17all_combined.txt", sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)

###加载R包
library(tidyverse)
# 读取数据文件
datExpr0<-read.csv("RP17all_combined.csv",row.names = 1)
write.table(datExpr0, file = "RP17all_combined.txt", sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)
result <- datExpr0[grepl("^CE|^TG", row.names(datExpr0)) & datExpr0$FDR < 0.05, ]
write.table(datExpr0, file = "RP17CE+TG_FDR0.05_combined.txt", sep = "\t", row.names = TRUE, col.names = TRUE)
write.csv(datExpr0, "RP17CE+TG_FDR0.05_combined.csv", row.names = T)
raw_data_file <- "Lipidomics Data_RP17TGCE2.csv"
raw_data <- read.csv(raw_data_file, row.names = 1, stringsAsFactors = FALSE)

significant_rows <- row.names(result)
filtered_data <- raw_data[row.names(raw_data) %in% significant_rows, ]
write.table(filtered_data, file = "RP17_significant_CE_TG_data.txt", 
            sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)
write.csv(filtered_data, file = "RP17_significant_CE_TG_data.csv", row.names = T)
install.packages("GetoptLong")
install.packages("clue")
install.packages("eulerr")
# 2. 从Bioconductor安装ComplexHeatmap（这才是正确来源）
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")

library(RColorBrewer)
library(eulerr)
library(glue)
library(RColorBrewer)

#绘制分组热图
# 1. 安装和加载必要的包
if (!require("ComplexHeatmap")) {
  if (!require("BiocManager")) install.packages("BiocManager")
  BiocManager::install("ComplexHeatmap")
}
if (!require("RColorBrewer")) install.packages("RColorBrewer")
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)

# 2. 读取数据
df <- read.csv("RP17_significant_CE_TG_data.csv", row.names = 1, check.names = FALSE)
df <- t(scale(t(df)))
mat <- as.matrix(df)

# 3. 准备分组信息
row_groups <- factor(ifelse(grepl("CE", rownames(mat)), "CE", "TG"), levels = c("CE", "TG"))
col_groups <- factor(ifelse(grepl("R17", colnames(mat)), "R17", "P17"), levels = c("P17", "R17"))

# 4. 定义颜色方案
hm_col <- colorRamp2(c(min(mat), 0, max(mat)), c("#0571B0", "white", "#E66101"))
row_col <- c("CE" = "#f1d2d0", "TG" = "#c6e1ee")
col_col <- c("P17" = "#377EB8", "R17" = "#FF6B6B")

# 5. 创建注释对象
row_ha <- rowAnnotation(Group = row_groups, 
                        col = list(Group = row_col),
                        annotation_width = unit(1, "cm"))
col_ha <- HeatmapAnnotation(Group = col_groups, 
                            col = list(Group = col_col),
                            annotation_height = unit(1, "cm"))

# 6. 绘制分组热图
ht <- Heatmap(mat,
              name = "Expression",
              col = hm_col,
              row_split = row_groups,     # 按CE/TG分组
              column_split = col_groups,  # 按P17/R17分组
              cluster_rows = TRUE,        # 对行聚类
              cluster_columns = TRUE,     # 对列聚类
              row_names_side = "left",
              column_names_side = "bottom",
              top_annotation = col_ha,    # 列分组注释
              right_annotation = row_ha,  # 行分组注释
              show_row_names = TRUE,
              show_column_names = TRUE,
              row_title = "Metabolites (CE/TG)",
              column_title = "Samples (P17/R17)")

ht <- Heatmap(mat,
              name = "Expression",
              col = hm_col,
              row_split = row_groups,      # 保留行分组
              column_split = col_groups,   # 保留列分组
              cluster_rows = T,         # 除行聚类树
              cluster_columns = T,      # 除列聚类树
              show_row_names = FALSE,       # 隐藏行名
              show_column_names = FALSE,    # 隐藏列名
              show_row_dend = FALSE,        # 隐藏行树状图
              show_column_dend = FALSE,     # 隐藏列树状图
              top_annotation = col_ha,      # 保留列分组颜色
              right_annotation = row_ha,    # 保留行分组颜色
              row_title = NULL,             # 移除行标题
              column_title = NULL,          # 移除列标题
              heatmap_legend_param = list(
                title = "Z-score",
                legend_height = unit(4, "cm")
              ))


# 7. 显示图形
draw(ht)

#绘制雷达图
library(tidyverse)      # 数据处理和可视化
library(ggiraphExtra)   # 绘制雷达图的ggRadar()函数
library(readxl)         # 读取Excel文件
library(ggh4x)          # 图形增强
library(scales)         # 比例尺调整
library(cowplot)        # 图形组合

# ==================== 数据导入与检查 ====================
# 读取Excel数据
install.packages("D:/edge download/ggiraphExtra-master", 
                 repos = NULL, 
                 type = "source",  # 必须是source
                 dependencies = TRUE)
install.packages('ggh4x')
setwd("")


# 读入数据
data <- read_excel("data.xlsx")

# 转换数据格式：每个脂质作为一列
wide_data <- data %>%
  pivot_wider(
    names_from = name,
    values_from = `log2(FC)`,
    values_fill = 0
  )



# 设置颜色 - 使用更深的颜色
col <- c("#559d3c")  # 更深的绿色

# 计算全局最大值
numeric_cols <- sapply(wide_data, is.numeric)
global_max <- max(as.matrix(wide_data[, numeric_cols]), na.rm = TRUE) * 1.5

# 绘制雷达图（使用分面）
p <- ggRadar(
  data = wide_data,
  aes(color = cluster, fill = cluster),
  rescale = FALSE,
  legend.position = "none",
  size = 1.2,  # 增加点的大小
  alpha = 0.3   # 增加透明度，使颜色更深
)

# 添加分面和样式
p +
  facet_wrap2(
    ~cluster, 
    nrow = 1,
    strip = strip_nested(
      background_x = elem_list_rect(fill = alpha(col, alpha = 0.5))
    )
  ) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  scale_y_continuous(
    limits = c(0, global_max),
    breaks = seq(0, global_max, length.out = 2)
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(linewidth = 0.2, color = "black"),
    panel.grid.major = element_line(linewidth = 0.2),
    strip.background = element_blank(),
    strip.text = element_text(size = 9, face = "bold"),
    axis.text = element_text(size = 8, color = "black"),
    axis.text.y = element_blank(),
    axis.line = element_blank(),
    legend.position = "none",
    plot.margin = margin(0.2, 0.2, 0.2, 0.2, "cm")
  )

p + 
  facet_wrap2(~cluster, nrow = 1,
              strip = strip_nested(background_x = elem_list_rect(fill = alpha(col, alpha = 0.5)))) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  scale_y_continuous(
    limits = c(0, global_max),
    breaks = seq(0, global_max * 0.5, length.out = 2)  # 网格圈只到80%的位置
  ) +
  theme_bw(base_size = 5) +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(linewidth = 0.2, color = "black"),
    panel.grid.major = element_line(linewidth = 0.5),
    strip.background = element_rect(linewidth = 0.4, color = "black"),
    strip.text = element_text(size = 8),
    axis.text = element_text(size = 4, color = "black"),
    axis.text.y = element_blank(),
    axis.line = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, "cm")
  )

p + 
  facet_wrap2(~cluster, nrow = 1,
              strip = strip_nested(background_x = elem_list_rect(fill = alpha(col, alpha = 0.5)))) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  scale_y_continuous(
    limits = c(0, global_max),
    breaks = seq(0, global_max* 0.8, length.out = 2),
    expand = expansion(mult = c(0, 0.01))  # 非常小的顶部扩展
  ) +
  theme_bw(base_size = 5) +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(linewidth = 0.2, color = "black"),
    panel.grid.major = element_line(linewidth = 0.5),
    strip.background = element_rect(linewidth = 0.4, color = "black"),
    strip.text = element_text(size = 8),
    axis.text = element_text(size = 4, color = "grey30"),
    axis.text.x = element_text(
      margin = margin(t = -5)  # 负边距，让标签进一步向圆心靠拢
    ),
    axis.text.y = element_blank(),
    axis.line = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, "cm")
  )



