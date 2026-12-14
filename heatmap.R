library(ComplexHeatmap)
library(circlize)
library(grid)

input_file <- "mean_去0_log_normalize_APOC3TPM.csv"
output_dir <- "C:/Users/chendi/Desktop/APOC3代码整理/热图结果"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 展示筛选出的 17 个基因，并按两条通路分组
pathway_genes <- list(
  "内质网应激" = c("EIF2AK3", "ATF4", "DDIT3", "PPP1R15A", "ATF3",
                  "ERN1", "XBP1", "ATF6"),
  "脂质代谢" = c("PLIN2", "DGAT1", "PNPLA2", "LIPE", "SOAT1", "ACSL4",
                  "HMGCS1", "LDLR", "AGPAT4")
)
all_genes <- unlist(pathway_genes, use.names = FALSE)
pathway <- setNames(rep(names(pathway_genes), lengths(pathway_genes)), all_genes)

# 读取表达矩阵，样本顺序与图2一致
raw <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
gene <- raw[[1]]
mat <- as.matrix(raw[-1])
storage.mode(mat) <- "numeric"
sample_order <- c(paste0("C_", 1:4), paste0("HHG_", 1:4),
                  paste0("A_", 1:4), paste0("HHA_", 1:4))
selected_genes <- all_genes[all_genes %in% gene]
mat <- mat[match(selected_genes, gene), sample_order, drop = FALSE]
rownames(mat) <- selected_genes

# 按基因行做 Z-score
row_sd <- apply(mat, 1, sd, na.rm = TRUE)
keep <- is.finite(row_sd) & row_sd > 0
zmat <- t(scale(t(mat[keep, , drop = FALSE])))
selected_genes <- rownames(zmat)
row_group <- factor(unname(pathway[selected_genes]), levels = names(pathway_genes))

# 导出展示基因清单和行 Z-score 矩阵
write.csv(data.frame(Gene = selected_genes, Pathway = as.character(row_group)),
          file.path(output_dir, "APOC3TPM_genes_shown_by_heatmap.csv"), row.names = FALSE)
write.csv(data.frame(Gene = selected_genes, zmat, check.names = FALSE),
          file.path(output_dir, "APOC3TPM_selected_row_Zscore.csv"),
          row.names = FALSE, na = "")

# 主热图色阶及单元格尺寸
col_fun <- colorRamp2(c(-2, -1, 0, 1, 2),
  c("#CAE5F8", "#9DCBED", "#FAEFF5", "#F2C5DA", "#E286AF"))
cellwidth <- 0.7
cellheight <- 0.7
w <- cellwidth * ncol(zmat)
h <- cellheight * nrow(zmat)
column_group <- factor(rep(c("Control", "HG+1% O2", "r-APOC3",
                             "HG+1% O2+\nr-APOC3"), each = 4),
                       levels = c("Control", "HG+1% O2", "r-APOC3",
                                  "HG+1% O2+\nr-APOC3"))

# 左侧通路标注；右侧与主色同系的浅粉和浅绿
pathway_annotation <- rowAnnotation(
  Pathway = anno_block(
    gp = gpar(fill = c("#FFF0A8", "#D9C9EC"), col = NA),
    labels = c("Endoplasmic reticulum stress", "Lipid metabolism"),
    labels_gp = gpar(col = "#333333", fontsize = 9, fontface = "bold", fontfamily = "Arial"),
    labels_rot = 90,
    width = unit(0.9, "cm")
  ),
  show_annotation_name = FALSE
)

# 顶部细色带；组名由 column_split 显示在色带上方
condition_annotation <- HeatmapAnnotation(
  Group = anno_block(
    gp = gpar(fill = c("#FFD47F", "#B8D99C", "#B9A6D8", "#ADD9EE"), col = NA),
    height = unit(0.22, "cm")
  ),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  zmat,
  name = "Row Z-score",
  col = col_fun,
  width = unit(w, "cm"),
  height = unit(h, "cm"),
  rect_gp = gpar(col = "white", lwd = 1.5),
  row_split = row_group,
  column_split = column_group,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  cluster_column_slices = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  row_title = NULL,
  column_title = expression("Control", paste("HG+1% ", plain(O)[2]), "r-APOC3",
    atop(paste("HG+1% ", plain(O)[2], "+"), "r-APOC3")),
  column_title_gp = gpar(fontsize = 8, fontface = "bold", fontfamily = "Arial"),
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 8, fontface = "italic", fontfamily = "Arial"),
  show_column_names = FALSE,
  column_names_rot = 45,
  left_annotation = pathway_annotation,
  top_annotation = condition_annotation,
  heatmap_legend_param = list(
    title = "",
    legend_height = unit(3, "cm"),
    grid_width = unit(0.4, "cm"),
    labels_gp = gpar(col = "gray20", fontsize = 8, fontfamily = "Arial")
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.roundrect(
      x = x, y = y,
      width = width * 0.94, height = height * 0.92,
      r = height * 0.18,
      gp = gpar(fill = col_fun(zmat[i, j]), col = "white", lwd = 1)
    )
  }
)

grDevices::cairo_pdf(file.path(output_dir, "APOC3TPM_selected_roundrect_heatmap.pdf"),
    width = 9.2, height = 7.2, family = "Arial")
draw(ht, heatmap_legend_side = "right")
dev.off()

message("展示基因数：", nrow(zmat), "；未找到：",
        paste(setdiff(all_genes, gene), collapse = ", "))
message("结果目录：", normalizePath(output_dir, winslash = "/", mustWork = FALSE))




















