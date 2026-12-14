rm(list = ls())
load(file="")
setwd("")
#### 加载包
library(clusterProfiler)
library(tidyverse)
library(ggplot2)
library(forcats)
library(dplyr)
library("org.Hs.eg.db")
library(pathview)
library(ggsci)
renv::init()
renv::snapshot(type = "all")
# yellow
yellow_A <- read.csv("yellow.csv", header = TRUE)
yellow_symbol <- yellow_A[, 1]
yellow_entrezid <- mapIds(org.Hs.eg.db,
                          keys = yellow_symbol,
                          keytype = "SYMBOL",
                          column = "ENTREZID")
yellow_A$DEG_entrezid <- yellow_entrezid
yellow_A <- na.omit(yellow_A)

yellow_KEGG <- enrichKEGG(gene = yellow_A$DEG_entrezid,
                          organism = "hsa",
                          pvalueCutoff = 1,
                          qvalueCutoff = 1)
yellow_KEGG <- setReadable(yellow_KEGG, OrgDb = org.Hs.eg.db,
                           keyType = "ENTREZID")
yellow_KEGG_result <- yellow_KEGG@result
yellow_KEGG_p005 <- yellow_KEGG_result[yellow_KEGG_result$pvalue < 0.05, ]
write.csv(yellow_KEGG_p005, "yellow_KEGG0.05.csv", row.names = FALSE)
write.csv(yellow_KEGG_result, "yellow_KEGG.csv", row.names = FALSE)

yellow_GO <- enrichGO(gene = yellow_A$DEG_entrezid,
                      OrgDb = org.Hs.eg.db,
                      pvalueCutoff = 1,
                      qvalueCutoff = 1,
                      ont = "ALL")
yellow_GO <- setReadable(yellow_GO, OrgDb = org.Hs.eg.db,
                         keyType = "ENTREZID")
yellow_GO_result <- yellow_GO@result
yellow_GO_p005 <- yellow_GO_result[yellow_GO_result$pvalue < 0.05, ]
write.csv(yellow_GO_p005, "yellow_GO_0.05.csv", row.names = FALSE)
write.csv(yellow_GO_result, "yellow_GO.csv", row.names = FALSE)

# blue
blue_A <- read.csv("blue.csv", header = TRUE)
blue_symbol <- blue_A[, 1]
blue_entrezid <- mapIds(org.Hs.eg.db,
                             keys = blue_symbol,
                             keytype = "SYMBOL",
                             column = "ENTREZID")
blue_A$DEG_entrezid <- blue_entrezid
blue_A <- na.omit(blue_A)

blue_KEGG <- enrichKEGG(gene = blue_A$DEG_entrezid,
                             organism = "hsa",
                             pvalueCutoff = 1,
                             qvalueCutoff = 1)
blue_KEGG <- setReadable(blue_KEGG, OrgDb = org.Hs.eg.db,
                              keyType = "ENTREZID")
blue_KEGG_result <- blue_KEGG@result
blue_KEGG_p005 <- blue_KEGG_result[blue_KEGG_result$pvalue < 0.05, ]
write.csv(blue_KEGG_p005, "blue_KEGG0.05.csv", row.names = FALSE)
write.csv(blue_KEGG_result, "blue_KEGG.csv", row.names = FALSE)

blue_GO <- enrichGO(gene = blue_A$DEG_entrezid,
                         OrgDb = org.Hs.eg.db,
                         pvalueCutoff = 1,
                         qvalueCutoff = 1,
                         ont = "ALL")
blue_GO <- setReadable(blue_GO, OrgDb = org.Hs.eg.db,
                            keyType = "ENTREZID")
blue_GO_result <- blue_GO@result
blue_GO_p005 <- blue_GO_result[blue_GO_result$pvalue < 0.05, ]
write.csv(blue_GO_p005, "blue_GO_0.05.csv", row.names = FALSE)
write.csv(blue_GO_result, "blue_GO.csv", row.names = FALSE)

# brown
brown_A <- read.csv("brown.csv", header = TRUE)
brown_symbol <- brown_A[, 1]
brown_entrezid <- mapIds(org.Hs.eg.db,
                       keys = brown_symbol,
                       keytype = "SYMBOL",
                       column = "ENTREZID")
brown_A$DEG_entrezid <- brown_entrezid
brown_A <- na.omit(brown_A)

brown_KEGG <- enrichKEGG(gene = brown_A$DEG_entrezid,
                       organism = "hsa",
                       pvalueCutoff = 1,
                       qvalueCutoff = 1)
brown_KEGG <- setReadable(brown_KEGG, OrgDb = org.Hs.eg.db,
                        keyType = "ENTREZID")
brown_KEGG_result <- brown_KEGG@result
brown_KEGG_p005 <- brown_KEGG_result[brown_KEGG_result$pvalue < 0.05, ]
write.csv(brown_KEGG_p005, "brown_KEGG0.05.csv", row.names = FALSE)
write.csv(brown_KEGG_result, "brown_KEGG.csv", row.names = FALSE)

brown_GO <- enrichGO(gene = brown_A$DEG_entrezid,
                   OrgDb = org.Hs.eg.db,
                   pvalueCutoff = 1,
                   qvalueCutoff = 1,
                   ont = "ALL")
brown_GO <- setReadable(brown_GO, OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID")
brown_GO_result <- brown_GO@result
brown_GO_p005 <- brown_GO_result[brown_GO_result$pvalue < 0.05, ]
write.csv(brown_GO_p005, "brown_GO_0.05.csv", row.names = FALSE)
write.csv(brown_GO_result, "brown_GO.csv", row.names = FALSE)

# 保存全部对象
save.image(file = "module_genes_enrichment.RData")

