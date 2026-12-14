setwd("")
#处理数据
df<-read.csv("gene.TPM.matrix.annotation.csv",row.names = 1)
df0=df
table(df$Bio_type)
install.packages("dplyr")
library(dplyr)
# 使用 filter 函数提取 gene_type 列为 'protein_coding' 的行
df_protein_coding <- df %>%
  filter(Bio_type == "protein_coding")
df=df_protein_coding
df=df_protein_coding[,c(1, 4:19)]
df[, 2] <- as.numeric(df[, 2])
df <- df[df$Gene.name != "", ]
mean_df <- aggregate(df[,2:17],by=list(gene=df[,1]),FUN = mean)
rownames(mean_df) <- mean_df[,1]
mean_df = mean_df[,-1]

write.csv(mean_df, file = "mean_TPM.csv")

zz_mean_df <- as.data.frame(t(mean_df))

write.csv(zz_mean_df, file = "zz_mean_TPM.csv")

#normalize
library(limma) 
ddf2=normalizeBetweenArrays(mean_df)
boxplot(mean_df,outline=FALSE, notch=T, las=2)
boxplot(ddf2,outline=FALSE, notch=T, las=2)  ##出箱线图
range(ddf2)
## 这步把矩阵转换为数据框很重要
class(ddf2)   ##注释：此时数据的格式是矩阵（Matrix）
ddf2 <- as.data.frame(ddf2)
#log
ddf3 <- log2(ddf2 + 1)
ddf3 <- ddf3[apply(ddf3, 1, var) > 0, ]
boxplot(ddf3,outline=FALSE, notch=T, las=2)
write.csv(ddf3, file = "mean+去0+log+normalize_APOC3TPM.csv")
range(ddf3)
