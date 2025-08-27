work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('4.AUCell')
setwd('4.AUCell')

# 载入必要的包
library(AUCell)
library(dplyr)
library(ggplot2)
library(Hmisc)
library(R.utils)
library(qs)


# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/AUCell.R")

scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_anno.qs")
genelist <- read.table("../糖皮质激素相关基因.txt", check.names = FALSE,sep = "\t",header = T)[,1] 

## 转换人的基因为小鼠基因
genelist_h <- read.table("../糖皮质激素相关基因.txt", check.names = FALSE,sep = "\t",header = T)[,1] 
library(biomaRt)
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")
#上面这两行如果提示 Ensembl site unresponsive, trying www mirror 就重新跑一遍
# www 的 mirror 下面大概率链接不上
hsa2mus_all <- getLDS(attributes = c("hgnc_symbol"),
                      filters = "hgnc_symbol",
                      values = genelist_h,
                      mart = human,
                      attributesL = c("mgi_symbol"),
                      martL = mouse,uniqueRows = T)
head(hsa2mus_all)
nrow(hsa2mus_all)
table(duplicated(hsa2mus_all$MGI.symbol))

genelist_m <- hsa2mus_all$MGI.symbol

table(genelist_m %in% rownames(scRNA))
# genelist为字符型变量

# 计算AUC值
result <- calculateAUCellScores(scRNA, genelist_m)

# 使用自动选择的阈值划分AUCell_status
scRNA <- assignAUCellStatus(result$scRNA, result$cells_AUC)


# 或者，手动设定一个阈值（可参考“selectedThreshold.txt”文件）
# manual_threshold <- 0.09095746
# scRNA <- assignAUCellStatus(result$scRNA, result$cells_AUC, threshold = manual_threshold) 

# 保存scRNA
#saveRDS(scRNA,"../RDS/scRNA_anno_auc.rds")
qsave(scRNA,"../0.data/scRNA_data/GSE178121_scRNA_anno_auc.qs")
scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_anno_auc.qs")

# 查看更新后的meta.data，新增AUC_score列和AUCell_status列
head(scRNA@meta.data)
table(scRNA$AUCell_status)

#绘制AUCell_status分布二维图
plotAUCellData(scRNA, reduction = "tSNE", #'UMAP' or 'tSNE'
               colorBy = "AUCell_status",
               colors = c("#d7191c","#2c7bb6"), #若以AUCell_status着色，color写两个颜色
               title = "Glucocorticoid-related Activity", 
               celltype_label = TRUE,
               width = 5.5,height = 5)

#绘制AUCell_score分布二维图
plotAUCellData(scRNA, reduction = "tSNE", #'UMAP' or 'tSNE'
               colorBy = "AUC_score", 
               colors = "C", #若以AUC_score着色，此处从A-H字母中选择
               title = "Glucocorticoid-related Activity", 
               celltype_label = TRUE,
               width = 5.5,height = 5)

# 准备数据框架，celltype、group、AUC_score这几个列名不可更改
df <- data.frame(celltype = scRNA@meta.data$celltype, 
                 group = scRNA@meta.data$orig.ident, # 若无分组需求，可去掉group列
                 AUC_score = scRNA@meta.data$AUC_score)

# 比较特定细胞与其他细胞之间的AUC值差异，绘制箱线图
compareCellTypeAUC(df, targetCellType="Hepatocytes", #选择特定细胞类型，用来跟其他细胞作比较
                   colors = "Juarez", #这里的颜色用的是MetBrewer::met.brewer进行设置
                   width=7,height=5) 
# 比较在每种细胞类型中组间的AUC值差异，绘制箱线图
compareGroupAUC(df,colors = c("#2c7bb6","#d7191c"), #填写颜色代码，有几个分组就写几种颜色
                width=7,height=5)
table(scRNA$celltype,scRNA$class)
