work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('1.单细胞过滤')
setwd('1.单细胞过滤/')


########################################################################
###===========================过滤=======================================
library(Seurat)
library(ggplot2)
library(qs)


scRNA <- qread('../0.data/scRNA_data/GSE178121_scRNA.qs')

# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/Combined_Sample_Filtering.R")

# 计算特征
scRNA <- calculateFeatures(scRNA)

# 绘制过滤前的小提琴图
features <- c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB", "log10GenesPerUMI")
plotVlnPlot(scRNA, features, ncol = 3, pt.size = 0, fileName = "Vlnplot_Before_Filtering.pdf")


# 根据图形手动设置过滤阈值
filterParams <- list(
  nFeature_RNA_min = 200, 
  nFeature_RNA_max = 8000, 
  nCount_RNA_min = NULL, #不设置阈值的就写NULL
  nCount_RNA_max = 30000, 
  percent_mt_max = 20, 
  log10GenesPerUMI_min = 0.8,
  percent.HB_max = NULL #不设置阈值的就写NULLL
)

# 应用过滤
scRNA_filtered1 <- filterScRNAData(scRNA, filterParams)

# 绘制阈值过滤后的小提琴图
plotVlnPlot(scRNA_filtered1, features, ncol = 3, pt.size = 0, fileName = "Vlnplot_After_Filtering.pdf")

# 选择是否去除双胞，绘制过滤后小提琴图
removeDoublets = TRUE  # 或者根据需要设置为 FALSE
if (removeDoublets) {
  library(scDblFinder)
  scRNA_filtered2 <- removeDoubletsFromScRNA(scRNA_filtered1)
  # 绘制过滤双胞后的小提琴图
  plotVlnPlot(scRNA_filtered2, features, ncol = 4, pt.size = 0, fileName = "Vlnplot_After_Removing_Doublets.pdf")
} else{
  scRNA_filtered2 <- scRNA_filtered1
}

# 保存过滤后的Seurat对象
#saveRDS(scRNA_filtered2,"../RDS/scRNA_filtered.rds")
qsave(scRNA_filtered2,"../0.data/scRNA_data/GSE178121_scRNA_filtered.qs")

## 记录
# 调用函数记录过滤参数和细胞数
recordAnalysisSummary(filterParams, scRNA, scRNA_filtered1, scRNA_filtered2, removeDoublets,  
                      "scRNA_use_filtering_summary.txt")


table(scRNA_filtered2$orig.ident,scRNA_filtered2$class)


rm(filterParams,scRNA,scRNA_filtered1,scRNA_filtered2)
gc()
