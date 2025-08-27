work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('0.data')
setwd('0.data/')

###############################################################################
## 单细胞数据下载
dir.create('scRNA_data')
setwd('scRNA_data/')

library(qs)
library(GEOquery)
library(stringr)

###############################################################################
###############################################################################
###############################################################################
###############################################################################
## GSE178121 sampleinfo
gset <- getGEO('GSE178121', destdir=".",
               AnnotGPL = F,     ## 注释文件
               getGPL = F)       ## 平台文件

qsave(gset,'GSE178121_eSet.qs')   ## 保存到本地
GSE178121 <- qread('GSE178121_eSet.qs')  ## 载入数据


#样本信息获取
GSE178121_ph <- pData(GSE178121[[1]])

table(GSE178121_ph$source_name_ch1)
write.csv(GSE178121_ph,'GSE178121_ph.csv')

GSE178121_ph <- read.csv('GSE178121_ph.csv',row.names = 1)



## GSE178121 原始表达谱数据
system('wget -c https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178121/suppl/GSE178121_gene_cell_exprs_table.xls.gz')

system('gzip -dk GSE178121_gene_cell_exprs_table.xls.gz')

##参数设置
min_cells=1 #过滤基因（筛选至少在X个细胞中被检测到的基因）
min_feature = 200 #过滤细胞（筛选至少检测到X个基因的细胞）

## 读取文件
GSE178121_exp <- read.csv('GSE178121_gene_cell_exprs_table.xls',sep = '\t',row.names = 1,check.names = F)
dim(GSE178121_exp)

## 创建seurat对象
library(Seurat)

scRNA <- CreateSeuratObject(GSE178121_exp, min.cells=min_cells,min.feature = min_feature,
                                     project = 'seurat_obj') 

##设置分组
table(str_sub(colnames(scRNA),18,18))
scRNA$class <- ifelse(str_sub(colnames(scRNA),18,18) == 1,'Control','DR')
scRNA$orig.ident <- ifelse(str_sub(colnames(scRNA),18,18) == 1,'GSM5380581','GSM5380582')
table(scRNA$orig.ident,scRNA$class)


qsave(scRNA,"GSE178121_scRNA.qs")











