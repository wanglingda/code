work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('2.单细胞降维聚类')
setwd('2.单细胞降维聚类/')


# 加载所需的库
library(Seurat)
library(ggplot2)
library(clustree)
library(harmony)
library(qs)


scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_filtered.qs")
table(scRNA$orig.ident,scRNA$class)

# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/Seurat_DimensionalityReduction_and_Clustering.R")

# 运行 Seurat 标准工作流的第一部分
scRNA1 <- seurat_standard_workflow_part1(scRNA)

# 手动设置 dims 参数，然后运行第二部分
dims <- c(1:20)  # 你需要手动设置 dims
use_harmony = TRUE # 是否使用harmony去除批次
harmony_group <- "orig.ident" #去批次的组别，必须包含在元数据中

scRNA2 <- seurat_standard_workflow_part2(scRNA1, dims = dims,harmony_group = harmony_group,use_harmony = use_harmony)

# 手动设置 resolution 参数，然后运行第三部分
resolution <- c(0.5)    # 你需要手动设置 resolution
scRNA3 <- seurat_standard_workflow_part3(scRNA2, resolution = resolution)

# 保存 scRNA
#saveRDS(scRNA3, "../RDS/scRNA_umap_tsne.rds")
qsave(scRNA3, "../0.data/scRNA_data/GSE178121_scRNA_umap_tsne.qs")



#### 绘图

# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/Plot_Visualize_Dimension_Reductions.R")

# 参数设置
groupby <- 'seurat_clusters' #以什么着色
colorset <- "Egypt" #MetBrewer::met.brewer的配色方案，
#颜色 Choices are: Archambault, Austria, Benedictus, Cassatt1, Cassatt2, Cross, Degas, Demuth, Derain, Egypt, Gauguin, Greek, Hiroshige, Hokusai1, Hokusai2, Hokusai3, Homer1, Homer2, Ingres, Isfahan1, Isfahan2, Java, Johnson,Juarez, Kandinsky, Klimt, Lakota, Manet, Monet, Moreau, Morgenstern, Nattier, Navajo, NewKingdom, Nizami, OKeeffe1, OKeeffe2, Paquin, Peru1, Peru2, Pillement, Pissaro, Redon, Renoir, Signac, Tam, Tara, Thomas, Tiepolo, Troy, Tsimshian, VanGogh1, VanGogh2, VanGogh3, Veronese, and Wissing
reduction <- "tsne" #tsne 或 umap
object <- scRNA3 #画图对象是谁
label <- TRUE #是否要标签
# 保存不同的维度图
colors <- eval(parse(text = paste0("MetBrewer::met.brewer(colorset,n=length(unique(object$",groupby,")))")))
save_dim_plot(object, reduction = reduction,  #tsne 或 umap
              group_by = groupby,  #以什么着色
              legend_font_size = 7,  #图例字体大小
              colors = colors,  #颜色
              label = label,  #是否要标签
              legend.position = "right",  #图例位置("none", "left", "right", "bottom", "top", or two-element numeric vector)
              width = 12, height = 11)  #保存图形的宽和长，单位为“cm”

#=======================================================================================            
# 若想运用split_by,可用自带函数
split.by = "class"
groupby <- "seurat_clusters" #以什么着色
colorset <- "Egypt" #颜色 
reduction <- "tsne" #tsne 或 umap
object <- scRNA3 #画图对象是谁
colors <- eval(parse(text = paste0("MetBrewer::met.brewer(colorset,n=length(unique(object$",groupby,")))")))
DimPlot(object,split.by = split.by,ncol=5,cols = colors,reduction = reduction)
ggsave(paste0(reduction,"_",groupby,"_","splitby","_",split.by,".pdf"),width = 8,height = 6)

rm(object,scRNA,scRNA1,scRNA2,scRNA3)
gc()

