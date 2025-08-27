work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('3.单细胞注释')
setwd('3.单细胞注释')

##



### single R 注释
# 加载所需的包
library(SingleR)
library(celldex)
library(pheatmap)
library(qs)

# 读取scRNA数据
scRNA <- qread('../0.data/scRNA_data/GSE178121_scRNA_umap_tsne.qs')

table(scRNA$seurat_clusters)
table(scRNA$class)


# 选择参考数据集
ref <- MouseRNAseqData()
# 人：BlueprintEncodeData, DatabaseImmuneCellExpressionData, HumanPrimaryCellAtlasData, MonacoImmuneData, NovershternHematopoieticData
# 鼠：ImmGenData, MouseRNAseqData
pred.scRNA <- SingleR(test = scRNA@assays$RNA@data, ref = ref,labels = ref$label.main, 
                      clusters = scRNA@active.ident, fine.tune = TRUE)

pred.scRNA$pruned.labels

# 绘制热图看cluster注释情况
heatmap <- plotScoreHeatmap(pred.scRNA, clusters=pred.scRNA@rownames, 
                            fontsize.row = 9,show_colnames = T)
ggsave("singleR_heatmap.pdf",plot = heatmap,width = 8,height = 7)

# 注释结果导入
new.cluster.ids <- pred.scRNA$pruned.labels
names(new.cluster.ids) <- levels(scRNA)
scRNA <- RenameIdents(scRNA,new.cluster.ids)
scRNA@meta.data$celltype <- scRNA@active.ident

## 二维聚类图：可视化celltype
# 加载所需函数
# source("/opt/scripts_repo/bin/scRNA_part/Plot_Visualize_Dimension_Reductions.R")
# 参数设置
groupby <- "celltype" #以什么着色
colorset <- "Egypt" #颜色 Choices are: Archambault, Austria, Benedictus, Cassatt1, Cassatt2, Cross, Degas, Demuth, Derain, Egypt, Gauguin, Greek, Hiroshige, Hokusai1, Hokusai2, Hokusai3, Homer1, Homer2, Ingres, Isfahan1, Isfahan2, Java, Johnson,Juarez, Kandinsky, Klimt, Lakota, Manet, Monet, Moreau, Morgenstern, Nattier, Navajo, NewKingdom, Nizami, OKeeffe1, OKeeffe2, Paquin, Peru1, Peru2, Pillement, Pissaro, Redon, Renoir, Signac, Tam, Tara, Thomas, Tiepolo, Troy, Tsimshian, VanGogh1, VanGogh2, VanGogh3, Veronese, and Wissing
reduction <- "umap" #tsne 或 umap
object <- scRNA #画图对象是谁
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
#saveRDS(scRNA,"../RDS/scRNA_anno.rds")
qsave(scRNA,"../RDS/scRNA_anno.qs")


### 手动注释
scRNA <- qread('../0.data/scRNA_data/GSE178121_scRNA_umap_tsne.qs')

table(scRNA$seurat_clusters)
table(scRNA$class)

#手动输入细胞类型名称，以及相应的marker基因
marker <- list(
  'Cones'=c( 'Opn1mw','Opn1sw'),
  'Rods' = c('Nrl','Rho','Pde6b','Gnat1','Nr2e3'),
  'Bipolar cell'=c('Vsx2','Grm6','Scgn','Car8'),
  'Retinal ganglion cell'=c('Thy1','Nefl','Nefm'),
  'Amacrine cell' = c('Gad1','Tfap2b'),
  'Muller glia'=c('Glul','Tnfaip6','Acsl3','Slc1a3'),
  'Microglia'=c('Cx3cr1','Aif1'),
  #'Astrocytes' = c('Gfap','Cp','Ptn','S100b'),
  'Vascular endothelial cell'=c('Pecam1','Cdh5'),
  'Pericytes'=c('Kcnj8','Pdgfrb'),
  'Retinal pigment epithelial cells'=c('Rpe65')
)
'Tnfaip6' %in% rownames(scRNA)

# 转换为数据框，用于后续分析
marker_df <- lapply(names(marker), function(cell_type) {
  data.frame(celltype = cell_type, marker = marker[[cell_type]])
})
marker_df <- dplyr::bind_rows(marker_df)
write.table(marker_df,'marker.txt',sep = '\t',col.names = T,row.names = F)

# 转换为数据框，作为交付文件
marker_df1 <- do.call(rbind, lapply(names(marker), function(cell_type) {
  data.frame(CellType = cell_type,
             Markers = paste(marker[[cell_type]], collapse = ", "))})
)
write.table(marker_df1,'marker.csv',sep = ',',col.names = T,row.names = F)


#### 人工注释
marker <- read.table("marker.txt",sep = "\t",header = T)
length(marker$marker)
table(marker$marker %in% rownames(scRNA))
marker$marker[!(marker$marker %in% rownames(scRNA))]

genes <- intersect(rownames(scRNA@assays$RNA@data),unique(marker$marker))

## 可视化marker基因在不同cluster中的表达，确定cluster属于哪种细胞类型
# 1.简单可视化
DotPlot(scRNA, features = genes, group.by = "seurat_clusters") + RotatedAxis() + 
  scale_x_discrete("") + scale_y_discrete("")

# 2.将marker基因按照细胞类型分组，方便查看
rownames(marker)<-marker$marker
genes <- intersect(rownames(scRNA@assays$RNA@data),marker$marker)
p<-DotPlot(scRNA, features = genes, group.by = "seurat_clusters") + RotatedAxis() +
  scale_x_discrete("") + scale_y_discrete("")
data<-p$data
data$celltype<-marker[as.character(data$features.plot),'celltype']
p1 <- ggplot(data, aes(id,features.plot, fill =avg.exp.scaled, size=pct.exp))+
  geom_point(shape = 21, colour="black")+
  theme(axis.text.x = element_text(angle = 45,vjust= 1, hjust = 1),
        axis.text.y = element_text(face = "italic"),
        strip.background.x = element_rect(color="black", size=1.5, linetype="solid"),
        strip.background.y = element_rect(color="black", size=1.5, linetype="solid"),
        axis.line = element_line(color="black",size=0.5),
        strip.text.y.left = element_text(angle=0, face="bold"),
        panel.spacing.x = unit(0.2, "cm"),
        panel.spacing.y = unit(0.2, "cm")
  )+
  scale_fill_gradient2(low = "blue", mid = "white", high = "red")+
  facet_grid(celltype~., scales = "free", space="free", switch = "y")+
  labs(x = "Cluster", y = "Marker_genes")+
  scale_y_discrete(position = "right")
print(p1)
dev.off()
ggsave('marker_in_cluster.pdf',width = 7,height = 6)
print(p1)
dev.off()


## 人工注释结果导入
#按照cluster顺序写入相应的注释结果
Idents(scRNA) <- "seurat_clusters"
new.cluster.ids <- c('Rods','Muller glia','Muller glia','Bipolar cell','Muller glia','Vascular endothelial cell',
                     'Bipolar cell','Cones','Bipolar cell','Bipolar cell','Bipolar cell','Bipolar cell','Bipolar cell',
                     'Pericytes','Retinal ganglion cell','Retinal pigment epithelial cells','Microglia','Bipolar cell',
                     'Muller glia','Amacrine cell')

names(new.cluster.ids) <- levels(scRNA)
scRNA <- RenameIdents(scRNA, new.cluster.ids)
scRNA@meta.data$celltype <- Idents(scRNA)



## 二维聚类图：可视化celltype
# 加载所需函数
# source("/opt/scripts_repo/bin/scRNA_part/Plot_Visualize_Dimension_Reductions.R")
# 参数设置
groupby <- "seurat_clusters" #以什么着色
colorset <- "Egypt" #颜色 Choices are: Archambault, Austria, Benedictus, Cassatt1, Cassatt2, Cross, Degas, Demuth, Derain, Egypt, Gauguin, Greek, Hiroshige, Hokusai1, Hokusai2, Hokusai3, Homer1, Homer2, Ingres, Isfahan1, Isfahan2, Java, Johnson,Juarez, Kandinsky, Klimt, Lakota, Manet, Monet, Moreau, Morgenstern, Nattier, Navajo, NewKingdom, Nizami, OKeeffe1, OKeeffe2, Paquin, Peru1, Peru2, Pillement, Pissaro, Redon, Renoir, Signac, Tam, Tara, Thomas, Tiepolo, Troy, Tsimshian, VanGogh1, VanGogh2, VanGogh3, Veronese, and Wissing
reduction <- "umap" #tsne 或 umap
object <- scRNA #画图对象是谁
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

## 保存scRNA
#saveRDS(scRNA,"../RDS/scRNA_anno.rds")

qsave(scRNA,"../0.data/scRNA_data/GSE178121_scRNA_anno.qs")


###  细胞类型marker基因表达气泡图
# 载入必要的包
library(Seurat)
library(tidyverse)
library(ggplot2)
library(qs)

marker_df <- read.table("marker.txt",sep = "\t",header = T) #细胞类型marker基因文档
#scRNA <- readRDS("../RDS/scRNA_anno.rds") #seurat对象
scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_anno.qs") #seurat对象

# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/scRNA_Bubble_Plot.R")

# 数据处理
processed_data <- process_data(scRNA, marker_df)

# 绘制气泡图(二选一)
draw_bubble_plot1(processed_data,
                  width = 8, height = 7)

# draw_bubble_plot2(processed_data, 
#                   color_gradient = viridis::viridis(20),  #气泡的颜色
#                   color_palette = "Set3", #上方注释条的背景颜色,RColorBrewer::brewer.pal的颜色方案，可用RColorBrewer::display.brewer.all()查看配色方案
#                   strip_text_color = "black", #上方注释条的字体颜色
#                   width = 9, height = 5)

######### 细胞类型占比柱状图饼图
# 加载所需函数
source("/opt/scripts_repo/bin/scRNA_part/calculate_cell_ratios.R")

## 每组样本中细胞类型数目与百分比统计


data <- calculate_cell_ratios(seurat_obj = scRNA, celltype_col = "celltype", group_col = "class")
write.csv(data,"cell_percent_class.csv",quote = F,row.names = F)
plot_bar(data, x_var="class", width = 3,height = 3,
         y_var="Cell_ratio", fill_var="celltype",
         fill_colors = "Egypt", #颜色 Choices are: Archambault, Austria, Benedictus, Cassatt1, Cassatt2, Cross, Degas, Demuth, Derain, Egypt, Gauguin, Greek, Hiroshige, Hokusai1, Hokusai2, Hokusai3, Homer1, Homer2, Ingres, Isfahan1, Isfahan2, Java, Johnson,Juarez, Kandinsky, Klimt, Lakota, Manet, Monet, Moreau, Morgenstern, Nattier, Navajo, NewKingdom, Nizami, OKeeffe1, OKeeffe2, Paquin, Peru1, Peru2, Pillement, Pissaro, Redon, Renoir, Signac, Tam, Tara, Thomas, Tiepolo, Troy, Tsimshian, VanGogh1, VanGogh2, VanGogh3, Veronese, and Wissing
         label = FALSE)




## 绘制饼图
# draw_pie_chart(data, group_col="orig.ident", #data中记录分组的列名
#                group_name="Tumor", #选择绘图的组
#                cols = "Egypt",#颜色 Choices are: Archambault, Austria, Benedictus, Cassatt1, Cassatt2, Cross, Degas, Demuth, Derain, Egypt, Gauguin, Greek, Hiroshige, Hokusai1, Hokusai2, Hokusai3, Homer1, Homer2, Ingres, Isfahan1, Isfahan2, Java, Johnson,Juarez, Kandinsky, Klimt, Lakota, Manet, Monet, Moreau, Morgenstern, Nattier, Navajo, NewKingdom, Nizami, OKeeffe1, OKeeffe2, Paquin, Peru1, Peru2, Pillement, Pissaro, Redon, Renoir, Signac, Tam, Tara, Thomas, Tiepolo, Troy, Tsimshian, VanGogh1, VanGogh2, VanGogh3, Veronese, and Wissing
#                width = 6, height = 6)
## 柱状图





