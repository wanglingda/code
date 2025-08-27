work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('8.机器学习筛选hub基因')
setwd('8.机器学习筛选hub基因/')

# 载入必要的包
library(Seurat)
library(qs)

#设置工作路径并加载所需数据
scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_anno_auc.qs")

table(scRNA$celltype,scRNA$class)

## 差异分析 
future::plan("multisession" , workers = 10)
sce.markers <- FindMarkers(subset(scRNA,celltype %in% 'Vascular endothelial cell'),group.by = 'class',
                           ident.1 = 'DR', ident.2 = 'Control',
                           test.use = "wilcox", #默认检验方法
                           logfc.threshold = 0.25, #两细胞群体差异倍数0.25以上
                           min.pct = 0.1, #检测的基因在两细胞群体具有10%以上细胞中表达
                           only.pos = F) #是否只保留上调基因

sce.markers$gene <- rownames(sce.markers)

write.csv(sce.markers,paste0("DEG_Vascular_endothelial_cell_Case_Control.csv"))

#test <- sce.markers[abs(sce.markers$avg_log2FC)>1,]

# 提取每个类群差异倍数最大的前5个基因
deg <- rbind(test[test$avg_log2FC>0,] %>%  top_n(5,wt = pct.1),test[test$avg_log2FC<0,] %>%  top_n(5,wt = pct.2))

##绘制热图
DoHeatmap(subset(scRNA,celltype %in% 'DC'), features = rownames(deg),group.by = "class",angle = 45,raster = T,size = 0) +
  #scale_fill_gradientn(colors = c("blue", "white", "red"))+
  theme(axis.text = element_text(size = 6,face = "plain",colour = "black"),
        legend.text = element_text(size = 6,face = "plain",colour = "black"),
        legend.title = element_text(size = 6,face = "plain",colour = "black"),
        legend.key.height = unit(0.3,"cm"),legend.key.width = unit(0.1,"cm"))
ggsave(paste0("DEG_heatmap.pdf"),width = 8,height = 8,units = "cm")




