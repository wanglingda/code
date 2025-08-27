work_path <- '/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/'
.libPaths('/work/run/ligy/R_package/')

setwd(work_path)

dir.create('5.拟时序分析')
setwd('5.拟时序分析')

# 载入必要的包
library(monocle)
library(dplyr)
library(RColorBrewer)
library(Seurat)
library(ggplot2)
library(reshape2)
library(qs)


scRNA <- qread("../0.data/scRNA_data/GSE178121_scRNA_anno_auc.qs")
table(scRNA$celltype,scRNA$class)

# 选择需要进行拟时序分析的细胞类型
seurat_obj <- subset(scRNA,celltype %in% c('Vascular endothelial cell'))
# reduceDimension计算拟时间轨迹需要较长时间，1000个细胞大概需要1-2分钟，为节省计算时间，可抽样进行分析
Idents(seurat_obj) <- "celltype"
#seurat_obj <- subset(seurat_obj,downsample = 300) 


####一、从Seurat转换到Monocle####========================
# 从Seurat对象中提取表达矩阵
data <- as(as.matrix(seurat_obj@assays$RNA@data), "sparseMatrix")

# 从Seurat对象获取细胞的元数据信息和基因的注释信息
pd <- new("AnnotatedDataFrame", data = seurat_obj@meta.data[,-5])
fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(data), row.names = rownames(data)))

# 创建Monocle的CellDataSet对象
cds <- newCellDataSet(data,
                      phenoData = pd,
                      featureData = fd)
head(pData(cds))
head(fData(cds))

####二、拟时序轨迹推断####=================================
# 筛选出反映细胞状态变化的关键基因
cds <- estimateSizeFactors(cds) # Size_Factor帮助标准化细胞之间的mRNA的差异
cds <- estimateDispersions(cds) # 计算每个基因的表达分散度，这是识别差异表达基因的关键步骤
disp_table <- dispersionTable(cds) # 根据estimateDispersions的结果，生成一个包含每个基因分散度的表格

# 选择分散度高于中位数的基因
ordering_genes1 <- subset(disp_table, dispersion_empirical > median(disp_table$dispersion_empirical))
# 选择平均表达量大于特定阈值的基因,同时考虑分散度
ordering_genes2 <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit) 
# 使用seurat选择的高变基因
express_genes <- VariableFeatures(seurat_obj)
ordering_genes3 <- data.frame(gene_id = express_genes)
# 使用细胞类型差异表达基因
Idents(seurat_obj) <- "celltype"
celltype_deg <- FindAllMarkers(seurat_obj) %>% subset(p_val_adj < 0.05)
ordering_genes4 <- data.frame(gene_id = unique(celltype_deg$gene))
# 使用monocle内置函数选择的差异表达基因
diff <- differentialGeneTest(cds[express_genes,],fullModelFormulaStr = "~celltype") %>% subset(qval < 0.01)
ordering_genes5 <- data.frame(gene_id = unique(diff$gene_short_name))

orderGeneList <- list(ordering_genes1,
                      ordering_genes2,
                      ordering_genes3)
#ordering_genes4,
#ordering_genes5)

#setwd('../')
# 不同基因选择方案分别构建拟时序轨迹
for(i in 1:length(orderGeneList)){
  dir.create(paste0("ordering_genes",i))
  setwd(paste0("./ordering_genes",i))
  ordering_genes <- orderGeneList[[i]]
  
  cds1 <- setOrderingFilter(cds, ordering_genes$gene_id) # 根据分散度或其他统计量对基因进行过滤，以减少分析的复杂性并集中注意力于最有可能揭示生物学见解的基因
  
  # 显示用于确定细胞拟时序排序的关键基因
  p <- plot_ordering_genes(cds1)
  pdf("monocle_ordering_genes_plot.pdf",width = 5.5,height = 5)
  print(p)
  dev.off()
  write.csv(ordering_genes,"ordering_genes.csv")
  
  # 计算拟时序轨迹
  cds1 <- reduceDimension(cds1, reduction_method = 'DDRTree',
                          #residualModelFormulaStr = "~orig.ident", #这个参数可选，residualModelFormulaStr减少不同样本批次因素的影响 
                          max_components = 2)                     
  cds1 <- orderCells(cds1)
  #saveRDS(cds1,"monocle_cds.rds")
  qsave(cds1,"monocle_cds.qs")
  
  ####三、轨迹可视化####=====================================
  # 绘制拟时序轨迹图
  plot_cell_trajectory(cds1, color_by = "State", show_backbone = FALSE, cell_size = 0.8) + 
    ggsci::scale_color_npg()
  ggsave("monocle_State.pdf",width = 5,height = 5)
  
  plot_cell_trajectory(cds1, color_by = "Pseudotime", cell_size = 0.8)
  ggsave("monocle_Pseudotime.pdf",width = 5,height = 5)
  
  # plot_cell_trajectory(cds1, color_by = "orig.ident", show_backbone=FALSE, cell_size = 0.8)+ 
  #   ggsci::scale_color_npg()
  # ggsave("monocle_orig.ident.pdf",width = 5,height = 5)
  
  plot_cell_trajectory(cds1, color_by = "class", show_backbone=FALSE, cell_size = 0.8)+ 
    ggsci::scale_color_npg()
  ggsave("monocle_class.pdf",width = 5,height = 5)
  
  plot_cell_trajectory(cds1, color_by = "celltype", show_backbone=FALSE, cell_size = 0.8)+ 
    ggsci::scale_color_npg()
  #scale_color_manual(values = colorRampPalette(ggsci::pal_npg("nrc")(10))(length(unique(cds1$celltype))))
  ggsave("monocle_celltype.pdf",width = 6,height = 6)
  
  # plot_cell_trajectory(cds1, color_by = "celltype", show_backbone=FALSE, cell_size = 0.8)+ 
  #   ggsci::scale_color_npg()+ facet_wrap("celltype",ncol = 4)+NoLegend()
  # ggsave("monocle_celltype_splitby_celltype.pdf",width = 6,height = 4)
  
  # 细胞分布频率柱状图
  source("/opt/scripts_repo/bin/scRNA_part/monocle_plot_frequency_bar.R")
  plot_frequency_bar(cds1, x_axis="State", y_axis="celltype",
                     colors = "Set3",#颜色通过RColorBrewer::brewer.pal设置，可通过display.brewer.all()查看其它配色方案
                     width = 5, height = 4)
  
  setwd("../")
}

# 查看不同ordering_genes下的结果图，选择一个cds对象进行后续分析
setwd("./ordering_genes2/")
#cds1 <- readRDS("./monocle_cds.rds")
cds1 <- qread("./monocle_cds.qs")

# 根据需要确定是否要调整根部
# cds1 <- orderCells(cds1,root_state = 3)
# 根改变后，Pseudotime轨迹图也随之改变
# plot_cell_trajectory(cds1, color_by = "Pseudotime", cell_size = 0.8)
# ggsave("monocle_Pseudotime.pdf",width = 5,height = 5)

####三、轨迹可视化####=====================================
# 绘制拟时序轨迹图
plot_cell_trajectory(cds1, color_by = "State", show_backbone = FALSE, cell_size = 0.8) + 
  ggsci::scale_color_npg()

table(duplicated(rownames(cds1)))
table(duplicated(colnames(cds1)))

ggsave("monocle_State.pdf",width = 5,height = 5)

plot_cell_trajectory(cds1, color_by = "Pseudotime", cell_size = 0.8)
ggsave("monocle_Pseudotime.pdf",width = 5,height = 5)

plot_cell_trajectory(cds1, color_by = "orig.ident", show_backbone=FALSE, cell_size = 0.8)+ 
  ggsci::scale_color_npg()
ggsave("monocle_orig.ident.pdf",width = 5,height = 5)

plot_cell_trajectory(cds1, color_by = "celltype", show_backbone=FALSE, cell_size = 0.8)+ 
  ggsci::scale_color_npg()
#scale_color_manual(values = colorRampPalette(ggsci::pal_npg("nrc")(10))(length(unique(cds1$celltype))))
ggsave("monocle_celltype.pdf",width = 6,height = 6)

plot_cell_trajectory(cds1, color_by = "celltype", show_backbone=FALSE, cell_size = 0.8)+ 
  ggsci::scale_color_npg()+ facet_wrap("celltype",ncol = 4)+NoLegend()
ggsave("monocle_celltype_splitby_celltype.pdf",width = 6,height = 4)

# 细胞分布频率柱状图
source("/opt/scripts_repo/bin/scRNA_part/monocle_plot_frequency_bar.R")
plot_frequency_bar(cds1, x_axis="class", y_axis="State",
                   colors = "Set3",#颜色通过RColorBrewer::brewer.pal设置，可通过display.brewer.all()查看其它配色方案
                   width = 5, height = 4)

####四、拟时间相关差异基因####==============================                   
# 找出在轨迹上差异表达的基因
dgResults <- differentialGeneTest(cds1, fullModelFormulaStr = "~sm.ns(Pseudotime)") #~sm.ns(Pseudotime);~cluster;~celltype
write.csv(dgResults,"pseudotime_differentialGene.csv")
# 根据返回的q值（校正后的p值）进行基因筛选
sigGenes <- subset(dgResults, qval < 0.0001) %>% 
  top_n(n = 20, wt=desc(qval)) %>% 
  pull(gene_short_name) %>% 
  as.character()

# 绘制拟时序热图，展示一组基因随拟时序变化的表达模式
p <- plot_pseudotime_heatmap(cds1[sigGenes,],return_heatmap=T,
                             hmcols = colorRampPalette(rev(brewer.pal(11, "Spectral")))(50),
                             cluster_rows = T,num_clusters = 2,
                             show_rownames = T)

pdf("pseudotime_sigGenes_heatmap.pdf",width = 5,height = 5)
print(p)
while (!is.null(dev.list()))  dev.off()

# 绘制特定基因沿拟时序轨迹的表达图
selected_genes <- c("GeneName1", "GeneName2")
plot_genes_in_pseudotime(cds1[selected_genes,],ncol = 1,color_by = "State")
ggsave("plot_genes_in_pseudotime.pdf",width = 6,height = 5)

plot_genes_jitter(cds1[selected_genes,], grouping = "State", color_by = "State", ncol = 2)
ggsave("plot_genes_jitter.pdf",width = 6,height = 3)

plot_genes_violin(cds1[selected_genes,], grouping = "State", color_by = "State", ncol = 2)
ggsave("plot_genes_violin.pdf",width = 6,height = 3)

####五、BRAM分析####=====================================                   
source("/opt/scripts_repo/bin/scRNA_part/BEAM.R")
branch_point = 1               
#BEAM分析：与特定节点相连的分支之间基因变化情况
BEAM_res <- perform_BEAM(cds1, ordering_genes_list=ordering_genes2$gene_id, 
                         branch_point = branch_point, 
                         file_name = paste0("BEAM_res_branchpoint",branch_point,".rds"))
#绘制热图
pdf(paste0("BEAM_branchPoint",branch_point,"_heatmap.pdf"), width = 8, height = 8)

plot_BEAM_heatmap2 <- function(cds, BEAM_res, branch_point = 1, num_clusters = 4, 
                               branch_labels=c("Cell fate 1", "Cell fate 2")) {
  significant_genes <- row.names(subset(BEAM_res, qval < 0.01))
  
  heatmap_res <- plot_genes_branched_heatmap(
    cds[significant_genes,],
    branch_point = branch_point,
    num_clusters = num_clusters,
    cores = 1,
    branch_labels = branch_labels,
    hmcols = colorRampPalette(rev(brewer.pal(11, "Spectral")))(70),
    branch_colors = c("#979797", "#F05662", "#7990C8"),
    use_gene_short_name = TRUE,
    show_rownames = FALSE,
    return_heatmap = TRUE
  )
  return(heatmap_res)
}

heatmap_res <- plot_BEAM_heatmap2(cds1, BEAM_res, branch_point = branch_point, 
                                  num_clusters = 3, 
                                  branch_labels=c("Cell fate 1", "Cell fate 2")) 
while (!is.null(dev.list()))  dev.off()

View(heatmap_res$annotation_row)

plot_genes_violin(cds1[rownames(heatmap_res$annotation_row)[heatmap_res$annotation_row$Cluster == 1][1:4],], 
                  grouping = "State", color_by = "State", ncol = 2)


#GO富集分析
allcluster_go <- perform_GO_enrichment(heatmap_res, OrgDb="org.Mm.eg.db", 
                                       file_name = paste0("GO_branchPoint",branch_point,"_cluster.csv"))

allcluster_go_res <- read.csv('GO_branchPoint1_cluster.csv',row.names = 1)
