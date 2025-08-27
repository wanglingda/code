###====Vascular_endothelial_cell转录因子分析========
###配置环境-安装conda
# 如果没有安装conda，则进行安装  
# Miniconda安装包位于共享盘bishare2\07固定流程\转录因子分析\路径下  

# 创建conda安装目录（如果尚不存在）  
mkdir -p ~/conda  

# 将安装包上传到该文件夹  
# 这里假设你已经有权限下载并上传文件到指定的共享盘路径  
# 请使用适当的命令或工具将Miniconda安装包上传到~/conda/目录  

# 切换到conda目录并执行安装脚本  
cd ~/conda  
chmod +x Miniconda3-latest-Linux-x86_64.sh  
./Miniconda3-latest-Linux-x86_64.sh  

# 安装过程中，当遇到提示输入yes或no时，输入yes，其他时候直接按回车  

# 安装完成后，验证conda是否安装成功  
conda -V  

# 如果提示找不到conda，则手动配置环境变量  
if ! command -v conda &> /dev/null; then  
echo "export PATH=$HOME/miniconda3/bin:\$PATH" >> ~/.bashrc  
source ~/.bashrc  
fi  

# 再次验证conda是否安装成功  
conda -V  


############################创建名为pyscenic的conda环境
# 创建一个名为pyscenic的Python环境，并指定Python版本为3.7  
conda create -y -n pyscenic python=3.7  

# 查看全部的环境  
conda info -e  

# 激活我们工作的环境  
conda activate pyscenic  

# 在这个环境中安装依赖    
# 安装pyscenic库  
pip install pyscenic==0.12.1  
## 如果清华源无法下载那就使用阿里源
# pip install -i https://mirrors.aliyun.com/pypi/simple/  pyscenic==0.12.1
# 安装scanpy库  
pip install scanpy



############################
#====================================================================================
#                               1、R中提取seurat单细胞counts矩阵
#====================================================================================
#设置R包调用路径并加载包
setwd("/work/run/zhangsq/single-cell/20240924_糖尿病视网膜病变_糖皮质激素/6.SCENIC")
.libPaths()
.libPaths("/usr/local/lib/R/site-library") 
library(Seurat)
library(qs)

#setwd("8.scenic")
#scRNA <- readRDS("../0.data//scRNA_anno_auc.rds")
scRNA <- qread("../0.data/scRNA_data/scRNA_anno_auc.qs")
table(scRNA$orig.ident)
table(scRNA$celltype)

#根据实际情况提取子集，此处是对每个样本抽取2000个细胞进行分析
#Idents(scRNA) <- 'orig.ident'
#scRNAsub <- subset(scRNA,downsample = 2000)
scRNAsub = subset(scRNA,celltype=="Vascular endothelial cell")
table(scRNAsub$orig.ident)
table(scRNAsub$celltype)

#提取表达矩阵，用于后续分析
Idents(scRNAsub) <- 'celltype'
exprMat <- as.matrix(scRNAsub@assays$RNA@counts)
write.csv(t(exprMat),"exprMat.csv")
#saveRDS(scRNAsub, "scRNAsub.rds")
qsave(scRNAsub, "scRNAsub.qs")


#====================================================================================
#                               2、Linux中进入自己创建的pyscenic环境
#====================================================================================
conda info -e    #查看全部的环境
conda activate pyscenic   #激活我们工作的环境，进入到该环境

## 将表达矩阵csv文件转化为loom文件
cd /work/run/zhangsq/single-cell/20240924_糖尿病视网膜病变_糖皮质激素/6.SCENIC #切换到工作路径，exprMat.csv在此路径中
python /opt/scripts_repo/bin/scRNA_part/trans.py
ls

## 文件准备：上一步生成的loom文件，和cisTarget的三个文件（文件已下载，通过设置物种可自动生成路径）
input_loom=sce.loom
dir=/opt/scripts_repo/bin/cisTarget
source /opt/scripts_repo/bin/scRNA_part/cisTarget_script.sh mouse $dir  # 如果使用人类数据写human，如果使用小鼠数据写mouse  

## pyscenic标准的三步
#1.推断转录因子与提供的表达矩阵基因的共表达模块，这一步比较慢
pyscenic grn --num_workers 20 \
--sparse \
--method grnboost2 \
--output grn.csv \
$input_loom \
$tfs

#2.进行TF-motif富集分析，识别直接靶标
#得到转录因子(TF)与其对应的直接作用的靶点,称为regulon(每一个regulon是1个TF和其调控的靶基因
pyscenic ctx --num_workers 20 \
--output regulons.csv \
--expression_mtx_fname $input_loom \
--mode "custom_multiprocessing" \
--annotations_fname $motifs \
grn.csv \
$feather

#3.使用AUCell对每个细胞的每个regulon活性进行评分。
pyscenic aucell --num_workers 10 \
--output sce_SCENIC.loom \
$input_loom \
regulons.csv




#====================================================================================
#                               3、R中可视化
#====================================================================================
# 设置R包调用路径
.libPaths()
.libPaths("/usr/local/lib/R/site-library") 
# 加载分析包
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(Seurat)
library(qs)

# 设置工作目录


# 读取loom文件 
sce_SCENIC <- open_loom("sce_SCENIC.loom")

# 提取regulon信息
regulons_incidMat <- get_regulons(sce_SCENIC, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
class(regulons)

# 提取regulon AUC信息
regulonAUC <- get_regulons_AUC(sce_SCENIC, column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(sce_SCENIC)

# 读取Seurat对象
#sce_data <- readRDS("scRNAsub.rds")
sce_data <- qread("scRNAsub.qs")

# RSS（Regulon Specificity Score）分析，查看细胞类型特异性转录因子
selectedResolution <- "celltype"
sub_regulonAUC <- regulonAUC
cellTypes <-  as.data.frame(subset(sce_data@meta.data,select = selectedResolution))
rss <- calcRSS(AUC=getAUC(sub_regulonAUC), cellAnnotation=cellTypes[colnames(sub_regulonAUC), selectedResolution])
rss=na.omit(rss)

## 第一个可视化：绘制RSS分析点图
rssPlot <- plotRSS(rss,
                   zThreshold = 3,
                   cluster_columns = FALSE,
                   order_rows = TRUE,
                   trh=0.1,
                   varName = "cellType",
                   col.low = '#330066',
                   col.mid = '#66CC66',
                   col.high = '#FFCC33')
ggsave(filename = "rss_DotPlot.pdf", plot = last_plot(),width = 6,height = 6)

## 第二个可视化：将转录因子分析结果与seurat对象结合，可视化类似于seurat！
# 匹配列名
next_regulonAUC <- regulonAUC[,match(colnames(sce_data),colnames(regulonAUC))]
dim(next_regulonAUC)
# 提取regulon名称
regulon_AUC_names <- regulonAUC@NAMES
# 将AUC数据转换为矩阵形式  
AUC_matrix <- as.matrix(next_regulonAUC@assays@data$AUC) 
# 绑定AUC数据到Seurat对象的meta数据中
sce_data@meta.data = cbind(sce_data@meta.data ,t(AUC_matrix[regulon_AUC_names,]))
# 选定感兴趣的转录因子，这里我是随机的
TF_plot <- c("Ar(+)","Arid3a(+)","Atf3(+)","Atf7(+)",
             "Bcl11a(+)","Bcl6b(+)","Bclaf1(+)",
             "Bhlha15(+)","Bhlhe40(+)","Fos(+)","Sp1(+)","Sp2(+)","Klf4(+)","Rax(+)","Sox17(+)","Sox5(+)","Tbp(+)")

#TF_plot_new=read.table("featureplot.txt",header = F)[,1]

# 绘制DotPlot展示转录因子在不同细胞的评分, 
DotPlot(sce_data, features = TF_plot)+
  theme_bw()+
  theme(panel.grid = element_blank(), 
        axis.text.x=element_text(hjust =1,vjust=1,angle = 45))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))
ggsave(filename = "TF_DotPlot.pdf", plot = last_plot(),width = 8,height = 4)

# 绘制DotPlot展示转录因子在不同组间的评分  
DotPlot(sce_data, features = TF_plot, group.by = 'class')+
  theme_bw()+
  theme(panel.grid = element_blank(), 
        axis.text.x=element_text(hjust =1,vjust=1))+
  theme(legend.direction = "horizontal",
        legend.position = "bottom")+
  labs(x=NULL,y=NULL)
ggsave(filename = "TF_DotPlot_grouped.pdf", plot = last_plot(),width = 8,height = 5.5)

# 绘制FeaturePlot 
feature <- "Tbp(+)"
FeaturePlot(sce_data, features = feature)
ggsave(filename = paste0("FeaturePlot_",feature,".pdf"), plot = last_plot(),width = 5,height = 5)

## 第三个可视化：展示转录因子平均活性！
# 根据细胞类型分割细胞
cellsPerGroup <- split(rownames(cellTypes), cellTypes[,selectedResolution])
# 计算每个细胞类型的regulon平均活性
regulonActivity_byGroup <- sapply(cellsPerGroup, function(cells){
  rowMeans(getAUC(sub_regulonAUC)[,cells])
})
# 标准化活性数据
regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup), center = T, scale=T)) 
# 去除NA值
regulonActivity_byGroup_Scaled <- na.omit(regulonActivity_byGroup_Scaled)
# 绘制热图,展示转录因子平均活性
hm <- draw(ComplexHeatmap::Heatmap(regulonActivity_byGroup_Scaled[TF_plot,], 
                                   name="Regulon activity",
                                   row_names_gp=grid::gpar(fontsize=10),
                                   column_names_gp = grid::gpar(fontsize=10),
                                   show_row_names = T)) 
pdf("Regulon_Activity_Heatmap.pdf", width = 6, height = 7)
print(hm)
dev.off()


###===Vascular endothelial cell   cellchat分析===
setwd("/work/run/zhangsq/single-cell/20240924_糖尿病视网膜病变_糖皮质激素/7.cellchat")
###多样本细胞通讯分析
#设置R包调用路径
.libPaths()
.libPaths("/usr/local/lib/R/site-library") 
# 载入必要的包
library(CellChat)
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(qs)

# 设置工作目录
setwd("7.cellchat")

# 读取数据并筛选特定的样本
#scRNA <- readRDS("../RDS/scRNA_anno_auc.rds") 
scRNA <- qread("/work/run/zhangsq/single-cell/20240924_糖尿病视网膜病变_糖皮质激素/0.data/scRNA_data/scRNA_anno_auc.qs") #细胞类型名称不要包含括号等特殊字符，会导致个别图形显示不全
sco_case <- subset(scRNA,class == "DR")
sco_ctrl <- subset(scRNA,class == "Control")
object.list <- list(ctrl = sco_ctrl, case = sco_case)

# 设置物种变量
sp <- "mouse" #"mouse"或"human" 根据实际情况

#==========多样本分别进行数据分析=================
for (i in seq_along(object.list)) {
  print(names(object.list)[i])
  seurat_obj <- object.list[[i]]
  # 转换Seurat对象为CellChat对象
  cellchat <- createCellChat(object = seurat_obj@assays$RNA@data, meta = seurat_obj@meta.data, group.by = "celltype")
  cellchat <- setIdent(cellchat, ident.use = "celltype", levels = NULL)
  
  # 根据物种选择相应的CellChat数据库
  if (sp == "mouse") {
    CellChatDB <- CellChatDB.mouse
    PPI.data <- PPI.mouse
  } else if (sp == "human") {
    CellChatDB <- CellChatDB.human
    PPI.data <- PPI.human
  } else {
    stop("Unsupported species")
  }
  
  # 使用CellChat数据库并进行数据筛选
  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") #选择特定的信号来进行分析，这里还可以选择ECM-receptor和Cell-Cell Contact。
  cellchat@DB <- CellChatDB.use
  
  # 数据分析过程
  cellchat <- subsetData(cellchat) #在矩阵的所有的基因中提取signaling gene
  future::plan("multisession", workers = 4) #多线程
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.data) #将配体受体对的表达值投射到PPI上，来对表达值进行校正
  
  cellchat <- computeCommunProb(cellchat, raw.use = FALSE) # 如果不想用上一步PPI矫正的结果，raw.use = TRUE即可。
  cellchat <- filterCommunication(cellchat, min.cells = 10) # 过滤细胞数很少的细胞群通讯
  cellchat <- computeCommunProbPathway(cellchat)
  
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  
  # 保存分析数据
  #saveRDS(cellchat,paste0(names(object.list)[i],".rds"))
  qsave(cellchat,paste0(names(object.list)[i],".qs"))
}

#==========结果输出和可视化============================
# 读取处理后的cellchta对象
#cco_case <- readRDS("./case.rds")
#cco_ctrl <- readRDS("./ctrl.rds")
cco_case <- qread("./case.qs")
cco_ctrl <- qread("./ctrl.qs")

# 创建cellchat对象列表，并重命名（对照在前，病例组在后!）
object.list <- list(ctrl = cco_ctrl, case = cco_case)
names(object.list) <- c("Control", "DR") #这里的名字会在后续图形中，要改成具体的疾病或处理

# 合并cellchat对象
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat

## 0.导出细胞-细胞通讯数据####
extract_and_label <- function(cellchat_obj, sample_name, slot.name) {
  df <- subsetCommunication(cellchat_obj, slot.name = slot.name)
  df <- data.frame(Sample = sample_name, df)
  return(df)
}
df.net_case <- extract_and_label(cco_case, names(object.list)[2], "net")
df.net_ctrl <- extract_and_label(cco_ctrl, names(object.list)[1], "net")
df.net_combined <- rbind(df.net_case, df.net_ctrl)
write.csv(df.net_combined, "0.Cell-Cell_Communications_At_L-R.csv")

df.netP_case <- extract_and_label(cco_case, names(object.list)[2], "netP")
df.netP_ctrl <- extract_and_label(cco_ctrl, names(object.list)[1], "netP")
df.netP_combined <- rbind(df.netP_case, df.netP_ctrl)
write.csv(df.netP_combined, "0.Cell-Cell_Communications_At_Pathway.csv")

mat <- object.list[[2]]@net$count
write.csv(mat, file='1.NumberOfInteractions_case.csv')
mat <- object.list[[1]]@net$count
write.csv(mat, file='1.NumberOfInteractions_ctrl.csv')

mat <- object.list[[2]]@net$weight
write.csv(mat, file='2.InteractionWeights_case.csv')
mat <- object.list[[1]]@net$weight
write.csv(mat, file='2.InteractionWeights_ctrl.csv')

shared.pathways <- intersect(object.list[[2]]@netP$pathways,object.list[[1]]@netP$pathways)
unique.case.pathways <- setdiff(object.list[[2]]@netP$pathways,object.list[[1]]@netP$pathways) 
unique.ctrl.pathways <- setdiff(object.list[[1]]@netP$pathways,object.list[[2]]@netP$pathways)
combined_df <- data.frame(
  Class = c(paste0("Unique pathways in ",names(object.list)[2]),paste0("Unique pathways in ",names(object.list)[1]),"Shared pathways"),
  Pathways = c(paste(unique.case.pathways,collapse = ","),paste(unique.ctrl.pathways,collapse = ","),paste(shared.pathways,collapse = ","))
)
write.csv(combined_df, "3.Shared_and_Unique_pathways.csv")

## 1.所有细胞群总体观：通讯数量与强度对比####
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count")
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
p <- gg1 + gg2
ggsave("1.Overview_number_strength.pdf", p, width = 6, height = 4)

## 2.数量与强度差异图####
# 数量与强度差异网络图
pdf("2.Diff_number_strength_circle_new.pdf")
netVisual_diffInteraction(cellchat, sources.use = c("Vascular endothelial cell"), targets.use = c("Rods","Muller glia","Bipolar cell","Cones"
                                                                                                  ,"Pericytes","Retinal ganglion cell","Retinal pigment epithelial cells","Microglia","Amacrine cell"),weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T,measure = "weight",sources.use = sources.use, targets.use = targets.use)
while (!is.null(dev.list()))  dev.off()

# 数量与强度差异热图
par(mfrow = c(1,1))
h1 <- netVisual_heatmap(cellchat)
h2 <- netVisual_heatmap(cellchat, measure = "weight")
pdf("2.Diff_number_strength_heatmap.pdf")
h1+h2
while (!is.null(dev.list()))  dev.off()

## 3.细胞互作数量对比网络图####
pdf("3.Counts_Compare_circle.pdf",width = 10,height = 7)
par(mfrow = c(1,2))
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 12, 
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
while (!is.null(dev.list()))  dev.off()

## 4.共有信号通路的对比####
pathways = intersect(object.list[[2]]@netP$pathways,object.list[[1]]@netP$pathways)
# 网络图
pdf("4.Shared_Pathway_Compare_circle_Plot.pdf",width = 9,height = 7)
for(p in pathways){
  weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = p) 
  par(mfrow = c(1,2), xpd=TRUE)
  for (i in 1:length(object.list)) {
    netVisual_aggregate(object.list[[i]], signaling = p, layout = "circle", 
                        edge.weight.max = weight.max[1], edge.width.max = 10, 
                        signaling.name = paste0(names(object.list)[i],"-",p,"\n"))
  }
}
while (!is.null(dev.list()))  dev.off()

# 热图
pdf("4.Shared_Pathway_Compare_heatmap.pdf",width = 7,height = 6)
for(p in pathways){
  ht <- list()
  for (i in 1:length(object.list)) {
    ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = p, color.heatmap = "Reds",
                                 title.name = paste0(names(object.list)[i],"-",p," signaling"))
  }
  ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
}
while (!is.null(dev.list()))  dev.off()

# 弦图
pdf("4.Shared_Pathway_Compare_chord_Plot.pdf",width = 12,height = 8)
for(p in pathways){
  par(mfrow = c(1,2), xpd=TRUE)
  for (i in 1:length(object.list)) {
    netVisual_aggregate(object.list[[i]], signaling = p, layout = "chord", pt.title = 3, title.space = 0.05,
                        vertex.label.cex = 0.6, signaling.name = paste0(names(object.list)[i],"-",p,"\n"))
  }
}
while (!is.null(dev.list()))  dev.off()

## 5.配体-受体对比####
levels(cellchat@idents$joint) #下面两个变量的索引即对应此处细胞类型出现的顺序
sources.use = c(4)
targets.use = c(1,2,3,5,6,7,8,9,10)

# 气泡图展示所有配体受体对的差异
p <- netVisual_bubble(cellchat, sources.use = sources.use, targets.use = targets.use, comparison = c(1, 2), angle.x = 45)
ggsave("5.Compare_LR_bubble.pdf", p, width = 12, height = 10)

# 气泡图展示上调或下调的配体受体对
p1 <- netVisual_bubble(cellchat, sources.use = sources.use, targets.use = targets.use, comparison = c(1, 2), 
                       max.dataset = 2, title.name = paste0("Increased signaling in ",names(object.list)[2]), angle.x = 45, remove.isolate = F)
p2 <- netVisual_bubble(cellchat, sources.use = sources.use, targets.use = targets.use, comparison = c(1, 2), 
                       max.dataset = 1, title.name = paste0("Decreased signaling in ",names(object.list)[2]), angle.x = 45, remove.isolate = F)
pc <- p1 + p2
ggsave("5.Compare_LR_regulated_bubble_new.pdf", pc, width = 12, height = 8.5)

# 弦图展示上调或下调的配体受体对
pdf("5.Compare_LR_chord.pdf", width = 7, height = 8)
par(mfrow = c(1, 1), xpd=TRUE)
for(p in pathways) {
  for (i in 1:length(object.list)) {
    # 使用try()函数尝试绘制，如果出现错误，会跳过而不会中断整个循环
    result <- try(
      netVisual_chord_gene(object.list[[i]], sources.use = sources.use, targets.use = targets.use, signaling = p,
                           lab.cex = 0.6, legend.pos.x = 10, legend.pos.y = 20,
                           title.name = paste0(names(object.list)[i], "-", p)),
      silent = TRUE
    )
    # 检查是否出现错误
    if(class(result) == "try-error") {
      cat("An error occurred with pathway", p, "in sample", names(object.list)[i], "\n")
    }
  }
}
while (!is.null(dev.list()))  dev.off()

## 6.配体-受体的表达情况####
pathway.union <- union(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)
# 小提琴图
pdf("6.Compare_LR_expression_vlnplot.pdf")
for (i in pathway.union) {
  p <- plotGeneExpression(cellchat, signaling = i,enriched.only = F,type = "violin",
                          split.by = 'datasets',color.use = c("#2c7bb6","#d7191c"))+
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position='right')
  print(p)
}
while (!is.null(dev.list()))  dev.off()

# 点图/气泡图
pdf("6.Compare_LR_expression_dotplot.pdf")
for (i in pathway.union) {
  p <- plotGeneExpression(cellchat, signaling = i,enriched.only = F,type = "dot",
                          split.by = 'datasets')+
    ggtitle(paste0("Ligands and Receptors of ",i))+
    patchwork::plot_layout(guides = "collect") &
    theme(plot.title = element_text(hjust = 0.5),legend.position='right')
  print(p)
}
while (!is.null(dev.list()))  dev.off()

## 7.细胞信号模式对比 ####
# 总体信号模式对比
ht1 = netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = "all", signaling = pathway.union, 
                                        title = names(object.list)[1], width = 8, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = "all", signaling = pathway.union,
                                        title = names(object.list)[2], width = 8, height = 10)
pdf("7.Compare_signal_pattern_all.pdf",width = 10,height = 10)
draw(ht1 + ht2,ht_gap = unit(0.5,"cm"))
while (!is.null(dev.list()))  dev.off()

# 输出信号模式对比
ht1 = netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = "outgoing", signaling = pathway.union, 
                                        title = names(object.list)[1], width = 8, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = "outgoing", signaling = pathway.union,
                                        title = names(object.list)[2], width = 8, height = 10)
pdf("7.Compare_signal_pattern_outgoing.pdf",width = 10,height = 10)
draw(ht1 + ht2,ht_gap = unit(0.5,"cm"))
while (!is.null(dev.list()))  dev.off()

# 输入信号模式对比
ht1 = netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = "incoming", signaling = pathway.union, 
                                        title = names(object.list)[1], width = 8, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = "incoming", signaling = pathway.union,
                                        title = names(object.list)[2], width = 8, height = 10)
pdf("7.Compare_signal_pattern_incoming.pdf",width = 10,height = 10)
draw(ht1 + ht2,ht_gap = unit(0.5,"cm"))
while (!is.null(dev.list()))  dev.off()


###====cytohubba筛选hub基因=====
###基因间相关性热图=
library(tidyverse)
library(reshape2)
library(Hmisc)
setwd("/work/run/ligy/20240924_糖尿病视网膜病变_糖皮质激素/8.机器学习筛选hub基因/filter")
expr=qread("../../6.SCENIC/scRNAsub.qs")

exp <- as.matrix(GetAssayData(expr, slot = "data"))
hub=read.table("../PPI50_hub_genes.txt",header = F)[,1]
DEG=read.table("new_DEG.txt",header = F)[,1]

exp_hub=exp[hub,]
exp=exp_hub
exp=exp %>% t()
exp1=exp
#exp应该以行为样本，列为需要求相关性的因素
rcorr_list<-rcorr(exp1,type = "pearson")#"pearson","spearman"
data_cor<-melt(rcorr_list$r)
data_p<-melt(rcorr_list$P)

data_all<-merge(data_cor,data_p,by=c('Var1','Var2'))
colnames(data_all)<-c("x","y","cor","p")

data_all$p_text<-ifelse(data_all$p<0.0001,"****",
                        ifelse(data_all$p<0.001,"***",
                               ifelse(data_all$p<0.01,"**",
                                      ifelse(data_all$p<0.05,"*",""))))

p<-ggplot(data_all, aes(x, y)) + 
  geom_tile(aes(fill = cor), colour = "grey", size = 1)+
  scale_fill_gradient2(low = "#5C5DAF",mid = "white",high = "#EA2E2D") + 
  geom_text(aes(label=p_text),col ="black",size = 5) +
  theme_minimal() + # 不要背景
  theme(axis.title.x=element_blank(), # 去掉 title
        axis.ticks.x=element_blank(), # 去掉x 轴
        axis.title.y=element_blank(), # 去掉 y 轴
        axis.text.x = element_text(angle = 45,hjust = 1, size = 14, face = "plain"), # 调整x轴文字
        axis.text.y = element_text(size = 14, face = "plain"),#调整y轴文字
        legend.text = element_text(size = 10, face = "plain"),#调整legend文字
        legend.title = element_text(size = 10, face = "plain")) + #调整legend标题
  labs(fill =paste0("* p < 0.05","\n\n","** p <0.01","\n\n","*** p <0.001","\n\n","**** p <0.0001","\n\n","Correlation"))# 修改 legend 内容

ggsave("基因间相关性.pdf",width = 15,height = 12)

####====差异基因GO和KEGG富集分析====
setwd("/work/run/zhangsq/single-cell/20240924_糖尿病视网膜病变_糖皮质激素/4.AUCell")
library(ggplot2)
library(grDevices)
library(clusterProfiler)
library(GOplot) 
library(dplyr)
library(ggrepel)
library(stringr)
library(ggpubr)
library(ggprism)
#library(org.Hs.eg.db)
library(org.Mm.eg.db)#当对小鼠数据进行富集分析时加载这个包
#library(org.Rn.eg.db)#当对大鼠数据进行富集分析时加载这个包
#install.packages("/opt/scripts_repo/bin/KEGG.db_1.0.tar.gz",
#                 repos=NULL,type="source") #第一次运行时本地安装KEGG，可用于人类和小鼠



source("/opt/scripts_repo/bin/plot_enrich_bar.r")
source("/opt/scripts_repo/bin/myGOBubble.R")
source("/opt/scripts_repo/bin/myGOCircle.R")
source("/opt/scripts_repo/bin/myGOChord.R")
source("/work/run/zhangsq/bulk-seq/RA/data/Figure2/GO_enrich.R")
source("/work/run/zhangsq/bulk-seq/RA/data/Figure2/KEGG_enrich.R")
####数据准备####
#DEG <- read.csv("./DEG/Table/DEG.csv",row.names = 1)
colors <- c('#0073C2','#EFC000','#868686','#CD534C','#7AA6DC','#003C67','#8F7700','#3B3B3B','#A73030','#4A6990')
genes=hub
sp <- "org.Mm.eg.db" #"org.Hs.eg.db"，"org.Mm.eg.db","org.Rn.eg.db"
gene_type="SYMBOL" #"ENSEMBL","SYMBOL","ENTREZID","ACCNUM"
sig=F#是否区分上下调基因进行富集分析

####运行####
#GO富集
GO_enrich(genes=genes,
          sp=sp,
          gene_type=gene_type,
          sig=sig,colors=colors,
          DEG=DEG)
#KEGG富集
install.packages("KEGG.db_1.0.tar.gz",repos=NULL,type="source")
library(KEGG.db)

kegg_name<-read.table('KEGG_pathway_name.txt',sep='\t',header = T)
rownames(kegg_name)<-kegg_name$path_id
genes=read.table("DEGs.txt",header = F,sep = "\t")[,1]
genes_id <- bitr(genes,fromType = "SYMBOL",toType = "ENTREZID",
                 OrgDb = sp,drop = T)
genelist <- dplyr::pull(genes_id ,ENTREZID)
ekegg <- enrichKEGG(gene = genelist, 
                    organism = 'mmu', #人类hsa,小鼠mmu
                    keyType = "kegg",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05)
                    #use_internal_data = T)
ekegg_list <- data.frame(ekegg)

ekegg_list$Description<-kegg_name[ekegg_list$ID,'path_name']

entrezid=strsplit(ekegg_list$geneID,"/")
symbol=sapply(entrezid,function(x){
  y=bitr(x, fromType="ENTREZID", toType="SYMBOL", OrgDb=sp)
  #一对多，取第一个
  y=y[!duplicated(y$ENTREZID),-1]
  y=paste(y,collapse = "/")
})
ekegg_list$geneID = symbol
write.table(ekegg_list,"enrichKEGG.csv",sep = ",",quote = T,row.names = FALSE, col.names = TRUE)



e<-read.table("enrichKEGG.csv",header = T,sep = ",")
e$LOG10pvalue <- -log10(e$p.adjust)
n<-ifelse(nrow(e)>9,9,nrow(e))
ggdotchart(e[1:n,], x="Description", y="LOG10pvalue", color = "Description",
           palette = colorRampPalette(colors[1:2])(n),     #配色方案
           sorting = "descending",   #上升排序，区别于desc
           add = "segments",    #增加线段
           add.params = list(color = colorRampPalette(colors[1:2])(n), size = 1),
           xlab = 'KEGG',ylab = "-log10(pvalue)",
           rotate = T,       #横向显示
           dot.size = 4,        #圆圈大小
           ggtheme = theme_pubr()+
             theme(plot.title = element_blank(),plot.subtitle = element_blank(),
                   plot.background = element_blank(),#plot.margin = margin(t=2,r=8,b=2,l=2,unit="pt"),
                   #panel.border = element_rect(size = 0.6,fill = NA,colour = "black"),
                   axis.ticks = element_line(size = 0.5),axis.line = element_line(size = 0.5),
                   panel.background = element_blank(),
                   panel.grid = element_blank(),
                   axis.text.y = element_text(size = 8,colour = "black"),axis.text.x = element_text(size = 6,colour = "black"),
                   axis.title.x = element_text(size = 7,colour = "black"),axis.title.y = element_blank(),
                   legend.position = "none")
)+scale_x_discrete(labels=function(x) str_wrap(x, width=35))

ggsave("KEGG.pdf",width = 9,height = 8,units = "cm")
####===报告====
## 需要的参数
## 1.选用什么基因进行GO KEGG富集分析
DEG_name <- "差异表达基因" # 选用什么基因进行GO KEGG富集分析
## 2.表型基因名
geneset_name_sub <- 'Corticosteroids'
##3.分组类型
case_name_suo <- 'DR'
control_name_suo <- 'Control'

source('/work/run/zhangsq/bulk-seq/RA/data/Figure2/9GO_KEGG报告.R')

setwd('../')


###===GO富集柱状图====
DEG <- read.csv("DEG_per_celltype.csv",sep = ",",header = T,row.names = 1)
genes<-DEG[genes_id$SYMBOL,]
genes1 <- genes[,c('name','avg_log2FC')]
colnames(genes1) <- c('ID','logFC')
ego_list=read.csv("GO_KEGG/Table/enrichGO.csv",header = T,row.names = 1)
ego_list1 <- ego_list[,c('ONTOLOGY','ID','Description','Count','p.adjust','geneID')]
colnames(ego_list1) <- c('category','ID','term','count','adj_pval','genes')
ego_list1$genes <- gsub("/",",",ego_list1$genes)

##计算z-score
circ <- circle_dat(ego_list1, genes1)
write.table(circ,"GO_zscore.csv",quote = T, sep = ",", row.names = FALSE, col.names = TRUE)

##绘图####
x <- circ[,c(2,8)]
x <- x[!duplicated(x),]
circ1 <- merge(ego_list1,x,by = "ID")
#选取子集
circ2 <- circ1 %>% arrange(adj_pval) %>%  group_by(category) %>% do(head(.,n = 3))


categ <- c("BP","MF","CC")
i = 1
##柱状图
#GOBar(subset(circ2, category == categ[i]))
GOBar(circ2,display = 'multiple',order.by.zscore = T)#display:multiple/single
ggsave(paste("GOBar_",categ[i],".pdf",sep = ""),width = 4,height = 7)

##气泡图
environment(myGOBubble) <- environment(GOBubble)
#reduced_circ <- reduce_overlap(circ, overlap = 0.75)
myGOBubble(circ[which(circ$category==categ[i]),], title = '', colour = colors[i], display = 'single', labels = 3,table.legend = F)
#myGOBubble(circ, title = '', colour = colors[1:3], display = 'single', labels = 5,table.legend = F)
ggsave(paste("GOBubble_",categ[i],".pdf",sep = ""),width = 6,height = 5)

##圈图
environment(myGOCircle) <- environment(GOCircle)
pdf(paste("GOCircle_",categ[i],".pdf",sep = ""),width = 6.7,height = 3.4)
myGOCircle(circ[which(circ$category==categ[i]),], table.legend = T,nsub = circ2[which(circ2$category==categ[i]),]$ID,label.fontface = "plain",label.size = 2)
dev.off()

##弦图
chord <- chord_dat(data = circ[which(circ$category==categ[i]),], genes = genes1, process = circ2[which(circ2$category==categ[i]),]$ID)
environment(myGOChord) <- environment(GOChord)
myGOChord(chord, space = 0.02, gene.order = 'logFC', gene.space = 0.25, gene.size = 3,
          #limit = c(3, 0),
          ribbon.col=colorRampPalette(colors)(length(circ2[which(circ2$category==categ[i]),]$ID)))
ggsave(paste("GOChord_",categ[i],".pdf",sep = ""),width = 6,height = 7)


###===网状分析===
###===将小鼠源的基因名称转换成人源名称===
#表型基因中如果有带'-'的基因在转的时候会报错

Immunogenic_death<-hub
library(biomaRt)
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = "https://dec2021.archive.ensembl.org/")
#上面这两行如果提示 Ensembl site unresponsive, trying www mirror 就重新跑一遍
# www 的 mirror 下面大概率链接不上
hsa2mus_all <- getLDS(attributes = c("hgnc_symbol"),
                      filters = "hgnc_symbol",
                      values = Immunogenic_death,
                      mart = human,
                      attributesL = c("mgi_symbol"),
                      martL = mouse,uniqueRows = T)
head(hsa2mus_all)
nrow(hsa2mus_all)




setwd("9.network")
dir.create("mRNA_RBP")
genes=hub #更改为感兴趣的基因名文件

#之前网页下载版本，使用hg19
#for(gene in genes){
#  file=paste0("mRNA_RBP/",gene,".txt")
#  link=paste0('https://starbase.sysu.edu.cn/api/RBPTarget/?assembly=hg19&geneType=mRNA&RBP=all&clipExpNum=5&pancancerNum=0&target=',gene,'&cellType=all') 
#  download.file(link,file)
#  Sys.sleep(5)
#}

for(gene in genes){
  file=paste0("mRNA_RBP/",gene,".txt")
  link=paste0('https://rna.sysu.edu.cn/encori/api/RBPTarget/?assembly=hg38&geneType=mRNA&RBP=all&clipExpNum=5&pancancerNum=0&target=',gene,'&cellType=all') 
  download.file(link,file)
  Sys.sleep(5)
}


#批量读取,合并表格放到cytoscape中
#首先就是获得存储路径下所有的txt格式文件的文件名
#full.names参数如果设置为TRUE，则返回文件的完整路径，如果设置的为FALSE则只返回文件名。
files<-dir(path = "mRNA_RBP/",
           full.names = T,
           pattern = ".txt")
library(tidyverse)
FUN2 = function(y){read.table(y,header = T,sep = '\t')}
df_RBP<-map(files,FUN2)
class(df_RBP)
RBP_table=data.frame()
for(i in 1:length(df_RBP)){
  RBP_table=rbind(RBP_table,data.frame(RBP=df_RBP[[i]]$RBP,geneName=df_RBP[[i]]$geneName,clusterNum=df_RBP[[i]]$clusterNum))
}

library(dplyr)
RBP_table=RBP_table[RBP_table$clusterNum>=5,]
RBP_table1=dplyr::distinct(RBP_table,.keep_all=T)
write.table(RBP_table1,'RBP_table.txt',quote = F,sep = '\t',row.names = F)



#=====================ceRNA网状分析====================
#要研究的基因
keygene<-read.table("PPI50_hub_genes.txt",header = F)[,1]
keygene

#数据库网址

miRNA_mRNA<-read.csv('/work/public/ceRNA/miRNA_mRNA.csv',row.names = 1)

net1<-miRNA_mRNA[miRNA_mRNA$mRNA%in%keygene,]
head(net1)
length(unique(net1$miRNA))#查看交集到的miRNA数目
length(unique(net1$mRNA))#查看交集到的mRNA数目

#读取starbase数据库种的miRNA_lncRNA关系对
#根据可靠性分为了Low、Median、High三个严格程度，可自行调整
miRNA_lncRNA<-read.csv('/work/public/ceRNA/starbase_miRNA_lncRNA_High.csv',row.names = 1)

net2<-miRNA_lncRNA[miRNA_lncRNA$miRNA%in%net1$miRNA,]
head(net2)
length(unique(net2$miRNA))#查看交集到的miRNA数目
length(unique(net2$lncRNA))#查看交集到的lncRNA数目

#lncRNA太多时根据miRNA数目进行筛选
lncRNA<-as.data.frame(table(net2$lncRNA))
lncRNA1<-lncRNA[lncRNA$Freq>30,]#阈值自行调整

#提取整合
net2<-net2[net2$lncRNA%in%lncRNA1$Var1,]
colnames(net1)<-c('miRNA','Target')
colnames(net2)<-c('miRNA','Target')
ceRNA<-rbind(net1,net2)
ceRNA$type<-c(rep('mRNA',nrow(net1)),rep('lncRNA',nrow(net2)))

#保存
write.table(ceRNA,'ceRNA.txt',sep = '\t',quote = F,row.names = F)



###===cellchat====
groupSize=10
mat <- cellchat@net$DR$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  pdf(paste(rownames(mat)[i],"_Net_circle.pdf",sep=""), width = 10, height = 6)
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
  dev.off()
}


