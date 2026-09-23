library(SeuratWrappers)
library(miloR)
library(SingleCellExperiment)
library(scater)#BiocManager::install("scran")
library(scran)
library(dplyr)
library(patchwork)
library(Seurat)
library(ggbeeswarm)
library(scales)
library(forcats)
library(data.table)
library(stringr)


#miloR输入对象是SingleCellExperiment，所以我们是常用的seurat对象的话，转化一下
so_filter <- as.SingleCellExperiment(so_filter)
so_filter_milo <- miloR::Milo(so_filter)

# KNN-Graph
so_filter_milo <- miloR::buildGraph(
	so_filter_milo, 
	reduced.dim = "HARMONY", 
	k = 30, 
	d = 50)

# 在图上定义邻域
so_filter_milo <- miloR::makeNhoods(
  so_filter_milo, 
  prop=0.2,#定义要随机抽样的图顶点的比例，通常为0.1-0.2
  k = 30, #建议使用与buildGraph一样的k值
  d=50, #KNN降维数，建议使用与buildGraph一样的d值
  refined = TRUE)

# 量化每个邻域的细胞数量
so_filter_milo <- miloR::countCells(
	so_filter_milo, 
	meta.data = data.frame(colData(so_filter_milo)), 
	sample="orig.ident")

# 构建分组矩阵
traj_design <- data.frame(colData(so_filter_milo))[,c("orig.ident", "Condition")]#分别是重复样本ID和分组
traj_design$orig.ident <- as.factor(traj_design$orig.ident)
traj_design <- distinct(traj_design)
rownames(traj_design) <- traj_design$orig.ident

# 计算细胞距离
so_filter_milo <- miloR::calcNhoodDistance(so_filter_milo, d=50)

# 两个分组之间的差异分析
da_results <- miloR::testNhoods(
	so_filter_milo, 
	design = ~ Condition, 
	design.df = traj_design)

# 为可视化建立一个抽象的邻域图
so_filter_milo <- miloR::buildNhoodGraph(so_filter_milo)

# ggplot(da_results, aes(PValue)) + geom_histogram(bins=50)
# ggplot(da_results, aes(logFC, -log10(SpatialFDR))) + 
#   geom_point() + 
#   geom_hline(yintercept = 1)
# plotReducedDim(so_filter_milo, dimred = "UMAP", colour_by="celltype_harmony_predicted_markers", text_size = 3, point_size=0.1)
# plotUMAP(so_filter_milo, colour_by = "celltype_harmony_predicted_markers")
# plotNhoodGraphDA(so_filter_milo, da_results, alpha=0.1) + 
#   scale_fill_gradient2(low="#070091",#修改颜色
#   	mid="lightgrey", 
#   	high="#910000", 
#   	name="log2FC", 
#   	limits=c(-5,5), 
#   	oob=squish)

da_results <- miloR::annotateNhoods(so_filter_milo, da_results, coldata_col = "celltype_harmony_predicted_markers")
# plotDAbeeswarm(da_results, group.by = "celltype_harmony_predicted_markers") + 
#   scale_color_gradient2(low="#070091", 
#   	mid="lightgrey", 
#   	high="#910000", 
#   	limits=c(-5,5),  
#   	ob=squish) + 
#   labs(x="", y="Log2 Fold Change") + 
#   theme_bw(base_size=10) + 
#   theme(axis.text = element_text(colour = 'black'))

da_results[, "celltype_harmony_predicted_markers"] <- factor(da_results[, "celltype_harmony_predicted_markers"], levels = da_results$celltype_harmony_predicted_markers %>% table() %>% names())
plotDAbeeswarm(da_results, group.by = "celltype_harmony_predicted_markers", alpha=1) + 
  geom_boxplot(aes(group = celltype_harmony_predicted_markers), outlier.shape = NA) + 
  scale_color_gradient2(midpoint=0, low="blue", mid="white",high="red", space ="Lab")+ 
  geom_hline(yintercept=0, linetype="dashed")