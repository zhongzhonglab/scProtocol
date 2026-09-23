options(stringsAsFactors = FALSE) #禁止chr转成factor
##清空环境
rm(list=ls())
library(Seurat)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(SCENIC)
library(doParallel)
library(foreach)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(ggplot2)
library(ggsci)
library(ggpubr)
library(scales)




#################################

Seurat::Idents(so_filter) <- "celltype_harmony_predicted_markers"
so_mesenchyme <- subset(so_filter, idents = c("Chondrocytes", "Endothelial Cells", "Fibroblasts", "Osteoblasts", "Progenitor Cells"), invert = FALSE)

write.csv(so_mesenchyme@assays$RNA@counts[VariableFeatures(so_mesenchyme), ], file = "/home/data/t190503/huangjl/Projects/HumanMandible/outputs/allSample/SCENIC/human_mandible_mesenchyme_3000HVGs_counts.csv")


cd Projects/HumanMandible/outputs/allSample/SCENIC/
nohup python3 /home/data/t190503/huangjl/Projects/2021Amato_mouse-external-genitalia/SCENIC/pySCENIC_argv.py --expression_matrix_path="/home/data/t190503/huangjl/Projects/HumanMandible/outputs/allSample/SCENIC/human_mandible_mesenchyme_3000HVGs_counts.csv" --matrix_row_is_cell="False" --scenic_database_path="/home/data/t190503/data/database/SCENIC/" --species="human" --num_workers=20 --method_grn="grnboost2" --add_file_prefix="human_mandible_mesenchyme_3000HVGs" > nohup_human_mandible_mesenchyme_3000HVGs.out &


#################################







so_path <- "/home/data/t190503/data/human_mandible/so_human_mandible_integration_3v3_20251110.qs"
scenicLoomPath <- "/home/data/t190503/huangjl/Projects/HumanMandible/outputs/allSample/SCENIC/human_mandible_mesenchyme_3000HVGs_scenic_result.loom"

so <- qs::qread(so_path)
loom <- SCopeLoomR::open_loom(scenicLoomPath)
regulons_incidMat <- SCopeLoomR::get_regulons(loom, column.attr.name="Regulons")
regulons <- SCENIC::regulonsToGeneLists(regulons_incidMat)
regulonAUC_obj <- SCopeLoomR::get_regulons_AUC(loom, column.attr.name='RegulonsAUC')


common_cells <- intersect(colnames(regulonAUC_obj), rownames(so@meta.data))
regulonAUC_obj <- regulonAUC_obj[, common_cells]
cellInfo <- so@meta.data[common_cells, ]


#######################################
############### 计算 RSS ##############
#######################################
group_show <- "celltype_harmony_predicted_markers"
cellInfo[, group_show] <- factor(cellInfo[, group_show], levels = gtools::mixedsort(unique(cellInfo[, group_show])))
# cellInfo <- so@meta.data
rss <- SCENIC::calcRSS(
	AUC=AUCell::getAUC(regulonAUC_obj), 
	cellAnnotation=cellInfo[colnames(regulonAUC_obj), group_show])
rss <- na.omit(rss)#去除含有NA的行
colnames(rss)
order <- gtools::mixedsort(colnames(rss))
rss <- rss[, order]
rssPlot <- SCENIC::plotRSS(rss, 
	zThreshold = 1.9, 
	cluster_columns = FALSE, 
	order_rows = TRUE, 
	thr=0.1, 
	varName = group_show, 
	col.low = '#330066', 
	col.mid = '#66CC66', 
	col.high = '#FFCC33')

p <- rssPlot$plot


#########################################
############### Rank curve ##############
#########################################
df_rss <- as.data.frame(rss) #rss特异性TF结果
#需要作图的细胞类型
celltype_vec <- colnames(df_rss)

celltype_regulon_list <- list()
celltype_TF_list <- list()
top_n <- 10

rssRanklist <- list()
for(i in 1:length(celltype_vec)) {
  data_rank_plot <- cbind(
  	as.data.frame(rownames(df_rss)), 
  	as.data.frame(df_rss[, celltype_vec[i]]))
  colnames(data_rank_plot) <- c("TF", "celltype")
  data_rank_plot <- na.omit(data_rank_plot)
  data_rank_plot <- data_rank_plot[order(data_rank_plot[, "celltype"], decreasing = TRUE),]
  data_rank_plot$rank <- seq(1, nrow(data_rank_plot))

  regulon_vec <- dplyr::pull(head(data_rank_plot, top_n), "TF")
  celltype_regulon_list[[celltype[i]]] <- regulon_vec
  celltype_TF_list[[celltype_vec[i]]] <- stringr::str_replace_all(regulon_vec, "\\(.\\)", "")

  ## ===== 保存前 30 个转录因子到 CSV =====  
  # top30 <- head(data_rank_plot, 30)
  # write.csv(top30, file = paste0("Top30_TF_", celltype[i], ".csv"), row.names = FALSE)
  ## ===== 作图 =====  
  p <- ggplot(data_rank_plot, aes(x = rank, y = celltype)) + 
    geom_point(size = 3, shape = 16, color = "#1F77B4", alpha = 0.4) + 
    geom_point(data = data_rank_plot[1:6,], size = 3, color = '#DC050C') + 
    theme_bw() + 
    theme(
    	axis.title = element_text(colour = 'black', size = 12), 
    	axis.text = element_text(colour = 'black', size = 10), 
    	axis.text.x = element_blank(), 
    	axis.ticks.x = element_blank()) + 
    labs(x = 'Regulons Rank', y = 'Specificity Score', title = celltype_vec[i]) + 
    ggrepel::geom_text_repel(
    	data = data_rank_plot[1:6,], 
    	aes(label = TF), 
    	color = "black", 
    	size = 3, 
    	fontface = "italic", 
    	arrow = grid::arrow(ends = "first", length = unit(0.01, "npc")), 
    	box.padding = 0.2, 
    	point.padding = 0.3, 
    	segment.color = 'black', 
    	segment.size = 0.3, 
    	force = 1, max.iter = 3e3)
  rssRanklist[[i]] <- p
}

combined_plot <- cowplot::plot_grid(plotlist = rssRanklist, ncol = length(rssRanklist))  # ncol 调整列数
combined_plot
ggsave(
  "./Rplots.pdf",
  combined_plot,
  height = 3,
  width = 15, 
  dpi = 600
)


############################################################
############ regulon activity 的平均 & 标准化热图 ###########
############################################################
order <- c()
top_n <- 4
for(i in 1:length(celltype_vec)) {
  data_rank_plot <- cbind(
  	as.data.frame(rownames(df_rss)), 
  	as.data.frame(df_rss[, celltype_vec[i]]))
  colnames(data_rank_plot) <- c("TF", "celltype")
  data_rank_plot <- na.omit(data_rank_plot)
  data_rank_plot <- data_rank_plot[order(data_rank_plot[, "celltype"], decreasing = TRUE),]
  data_rank_plot$rank <- seq(1, nrow(data_rank_plot))
  order <- c(order, data_rank_plot[, "TF"][1:top_n])
}
regulonAUC_obj <- regulonAUC_obj[SCENIC::onlyNonDuplicatedExtended(rownames(regulonAUC_obj)),]
regulonActivity_byCellType <- sapply(split(rownames(cellInfo), cellInfo[, group_show]), 
	function(cells) rowMeans(AUCell::getAUC(regulonAUC_obj)[, cells]))
regulonActivity_byCellType_Scaled <- t(scale(t(regulonActivity_byCellType), center = T, scale=T))
p <- ComplexHeatmap::Heatmap(
	regulonActivity_byCellType_Scaled[order,], 
	name="Regulon activity (z-score)", 
  col = colorRamp2::colorRamp2(seq(from=-2,to=2,length=11), rev(RColorBrewer::brewer.pal(11,"Spectral"))), 
  show_row_names =TRUE, 
  show_column_names = TRUE, 
  row_names_gp = grid::gpar(fontsize = 12), 
  clustering_method_rows = "ward.D2", 
  clustering_method_columns = "ward.D2", 
  row_title_rot = 0, 
  cluster_rows = FALSE, 
  cluster_row_slices = FALSE, 
  cluster_columns = FALSE
)

pdf("./Rplots.pdf", width = 8, height = 6)
p
dev.off()


p1 <- ComplexHeatmap::Heatmap(
  regulonActivity_byCellType_Scaled[1:30,], 
  name="Regulon activity (z-score)")
pdf("./Rplots.pdf", width = 8, height = 6)
p1
dev.off()



################################################
######### 每个celltype的特异性regulon ###########
################################################
# regulonActivity_byGroup_Scaled <- regulonActivity_byCellType_Scaled[1:30,]
rss <- regulonActivity_byCellType_Scaled
top_n <- 5
df <- do.call(rbind, 
  lapply(1:ncol(rss), 
    function(i) {
      dat = data.frame(
        regulon = rownames(rss),# 当前regulon的名称
        cluster = colnames(rss)[i],# 当前cluster的名称
        sd.1 = rss[,i],# 当前cluster中每个调控因子的值
        sd.2 = apply(rss[,-i], 1, median) #除了当前cluster之外的所有cluster 中该调控因子的中位值
      )      
    }
  )
)
df$fc=df$sd.1 - df$sd.2

top <- df %>% 
  dplyr::group_by(cluster) %>% 
  dplyr::top_n(top_n, fc)

rowcn = data.frame(regulon = top$cluster)
n = rss[top$regulon,]
breaksList= seq(-1.5,1.5, by =0.1)
colors <- colorRampPalette(c("#336699","white","tomato"))(length(breaksList))
p <- pheatmap::pheatmap(n, 
	color= colors, 
	cluster_rows= F, 
	cluster_cols= FALSE, 
	show_rownames= T, 
	fontsize_row=12, 
	fontsize_col=12, 
	annotation_names_row= FALSE)

pdf("./Rplots.pdf", width = 8, height = 6)
p
dev.off()


########################################
######## SeuratExtend Heatmap ##########
########################################
so_scenic <- so[, common_cells]
so_scenic <- SeuratExtend::ImportPyscenicLoom(
  scenicLoomPath, 
  seu = so_scenic)

group_show <- "celltype_harmony_predicted_markers"
selected_clusters <- celltype_vec
top_n <- 4 # Top n rows for each cluster
font_size <- 12

tf_auc <- so_scenic@misc$SCENIC$RegulonsAUC
## Identifying Top Activated Mouse Hypospadias TFs in groups
tf_zscore <- SeuratExtend::CalcStats(
  tf_auc, 
  method = "zscore", 
  f = so_scenic@meta.data[rownames(tf_auc), group_show], 
  p.threshold = 0.05, 
  order = "p", 
  n = top_n, 
  t = TRUE)

p <- SeuratExtend::Heatmap(as.data.frame(t(tf_zscore))[selected_clusters, ], lab_fill = "zscore") + 
  theme(
  	plot.margin = unit(c(1,1,1,1), "cm"), 
  	axis.text.x = element_text(size = font_size), 
  	axis.text.y = element_text(size = font_size)
  )

pdf("./Rplots.pdf", width = 8, height = 3)
p
dev.off()



###################################
###### Add regulon to Seurat ######
###################################
AUCmatrix <- regulonAUC_obj@assays@data@listData$AUC
AUCmatrix <- data.frame(t(AUCmatrix), check.names=FALSE)

so_scenic <- Seurat::AddMetaData(so_scenic, metadata = AUCmatrix)



###################################
####### Regulon FeaturePlot #######
###################################
regulonToPlot <- "SOX9(+)"
reduction <- "umap_harmony"
Seurat::DefaultAssay(so_scenic) <- "TF"
p1 <- SeuratExtend::DimPlot2(
  so_scenic,
  features = regulonToPlot, 
  reduction = reduction, 
  cols = "OrRd",
  theme = SeuratExtend::theme_umap_arrows()
)
Seurat::DefaultAssay(so_scenic) <- "RNA"
p1

p2 <- myCellDimPlot(
	so = so_scenic,
  group = "celltype_harmony_predicted_markers",
  reduction = reduction)

plotlist <- list(p1, p2)
p <- cowplot::plot_grid(plotlist = plotlist, ncol = length(plotlist))  # ncol 调整列数

ggsave(
  "./Rplots.pdf",
  p,
  height = 4,
  width = 9, 
  dpi = 600
)


####################################
####### regulon AUC Dotplot ########
####################################
top_n <- 3
regulon_vec <- c()
for (i in 1:length(rssRanklist)) {
	regulon_vec <- c(regulon_vec, rssRanklist[[i]][["data"]]$TF[1:top_n])
}

p <- Seurat::DotPlot(
	so_scenic, 
  features = regulon_vec, 
  group.by = "celltype_harmony_predicted_markers"
) + 
labs(x = NULL, y = NULL) + 
scale_color_distiller(palette = "Spectral") + 
guides(
  color = guide_colorbar(title = "AUC Score"),
  size  = guide_legend(title = "Percent of Positive Score")) + 
# coord_flip() + 
RotatedAxis() + 
ggtitle("Regulon AUC Score") + 
theme(
  legend.position = "right", 
  plot.title = element_text(hjust = 0.5, face = "bold")
)
p


p_list <- scCustomize::Clustered_DotPlot(
	seurat_object = so_scenic, 
	colors_use_exp=c('gray','red'), 
	print_exp_quantiles=F, 
	features=regulon_vec, 
	cluster_ident=T)
p <- p_list[[2]]



############################################
################  ViolinPlot ###############
############################################
GeomSplitViolin <- ggplot2::ggproto("GeomSplitViolin", GeomViolin, 
	draw_group = function(self, data, ..., draw_quantiles =NULL) {
		data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
		grp <- data[1, "group"]
		newdata <- plyr::arrange(transform(data, x =if(grp %% 2 == 1) xminv else xmaxv), if(grp %% 2 == 1) y else -y)
		newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
		newdata[c(1,nrow(newdata) -1,nrow(newdata)),"x"] <-round(newdata[1,"x"])
    if(length(draw_quantiles) >0& !scales::zero_range(range(data$y))) {
    	stopifnot(all(draw_quantiles >=0),all(draw_quantiles <= 1))
    	quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
    	aesthetics <- data[rep(1,nrow(quantiles)),setdiff(names(data),c("x","y")), drop =FALSE]
    	aesthetics$alpha <- rep(1,nrow(quantiles))
    	both <- cbind(quantiles, aesthetics)
    	quantile_grob <- GeomPath$draw_panel(both, ...)
    	ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
    } else {
    	ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
    }
  }
)
geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", position = "identity", ..., 
	draw_quantiles = NULL, 
	trim =TRUE, 
	scale ="area", 
	na.rm =FALSE, 
	show.legend = NA, 
	inherit.aes =TRUE
) {
	layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, 
		position = position, show.legend = show.legend, inherit.aes = inherit.aes, 
		params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, 
		na.rm = na.rm, ...))
}


regulonToPlot <- "CEBPD(-)"
x <- "celltype_harmony_predicted_markers"
group_by <- "Condition"
plotData <- so_scenic@meta.data[, c(regulonToPlot, x, group_by)]

colnames(plotData) <- c("y", "x", "group_by")
p <- ggplot(plotData,aes(x, y, fill = group_by)) + 
  geom_split_violin(scale = "area", color=NA, trim=F, alpha =0.5) + 
  # scale_x_discrete("Celltype") + 
  # scale_y_continuous(regulonToPlot[1]) + 
  ggtitle(regulonToPlot) + 
  labs(x = NULL, y = "AUC Score") +
  scale_fill_manual(
  	values = c("Case"="#f3a299","Control"="#a4dbe8"), 
  	breaks = c("Case","Control"),
  	labels=c("Case","Control")) + 
  theme_bw() + 
  theme(
  	panel.grid = element_blank(), 
  	axis.ticks.length = unit(.25,"cm"), 
  	legend.title = element_blank(), 
  	plot.margin = unit(c(1,1,1,1), "cm"), 
  	plot.title = element_text(hjust = 0.5, face = "bold")
  ) + 
  ggpubr::stat_compare_means(
  	aes(group=group_by), 
  	symnum.args=list(
  		cutpoints = c(0,0.001,0.01,0.05,1), 
  		symbols = c("***","**","*","NS")), 
  	label ="p.signif", 
  	size =5
  )
p




############################################
######## TF enrichment per celltype ########
############################################
setwd("/home/data/t190503/huangjl/ShinyApps/scProtocol/app/")
config <- configr::read.config(file = file.path("config-files/config.yaml"))
custom_colors_list <- list()
colors_dutch <- config$global_settings$color_settings$colors_dutch
colors_spanish <- config$global_settings$color_settings$colors_spanish
colors_german <- config$global_settings$color_settings$colors_german
colors_china <- config$global_settings$color_settings$colors_china
custom_colors_list$discrete <- c(colors_dutch, colors_spanish, colors_german, colors_china)
custom_colors_list$samples <- config$global_settings$color_settings$colors_samples %>% unlist()
source("/home/data/t190503/huangjl/ShinyApps/scProtocol/app/utils/enrichmentAnalysis.R")
species <- "human"
pAdjustMethod = "BH"
ont <- "ALL"
if (species == "human" || species == "Human") {
  OrgDb <- "org.Hs.eg.db"
  organism <- "Homo sapiens"
} else if (species == "mouse" || species == "Mouse") {
  OrgDb <- "org.Mm.eg.db"
  organism <- "Mus musculus"
}

go_enrichment_result_list <- list()
for (i in 1:length(celltype_TF_list)) {
  ct <- names(celltype_TF_list)[i]
  tf_vec <- celltype_TF_list[[ct]]
  enrich.go <- run_GO_1_offline(
    gene_vec = tf_vec, 
    species = species, 
    ont = ont, 
    pAdjustMethod = pAdjustMethod, 
    pvalueCutoff = 1, 
    qvalueCutoff = 1
  )
  if (is.null(enrich.go)) {
    go_enrichment_result_list[[ct]] <- "NULL"
  } else {
    go_enrichment_result_list[[ct]] <- enrich.go
  }
}

plot_list <- plot_GO_clusters_barplot(go_enrichment_result_list, n_term_to_show = 5)

ont_show <- "BP"
tmp_plot_list <- list()
cl_vec <- gtools::mixedsort(names(plot_list))
for (i in 1:length(cl_vec)) {
  cl <- cl_vec[i]
  tmp_plot_list[[cl]] <- plot_list[[cl]][[ont_show]]
}

p <- patchwork::wrap_plots(plotlist = tmp_plot_list, ncol = 3)
ggsave(
  "./Rplots.pdf",
  tmp_plot_list[["Cycling Cells"]],
  height = 3,
  width = 8, 
  dpi = 600
)



so_tmp <- qs::qread("/home/data/t190503/data/human_mandible/so_human_mandible_integration_3v3_20251110.qs")
so_tmp <- so_tmp[, common_cells]
p <- Seurat::DotPlot(
	so_tmp, 
  features = lapply(celltype_TF_list, function(x){return(x[1:4])}) %>% unlist() %>% unname() %>% unique(), 
  group.by = "celltype_harmony_predicted_markers"
) + 
labs(x = NULL, y = NULL) + 
scale_color_distiller(palette = "Spectral") + 
# guides(
#   color = guide_colorbar(title = "AUC Score"),
#   size  = guide_legend(title = "Percent of Positive Score")) + 
# coord_flip() + 
RotatedAxis() + 
ggtitle("TF Expression") + 
theme(
  legend.position = "right", 
  plot.title = element_text(hjust = 0.5, face = "bold")
)
p





#####################################################################################
######################### Targets enrichment per celltype ###########################
#####################################################################################
species <- "human"
ont <- "BP"
pAdjustMethod <- "BH"
regulon_vec <- celltype_regulon_list[["Chondrocytes"]]

tf_gene_list <- so_scenic@misc$SCENIC$Regulons
regulon_target_list <- tf_gene_list[regulon_vec]


go_results <- lapply(names(regulon_target_list), function(tf) {
  # ego <- enrichGO(
  #   gene = regulon_target_list[[tf]],
  #   OrgDb = org.Mm.eg.db,
  #   keyType = "SYMBOL",
  #   ont = "BP",
  #   pvalueCutoff = 0.05,
  #   qvalueCutoff = 0.05,
  #   readable = TRUE
  # )
  enrich.go <- run_GO_1_offline(
    gene_vec = regulon_target_list[[tf]], 
    species = species, 
    ont = ont, 
    pAdjustMethod = pAdjustMethod, 
    pvalueCutoff = 1, 
    qvalueCutoff = 1
  )
  data.frame(
    tf = tf,
    GOID = enrich.go@result$ID,
    Description = enrich.go@result$Description,
    adjP = enrich.go@result$p.adjust,
    stringsAsFactors = FALSE
  )
})

# 合并结果
go_df <- do.call(rbind, go_results)

# 计算-log10(adjP)
go_df$log10_adjP <- -log10(go_df$adjP)


plotData <- go_df %>% 
  # dplyr::filter(ONTOLOGY %in% go_type) %>% 
  dplyr::group_by(tf) %>% 
  dplyr::slice_head(n = 3) %>% 
  as.data.frame()
# plotData <- plotData %>% dplyr::filter(GOID %in% setdiff(plotData$GOID, plotData$GOID[duplicated(plotData$GOID)]))
plotData[, "ID"] <- 1:nrow(plotData) %>% as.character()
plotData <- plotData[rev(seq_len(nrow(plotData))), ]   # 反转行顺序
plotData$ID <- factor(plotData$ID, levels = plotData$ID)   # 按新行序设置水平
plotData[, "Description"] <- factor(plotData[, "Description"], levels = plotData[, "Description"] %>% unique())




x_title_size <- 15
x_text_size <- 12
y_title_size <- 15
y_text_size <- 12

mytheme = theme(
	axis.text.x = element_text(hjust = 0.5, size = x_text_size), 
  # axis.ticks.y = element_blank(),
  axis.text.y = element_text(size = y_text_size), 
  axis.title.x = element_text(size = x_title_size), 
  axis.title.y = element_text(size = y_title_size), 
  axis.line = element_line(linewidth = 1),
  plot.margin = unit(c(1,1,1,1), "cm"),
  plot.title = element_text(hjust = 0.5, size = 16), 
  legend.title = element_text(size = 12), 
  legend.text = element_text(size = 12), 
  legend.position = "right",
  legend.background = element_rect(fill = 'transparent')
)

p <- ggplot(data = plotData, aes(x = ID, y = log10_adjP, fill = tf)) +
    geom_col() + 
    labs(x = NULL, y = bquote("-"~Log[10]~"(P value)"), title = NULL) + 
    scale_x_discrete(labels = plotData[, "Description"]) + 
    labs(fill = "Regulon") + 
    # scale_fill_manual(name = "Regulon", values = setNames(c("#8dd3c7", "#ffffb3", "#bebada", "#fb7f71"), names(regulons))) + 
    coord_flip() + 
    theme_classic() +
    mytheme

p
                  
p <- patchwork::wrap_plots(plotlist = tmp_plot_list, ncol = 3)




x_title_size <- 15
x_text_size <- 12
y_title_size <- 15
y_text_size <- 12
ggplot(data = plotData, aes(x = tf, y = ID)) + 
	geom_point(aes(color = tf, size = log10_adjP)) + 
	# scale_color_manual(name = "Regulon", values = setNames(c("#8dd3c7", "#ffffb3", "#bebada", "#fb7f71"), names(regulons))) + 
	ggtitle("Enrichment of Target Genes") + 
	scale_size(name = bquote("-"~Log[10]~"(P value)")) + 
	scale_y_discrete(labels = plotData[, "Description"]) + 
	labs(y = "Description") + 
	guides(color = guide_legend(title = "Regulon", ncol = 2)) + 
	# coord_fixed() +
	theme_bw() +
	theme(
		plot.title = element_text(hjust = 0.5, size = 16), 
		plot.margin = unit(c(1,1,1,1), "cm"), 
	  axis.title = element_blank(), 
	  axis.text.x = element_text(angle = 45, hjust = 1, size = x_text_size), 
	  axis.text.y = element_text(size = y_text_size),
	  panel.grid.major = element_line(linetype = "dashed"), 
	  panel.grid.minor = element_line(linetype = "dashed")
	)

plotly::ggplotly(p, tooltip = c("x", "y", "color"))