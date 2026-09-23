Sys.setenv(RETICULATE_MINICONDA_PATH="/root/.local/share/miniconda3/")

my_perform_gam_analysis <- function (df_melt, x_variable, features, fate_names)
{
  library(mgcv)
  predictions <- data.frame()
  for (gene in features) {
    for (fate in fate_names) {
      subset_df <- df_melt[df_melt$Gene == gene & df_melt$cell_fate == fate, ]

      if (x_variable == "Pseudotime") {
        model <- mgcv::gam(Expression ~ s(Pseudotime), data = subset_df)
        pseudo_seq <- seq(min(subset_df$Pseudotime), max(subset_df$Pseudotime), length.out = 200)
        grid_df <- data.frame(
          Pseudotime = pseudo_seq, 
          Gene = gene,
          cell_fate = fate, 
          Expression = NA)
        grid_df$Predicted <- stats::predict(model, newdata = grid_df)
        predictions <- rbind(predictions, grid_df)
      } else {
        formula_str <- as.formula(glue::glue("Expression ~ s({x_variable})"))
        model <- mgcv::gam(formula_str, data = subset_df)
        x_seq <- seq(min(subset_df[, x_variable]), max(subset_df[, x_variable]), length.out = 200)
        grid_df <- data.frame(
          x = x_seq, 
          Gene = gene,
          cell_fate = fate, 
          Expression = NA)
        colnames(grid_df)[1] <- x_variable
        grid_df$Predicted <- stats::predict(model, newdata = grid_df)
        predictions <- rbind(predictions, grid_df)
      }
      
    }
  }
  predictions$Gene <- factor(predictions$Gene, levels = unique(predictions$Gene))
  return(predictions)
}




so <- qs2::qs_read("/home/huangjl/ShinyApp/scProtocol/app/example_data/so_filter_microtia.qs2")

##########################
### Select cell subset ###
##########################

Seurat::Idents(so) <- "celltype"
so_subset <- subset(so, idents = c("CSPC", "Chond"), invert = FALSE)


####################
### Run Palantir ###
####################
Seurat::Idents(so_subset) <- "subcelltype"
so_subset <- SeuratExtend::Palantir.RunDM(so_subset, reduction = "harmony")

#### choose root

# root_cluster_cells <- colnames(so_subset)[so_subset@meta.data[, "subcelltype"] == "CSPC"]
# so_subset <- SeuratExtend::Palantir.Pseudotime(
#   so_subset, 
#   start_cell = root_cluster_cells)

root_cell <- "M3_GCGATCGCAGGCACAA-1"
so_subset <- SeuratExtend::Palantir.Pseudotime(
  so_subset, 
  start_cell = root_cell)

ps <- so_subset@misc$Palantir$Pseudotime
if (ncol(ps) < 3) {
	ps[, "lineage1"] <- ps[, "Pseudotime"]
} else {
	for (i in 1:(ncol(ps)-2)) {
	  colnames(ps)[2+i] <- glue::glue("lineage{i}")
	}
}

so_subset@meta.data[,colnames(ps)] <- ps
# ps$cluster <- so_subset@meta.data[, "harmony_res.0.1"]
p1 <- SeuratExtend::DimPlot2(so_subset, features = "Pseudotime", reduction = "pca", 
         cols = list(continuous = "D"), theme = NoAxes())
p2 <- SeuratExtend::DimPlot2(so_subset, reduction = "pca", group.by = "subcelltype", label = TRUE)
# p1 + p2
ggsave(
  file = glue::glue("Rplots.pdf"), 
  plot = p1+p2, 
  width = 16, 
  height = 8, 
  limitsize = TRUE, 
  dpi = 600
)


################## PCA plot ####################
{
	x_title_size <- 15
	x_text_size <- 12
	y_title_size <- 15
	y_text_size <- 12

	embedding_centers_cluster <- tibble::tibble(
	  dim_1 = so_subset@reductions[["pca"]]@cell.embeddings[, 1],
	  dim_2 = so_subset@reductions[["pca"]]@cell.embeddings[, 2],
	  cluster = so_subset@meta.data[, "subcelltype"]
	) %>%
	dplyr::group_by(cluster) %>%
	dplyr::summarize(x = median(dim_1), y = median(dim_2))

	stdevs <- SeuratObject::Stdev(object = so_subset, reduction = "pca")

	# 通过平方得到方差，再计算每个方差的百分比
	# variance_explained就是每个主成分所解释的数据变异所占的比例
	variance_explained <- (stdevs^2) / sum(stdevs^2)

	# 将计算结果格式化为百分比字符串，便于后续使用
	# 例如，PC1可能被格式化为 "PC1 (25.12%)"
	percentVar <- paste0(colnames(SeuratObject::Embeddings(so_subset, reduction = "pca")), 
	                     " (", round(variance_explained * 100, 2), "%)")

	# 提取PCA降维后的细胞坐标矩阵
	pca_coords <- SeuratObject::Embeddings(object = so_subset, reduction = "pca")[, 1:2]

	# 将矩阵转换为ggplot2更容易处理的数据框
	pca_df <- as.data.frame(pca_coords)
	colnames(pca_df) <- c("PC1", "PC2")
	# 通常还需要将细胞分组信息（例如细胞类型）添加到这个数据框中
	pca_df$celltype <- so_subset@meta.data[, "subcelltype"]

	# 使用ggplot2绘图
	p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = celltype)) +
	  geom_point(size = 0.5, alpha = 0.8) +  # alpha调整点的透明度，避免过度重叠
	  geom_label(
	    data = embedding_centers_cluster,
	    mapping = aes(x, y, label = cluster),
	    size = 4.5,
	    fill = 'white',
	    color = 'black',
	    fontface = 'bold',
	    alpha = 0.2,
	    linewidth = 0,
	    show.legend = FALSE
	  ) +
	  labs(x = percentVar[1],                # 将PC1的标签设置为带百分比的形式
	       y = percentVar[2],                # 将PC2的标签设置为带百分比的形式
	       title = NULL) + 
	  coord_flip() + 
	  theme_classic() +                       # 使用简洁的主题
	  theme(
		  axis.ticks.x = element_blank(), 
		  axis.ticks.y = element_blank(), 
		  axis.text.x = element_blank(), 
		  axis.text.y = element_blank(), 
		  axis.title.x = element_text(size = x_title_size), 
		  axis.title.y = element_text(size = y_title_size), 
		  axis.line = element_line(linewidth = 1),
		  plot.margin = unit(c(1,1,1,1), "cm"),
		  plot.title = element_text(hjust = 0.5, size = 16), 
		  legend.title = element_text(size = 12), 
		  legend.text = element_text(size = 12), 
		  legend.position = "none",
		  legend.background = element_rect(fill = 'transparent')
	  )

	pdf("Rplots.pdf", width = 6, height = 4)
	print(p)
	dev.off()
}



################ Gene expression Curve ################
# Generate gene trend curves
p <- SeuratExtend::GeneTrendCurve.Palantir(so_subset, features = c("CD14", "FCGR3A"), pseudotime.data = ps)
pdf("Rplots.pdf", width = 8, height = 6)
p
dev.off()



p <- SeuratExtend::DimPlot2(so_subset, reduction = "pca", group.by = "subcelltype", label = TRUE) + 
  scale_x_continuous(name = percentVar[1])
pdf("Rplots.pdf", width = 4, height = 6)
p
dev.off()







#######################################################################################
library(SeuratExtend)
Seurat::Idents(so) <- "celltype"
so_subset <- subset(so, idents = c("CSPC", "Chond"), invert = FALSE)
reduction <- "harmony"

so_subset <- SeuratObject::JoinLayers(so_subset)
so_subset <- SeuratExtend::RunSlingshot(
	so_subset, 
	group.by = "subcelltype", 
	start.clus = "CSPC", 
	reducedDim = toupper(reduction))

sling <- so_subset@misc$slingshot[[toupper(reduction)]]$SlingPseudotime
so_subset@meta.data[, colnames(sling)] <- as.data.frame(sling)
SeuratExtend::DimPlot2(so_subset, reduction = "ms", features = colnames(sling), cols = "C", theme = NoAxes())
SeuratExtend::DimPlot2(so_subset, reduction = "umap_harmony", features = colnames(sling), cols = "C", theme = NoAxes())


# Gene Trend Curves for Slingshot Pseudotime
p <- SeuratExtend::GeneTrendCurve.Slingshot(
	so_subset, 
	features = c("SOX9", "COL11A1"), 
	pseudotime.data = toupper(reduction), 
	point = TRUE, 
	pt.alpha = 0.3,
	pt.size = 1,
	ncol = NULL
)
pdf("Rplots.pdf", width = 8, height = 3)
p
dev.off()













##### input
reduction <- "harmony"
group_by <- "subcelltype"
start_cluster <- "CSPC"
gene_vec <- c("SOX9", "COL11A1")
x_variable <- "PC_2"

if (get_seurat_version(so_subset) == "V5") {
	so_subset <- SeuratObject::JoinLayers(so_subset)
}

so_subset <- SeuratExtend::RunSlingshot(
	so_subset, 
	group.by = group_by, 
	start.clus = start_cluster, 
	reducedDim = toupper(reduction))
pseudotime_df <- so_subset@misc$slingshot[[toupper(reduction)]]$SlingPseudotime %>% as.data.frame()
fate_names <- colnames(pseudotime_df)
pseudotime_df[, group_by] <- so_subset@meta.data[, group_by]

# add reduction to pseudotime_df
reduction_vec <- so_subset@reductions %>% names()
dim_name_vec <- c()
for (i in 1:length(reduction_vec)) {
	r <- reduction_vec[i]
	df_coordinate <- so_subset@reductions[[r]]@cell.embeddings[, 1:2]
	pseudotime_df <- cbind(pseudotime_df, df_coordinate)
	dim_name_vec <- c(dim_name_vec, colnames(df_coordinate))
}


df <- cbind(
	pseudotime_df, 
	Seurat::FetchData(seu, vars = gene_vec, clean = "none")
)
df <- tibble::rownames_to_column(df, var = "cell") %>% as.data.frame()
df_melt_gene <- reshape2::melt(
	df, 
	id.vars = c("cell", dim_name_vec, group_by, fate_names), 
	measure.vars = gene_vec,
  variable.name = "Gene", 
  value.name = "Expression"
)
df_melt <- reshape2::melt(
	df_melt_gene, 
	id.vars = c("cell", dim_name_vec, group_by, "Gene", "Expression"),
  measure.vars = fate_names, 
  variable.name = "cell_fate",
  value.name = "Pseudotime"
)
df_melt$Gene <- factor(df_melt$Gene, levels = unique(df_melt$Gene))
df_melt <- na.omit(df_melt)


### gam regression ###
predictions <- my_perform_gam_analysis(
	df_melt, 
	x_variable = x_variable, 
	gene_vec,
  fate_names
)


pt.alpha <- 0.3
pt.size <- 1
ncol <- length(gene_vec)
group_values <- gtools::mixedsort(df_melt[, group_by] %>% unique())
p <- ggplot() + 
  geom_point(
  	data = df_melt, 
  	aes(!!sym(x_variable), Expression, color = !!sym(group_by)), 
  	alpha = pt.alpha, 
  	size = pt.size,
    shape = 16) + 
  # geom_line(
	# 	data = predictions, 
	# 	aes(!!sym(x_variable), Predicted, color = cell_fate), 
	# 	linewidth = 1
	# ) + 
	scale_color_manual(
		name = "Cell Type", 
		values = setNames(
			c("#8dd3c7", "#ffffb3", "#bebada", "#fb7f71")[1:length(group_values)], 
			group_values
		)
  ) + 
	ggnewscale::new_scale_color() + 
	geom_smooth(
		data = df_melt, 
		aes(x = !!sym(x_variable), y = Expression, color = cell_fate), 
		linewidth = 1,
    se = TRUE, 
    show.legend = ifelse(length(fate_names) > 1, TRUE, FALSE)
  ) + 
  labs(x = x_variable, y = "Gene Expression", color = "Cell Fate") + 
  scale_color_manual(
		values = setNames(
			c("#6b5458", "#ebeee8", "#efc4ce", "#420b2f")[1:length(fate_names)], 
			fate_names
		)
  ) + 
  theme_classic() + 
  theme(
  	strip.background = element_blank(),
    strip.placement = "outside", 
    strip.text.x = element_text(face = "bold", size = 10)) + 
  facet_wrap(~Gene, scales = "free", ncol = ncol) + 
  scale_x_continuous(expand = c(0, 0))

pdf("Rplots.pdf", width = 8, height = 3)
p
dev.off()



