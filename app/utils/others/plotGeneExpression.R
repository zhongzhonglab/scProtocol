#https://divingintogeneticsandgenomics.rbind.io/post/stacked-violin-plot-for-visualizing-single-cell-data-in-seurat/
library(Seurat)
library(patchwork)
library(ggplot2)

## remove the x-axis text and tick
## plot.margin to adjust the white space between each plot.
## ... pass any arguments to VlnPlot in Seurat
modify_vlnplot <- function(obj, feature, pt.size = 0, plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"), test_sign = NA, label  = "p.signif", ...) {
  p <- VlnPlot(obj, features = feature, pt.size = pt.size, ... )  + 
    xlab("") + ylab(feature) + ggtitle("") + 
    theme(legend.position = "none",
          plot.title= element_blank(),
          axis.title.x = element_blank(),
          axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.title.y = element_text(size = rel(1), angle = 0), 
          axis.text.y = element_text(size = rel(1)), 
          plot.margin = plot.margin)
  return(p)
}

## extract the max value of the y axis
extract_max <- function(p){
  ymax <- max(ggplot_build(p)$layout$panel_scales_y[[1]]$range$range)
  return(ceiling(ymax))
}


## main function
StackedVlnPlot <- function(obj, features, pt.size = 0, plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"), ...) {
  
  plot_list <- purrr::map(features, function(x) modify_vlnplot(obj = obj,feature = x, ...))
  
  # Add back x-axis title to bottom plot. patchwork is going to support this?
  plot_list[[length(plot_list)]]<- plot_list[[length(plot_list)]] +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.ticks.x = element_line())
  
  # change the y-axis tick to only max value 
  ymaxs <- purrr::map_dbl(plot_list, extract_max)
  plot_list <- purrr::map2(plot_list, ymaxs, function(x,y) x + 
                            scale_y_continuous(breaks = c(y)) + 
                            expand_limits(y = y))

  p <- patchwork::wrap_plots(plotlist = plot_list, ncol = 1)
  return(p)
}


plotGeneExpressionViolin <- function(so, gene_vec, group.by, ncol = 3) {
  plotlist <- list()
  # gene_vec <- c("Sox9", "Col1a1", "Col2a1", "Col5a2", "Col1a2", "Col9a2", "Col5a1", "Col9a1")
  # gene_vec <- c("Sox9", "Cdh1", "Cdh2")
  # group.by <- "h674A_Sox9KO"
  for (i in 1:length(gene_vec)) {
    g <- gene_vec[i]
    y <- "Expression"
    plotData <- Seurat::FetchData(so, vars=g); colnames(plotData) <- y
    plotData <- plotData %>% dplyr::mutate(gene = g)
    plotData <- cbind(plotData, so@meta.data %>% dplyr::select(!!sym(group.by)))
    plotData[, group.by] <- factor(plotData[, group.by], levels = gtools::mixedsort(unique(plotData[, group.by])))

    num_of_attribute_value <- so@meta.data[, group.by] %>% unique() %>% length()
    if (num_of_attribute_value == 2) {
      # palette <- c("#FC4E07", "#00AFBB")
      palette <- "npg"
      p <- ggpubr::ggviolin(
        plotData, 
        group.by, 
        y, 
        fill = group.by, 
        palette = palette, 
        size = 0.5
      )

      stat.test <- ggpubr::compare_means(
        as.formula(glue::glue("`{y}` ~ `{group.by}`")), 
        data = plotData, 
        method = "wilcox.test"
      )
      stat.test <- stat.test %>% mutate(y.position = 1.1*max(plotData[, y]))
      # 自定义p value格式
      stat.test$label <- ifelse(
        stat.test$p < 0.0001, 
        paste0("p = ", format(stat.test$p, scientific = TRUE, digits = 2)), 
        paste0("p = ", format(stat.test$p, digits = 3))
      )

      p <- p + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE)
    } else {
      palette <- custom_colors_list$discrete[1:num_of_attribute_value]
      p <- ggpubr::ggviolin(
        plotData, 
        group.by, 
        y, 
        fill = group.by, 
        palette = palette, 
        size = 0.5
      )
    }

    p <- p + 
      ggtitle(g) + 
      theme(
        axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 14), 
        axis.title.y = element_text(size = 14), 
        # axis.text.x = element_blank(), 
        # panel.grid.major.x = element_blank(),
        # panel.grid.minor.x = element_blank(),
        legend.position = 'none', 
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )

    plotlist[[i]] <- p
  }

  cowplot::plot_grid(plotlist=plotlist, ncol = min(ncol, length(plotlist)))
  
}


plotGeneExpressionDotplot <- function(
  so, 
  gene_vec, 
  group.by
) {
  p <- Seurat::DotPlot(so, 
    features = gene_vec %>% unique(), 
    group.by = group.by
  ) + 
  # scale_colour_gradient2(low="blue", mid="white", high="red") + 
  scale_color_distiller(palette = "Spectral") + 
  labs(x = NULL, y = NULL) + 
  coord_flip() + 
  # scale_y_discrete(limits=c("Mesenchyme", "Endothelium", "Epithelium", "Macrophage", "Melanocyte", "Smooth muscle", "Preputial gland")) +
  RotatedAxis() + 
  # ggtitle("Known Markers") + 
  theme(
    legend.position = "right", 
    plot.title = element_text(hjust = 0.5, face = "bold"), 
    plot.margin = unit(c(1,1,1,1), "cm")
  )

  return(p)
}


plotGeneExpressionCorplot <- function(
  so, 
  gene1, 
  gene2
) {
  df <- Seurat::FetchData(so, vars = c(gene1, gene2), layer = "data")
  df2 <- df[df[, gene1] > 0, ]
  df2 <- df2[df2[, gene2] > 0, ]

  p <- ggpubr::ggscatter(df2, x=gene1,y=gene2,
    color="black",shape=21,size=3,#Pointscolor,shapeandsize
    add="reg.line",#Addregressinline
    add.params=list(color="blue",fill="lightgray"),#Customizereg.line
    conf.int=TRUE,#Addconfidenceinterval
    cor.coef=TRUE,#Addcorrelationcoefficient.see?stat_cor
    cor.coeff.args=list(method="spearman",label.sep="\n")
  )
  return(p)
}


plotGeneExpressionCorplot_2 <- function(
  so, 
  gene1, 
  gene2
) {
  p <- Seurat::FeatureScatter(
    so, 
    feature1 = gene1, 
    feature2 = gene2)

  p + scale_color_manual(values = 'blue') + 
    labs(title = str_c('Correlation coefficient (spearman): ', round(cor(p$data[,1],p$data[,2],method = 'spearman'),digits = 5),'\n','p.value: ',round(digits = 5,cor.test(p$data[,1],p$data[,2],method = 'spearman')$p.value))) + 
    theme(
      legend.position = 'none', 
      axis.text = element_text(size = 6), 
      axis.title = element_text(size = 6), 
      plot.title = element_text(size = 7,hjust = 0)
    )

  return(p)
}