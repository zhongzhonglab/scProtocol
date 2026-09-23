# run_AUCell_score <- function(
#   so, 
#   assay = "RNA", 
#   slot = "counts", 
#   geneset, 
#   geneset_name = "geneset", 
#   plot_groupby, 
#   plot_palette) {
  
#   ######### AUCell ########
#   {
#     Seurat::DefaultAssay(object = so) <- assay
#     exprMatrix <- Seurat::GetAssayData(object = so, slot = slot, layer = slot)

#     # Run AUCell
#     cells_AUC <- AUCell::AUCell_run(exprMatrix, geneset)

#     #generate new Seurat object with AUC scores as features, replace "_" in gene set names by "." because Seurat does not allow "_" in feature name
#     # AUC_mtx <- getAUC(cells_AUC)

#     AUCell_auc <- as.numeric(AUCell::getAUC(cells_AUC))

#     #添加至metadata中
#     so@meta.data[, glue::glue("AUCell_{geneset_name}")] <- AUCell_auc
#   }

#   ###### Plot ######
#   {
#     plotData <- so@meta.data
#     num_of_attribute_value <- plotData[, plot_groupby] %>% unique() %>% length()
#     # palette <- custom_colors_list$discrete[1:num_of_attribute_value]
#     if (num_of_attribute_value == 2) {
#       plot_palette <- "npg"
#       p <- ggpubr::ggboxplot(
#         plotData, 
#         x = plot_groupby, 
#         y = glue::glue("AUCell_{geneset_name}"), 
#         fill = plot_groupby, 
#         palette = plot_palette, 
#         size = 0.5
#       )

#       stat.test <- ggpubr::compare_means(
#         as.formula(glue::glue("`{glue::glue('AUCell_{geneset_name}')}` ~ `{plot_groupby}`")), 
#         data = plotData, 
#         method = "wilcox.test"
#       )
#       stat.test <- stat.test %>% mutate(y.position = 1*max(plotData[, glue::glue("AUCell_{geneset_name}")]))
#       # 自定义p value格式
#       stat.test$label <- ifelse(
#         stat.test$p < 0.0001, 
#         paste0("p = ", format(stat.test$p, scientific = TRUE, digits = 2)), 
#         paste0("p = ", format(stat.test$p, digits = 3))
#       )

#       p <- p + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE)
#     } else {
#       plot_palette <- plot_palette[1:num_of_attribute_value]
#       p <- ggpubr::ggboxplot(
#         plotData, 
#         x = plot_groupby, 
#         y = glue::glue("AUCell_{geneset_name}"), 
#         fill = plot_groupby, 
#         palette = plot_palette, 
#         size = 0.5, 
#         outlier.shape = NA
#       ) + 
#       labs(x = NULL, y = "AUCell Score", title = geneset_name) + 
#       theme(
#         plot.margin = unit(c(1,1,1,1), "cm"), 
#         axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 10), 
#         legend.position = "none"
#       )
#     }
#   }

#   return(list(seuratObj = so, plot = p))
# }


run_AUCell_score <- function(
  so, 
  assay = "RNA", 
  slot = "counts", 
  geneset, 
  geneset_name = "geneset"
) {
  
  new_name <- glue::glue("AUCell_{geneset_name}")

  if (is.na(match(new_name, colnames(so@meta.data))) == TRUE) {
    Seurat::DefaultAssay(object = so) <- assay
    exprMatrix <- Seurat::GetAssayData(object = so, slot = slot, layer = slot)

    # Run AUCell
    cells_AUC <- AUCell::AUCell_run(exprMatrix, geneset)

    #generate new Seurat object with AUC scores as features, replace "_" in gene set names by "." because Seurat does not allow "_" in feature name
    # AUC_mtx <- getAUC(cells_AUC)

    AUCell_auc <- as.numeric(AUCell::getAUC(cells_AUC))

    #添加至metadata中
    so@meta.data[, new_name] <- AUCell_auc
  }
  
  return(so)
}


run_AddModuleScore <- function(
  so, 
  geneset, 
  geneset_name = "geneset", 
  assay = "RNA"
) {

  modify_column_name <- function(df, old_name, new_name) {
    new_name <- as.character(new_name)
    colnames(df)[match(old_name, colnames(df))] <- new_name
    return(df)
  }
  new_name <- glue::glue("AddModuleScore_{geneset_name}")

  if (is.na(match(new_name, colnames(so@meta.data))) == TRUE) {
    so <- Seurat::AddModuleScore(
      object = so,
      features = list(geneset), 
      assay = assay, 
      ctrl = 5,
      name = glue::glue("AddModuleScore_{geneset_name}")
    )

    so@meta.data <- modify_column_name(
      so@meta.data, 
      old_name = glue::glue("AddModuleScore_{geneset_name}1"), 
      new_name = new_name
    )
  }
  
  # ## 删除可能存在的原有new_name
  # if (is.na(match(new_name, colnames(so@meta.data))) == FALSE) {
  #   so@meta.data[, match(new_name, colnames(so@meta.data))] <- NULL
  # }

  return(so)
}




plot_geneset_score <- function(
  so, 
  geneset_score_column, 
  geneset_name = "geneset", 
  group.by, 
  plot_palette
) {

  plotData <- so@meta.data
  num_of_attribute_value <- plotData[, group.by] %>% unique() %>% length()
  # palette <- custom_colors_list$discrete[1:num_of_attribute_value]
  if (num_of_attribute_value == 2) {
    plot_palette <- "npg"
    p <- ggpubr::ggboxplot(
      plotData, 
      x = group.by, 
      y = geneset_score_column, 
      fill = group.by, 
      palette = plot_palette, 
      size = 0.5
    )

    stat.test <- ggpubr::compare_means(
      as.formula(glue::glue("`{geneset_score_column}` ~ `{group.by}`")), 
      data = plotData, 
      method = "wilcox.test"
    )
    stat.test <- stat.test %>% mutate(y.position = 1*max(plotData[, geneset_score_column]))
    # 自定义p value格式
    stat.test$label <- ifelse(
      stat.test$p < 0.0001, 
      paste0("p = ", format(stat.test$p, scientific = TRUE, digits = 2)), 
      paste0("p = ", format(stat.test$p, digits = 3))
    )

    p <- p + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE)
  } else {
    plot_palette <- plot_palette[1:num_of_attribute_value]
    p <- ggpubr::ggboxplot(
      plotData, 
      x = group.by, 
      y = geneset_score_column, 
      fill = group.by, 
      palette = plot_palette, 
      size = 0.5, 
      outlier.shape = NA
    ) + 
    labs(x = NULL, y = "AUCell Score", title = geneset_name) + 
    theme(
      plot.margin = unit(c(1,1,1,1), "cm"), 
      axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 10), 
      legend.position = "none"
    )
  }
  
  return(p)
}




# geneset <- c("SOX9", "COL2A1", "COL11A1", "MIA", "ACAN", "CTSK")
# groupby <- "celltype_harmony_predicted_markers"
# plotData <- so@meta.data
# num_of_attribute_value <- plotData[, groupby] %>% unique() %>% length()
# palette <- custom_colors_list$discrete[1:num_of_attribute_value]

# p <- ggpubr::ggboxplot(
#   plotData, 
#   groupby, 
#   "AUCell_geneset", 
#   fill = groupby, 
#   palette = plot_palette, 
#   size = 0.5, 
#   outlier.shape = NA
# ) + 
# labs(x = NULL, y = "AUCell Score") + 
# theme(
# 	plot.margin = unit(c(1,1,1,1), "cm"), 
# 	axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 10), 
# 	legend.position = "none"
# )
# p