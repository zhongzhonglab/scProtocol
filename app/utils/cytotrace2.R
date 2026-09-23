

my_loadData_fromSeurat <- function (object, slot_type)
{
  data <- Seurat::GetAssayData(
    object = object,
    assay = "RNA", 
    layer = slot_type)
  if (class(data) %in% c("RenameDims", "IterableMatrix")) {
    data <- as(data, "dgCMatrix")
  }
  data <- as.data.frame(data)
  return(data)
}
assignInNamespace("loadData_fromSeurat", my_loadData_fromSeurat, ns = "CytoTRACE2")

# 2. 修改包环境中的绑定
pkg <- "CytoTRACE2"
env_name <- paste0("package:", pkg)
if (env_name %in% search()) {
  pkg_env <- as.environment(env_name)
  if (bindingIsLocked("loadData_fromSeurat", pkg_env)) {
    unlockBinding("loadData_fromSeurat", pkg_env)
  }
  assign("loadData_fromSeurat", my_loadData_fromSeurat, envir = pkg_env)
}


so <- qs2::qs_read("huangjl/data/so_filter_microtia.qs2")
Seurat::Idents(so) <- "celltype"
so_chon <- subset(x = so, idents = c("Chond", "CSPC"), invert=FALSE)
so_chon <- SeuratObject::JoinLayers(so_chon)
cytotrace2_result <- CytoTRACE2::cytotrace2(
  so_chon, 
  is_seurat = TRUE, 
  slot_type = "counts", 
  species = 'human', 
  ncores = 4, 
  seed = 2025)

my_CytoTRACE2_plotData <- function(
  cytotrace2_result, 
  reduction, 
  annotation = NULL, 
  expression_data = NULL,
  is_seurat = FALSE) {

    if (class(cytotrace2_result) == "Seurat" & !is_seurat) {
        stop("The input is a Seurat object. Please make sure to set is_seurat = TRUE.")
    }

    if (!is_seurat & is.null(expression_data)) {
        message("Please provide the expression data.\nIf using a Seurat object, set is_seurat = TRUE.")
    }

    message("Preparing input for visualization.")

    if (is_seurat) {
      prediction <- data.frame(CytoTRACE2_Score = cytotrace2_result@meta.data$CytoTRACE2_Score,
        CytoTRACE2_Potency = cytotrace2_result@meta.data$CytoTRACE2_Potency,
        CytoTRACE2_Relative = cytotrace2_result@meta.data$CytoTRACE2_Relative,
        preKNN_CytoTRACE2_Potency = cytotrace2_result@meta.data$preKNN_CytoTRACE2_Potency,
        preKNN_CytoTRACE2_Score = cytotrace2_result@meta.data$preKNN_CytoTRACE2_Score)
      rownames(prediction) <- colnames(cytotrace2_result)
    } else {
      prediction <- copy(cytotrace2_result)
    }

    if (!is.null(annotation)) {
        names(annotation)[1] <- "Phenotype_CT2"
        annotation <- merge(prediction, annotation, by = "row.names",
            all.x = TRUE)
        rownames(annotation) <- annotation$Row.names
        annotation$Row.names <- NULL
        seurat <- AddMetaData(object = seurat, metadata = annotation["Phenotype_CT2"])
    } else {
        message("Annotation file not provided.")
    }

    message("Creating plots.")

    suppressMessages({
        suppressWarnings({
            plot_list <- list()
            labels <- c("Differentiated", "Unipotent", "Oligopotent",
                "Multipotent", "Pluripotent", "Totipotent")
            colors <- c("#9E0142", "#F46D43", "#FEE08B", "#E6F598",
                "#66C2A5", "#5E4FA2")
            x_limits <- range(seurat@reductions$umap@cell.embeddings[,
                1], na.rm = TRUE)
            y_limits <- range(seurat@reductions$umap@cell.embeddings[,
                2], na.rm = TRUE)
            seurat@meta.data[["CytoTRACE2_Score_clipped"]] <- 5.5 -
                6 * seurat@meta.data[["CytoTRACE2_Score"]]
            seurat@meta.data[["CytoTRACE2_Score_clipped"]] <- -pmax(pmin(seurat@meta.data[["CytoTRACE2_Score_clipped"]],
                5), 0)
            potency_score_umap <- FeaturePlot(seurat, "CytoTRACE2_Score_clipped", reduction = reduction) +
                scale_colour_gradientn(colours = rev(colors),
                  na.value = "transparent", labels = c(labels),
                  limits = c(-5, 0), name = "Potency score \n",
                  guide = guide_colorbar(frame.colour = "black",
                    ticks.colour = "black")) + xlab("UMAP1") +
                ylab("UMAP2") + ggtitle("CytoTRACE 2") + theme(legend.text = element_text(size = 10),
                legend.title = element_text(size = 12), axis.text = element_text(size = 12),
                axis.title = element_text(size = 12), plot.title = element_text(size = 12,
                  face = "bold", hjust = 0.5, margin = margin(b = 20)),
                aspect.ratio = 1) + coord_cartesian(xlim = x_limits,
                ylim = y_limits)
            plot_list <- c(plot_list, setNames(list(potency_score_umap),
                "CytoTRACE2_UMAP"))
            potency_category_umap <- DimPlot(seurat, reduction = reduction,
                group.by = "CytoTRACE2_Potency", label = FALSE) +
                scale_color_manual(values = colors, name = "Potency category",
                  breaks = rev(labels)) + xlab("UMAP1") + ylab("UMAP2") +
                ggtitle("CytoTRACE 2") + theme(legend.text = element_text(size = 10),
                legend.title = element_text(size = 12), axis.text = element_text(size = 12),
                axis.title = element_text(size = 12), plot.title = element_text(size = 12,
                  face = "bold", hjust = 0.5, margin = margin(b = 20)),
                aspect.ratio = 1) + coord_cartesian(xlim = x_limits,
                ylim = y_limits)
            plot_list <- c(plot_list, setNames(list(potency_category_umap),
                "CytoTRACE2_Potency_UMAP"))
            rel_order_umap <- FeaturePlot(seurat, "CytoTRACE2_Relative", reduction = reduction) +
                scale_colour_gradientn(colours = c("#000004FF",
                  "#3B0F70FF", "#8C2981FF", "#DE4968FF", "#FE9F6DFF",
                  "#FCFDBFFF"), na.value = "transparent", limits = c(0,
                  1), breaks = seq(0, 1, by = 0.2), labels = c("0.0 (More diff.)",
                  "0.2", "0.4", "0.6", "0.8", "1.0 (Less diff.)"),
                  name = "Relative\norder \n", guide = guide_colorbar(frame.colour = "black",
                    ticks.colour = "black")) + xlab("UMAP1") +
                ylab("UMAP2") + ggtitle("CytoTRACE 2") + theme(legend.text = element_text(size = 10),
                legend.title = element_text(size = 12), axis.text = element_text(size = 12),
                axis.title = element_text(size = 12), plot.title = element_text(size = 12,
                  face = "bold", hjust = 0.5, margin = margin(b = 20)),
                aspect.ratio = 1) + coord_cartesian(xlim = x_limits,
                ylim = y_limits)
            plot_list <- c(plot_list, setNames(list(rel_order_umap),
                "CytoTRACE2_Relative_UMAP"))
            if (!is.null(annotation)) {
                phenotype_umap <- DimPlot(seurat, reduction = reduction,
                  group.by = "Phenotype_CT2") + xlab("UMAP1") +
                  ylab("UMAP2") + ggtitle("Phenotypes") + theme(legend.text = element_text(size = 8),
                  legend.title = element_text(size = 12), axis.text = element_text(size = 10),
                  axis.title = element_text(size = 10), plot.title = element_text(size = 12,
                    face = "bold", hjust = 0.5, margin = margin(b = 20)),
                  aspect.ratio = 1) + coord_cartesian(xlim = x_limits,
                  ylim = y_limits)
                plot_list <- c(plot_list, setNames(list(phenotype_umap),
                  "Phenotype_UMAP"))
                mtd <- seurat@meta.data[c("Phenotype_CT2", "CytoTRACE2_Score")]
                medians <- mtd %>% group_by(Phenotype_CT2) %>%
                  dplyr::summarise(CytoTRACE2_median_per_pheno = median(CytoTRACE2_Score,
                    na.rm = TRUE)) %>% dplyr::arrange(dplyr::desc(CytoTRACE2_median_per_pheno))
                mtd <- mtd %>% inner_join(medians, by = "Phenotype_CT2")
                mtd$Phenotype_CT2 <- factor(mtd$Phenotype_CT2,
                  levels = medians$Phenotype_CT2)
                potencyBoxplot_byPheno <- ggplot(mtd[!is.na(mtd$Phenotype_CT2),
                  ], aes(x = Phenotype_CT2, y = CytoTRACE2_Score)) +
                  geom_boxplot(aes(fill = CytoTRACE2_median_per_pheno),
                    width = 0.8, alpha = 0.5, outlier.shape = NA) +
                  geom_jitter(aes(fill = CytoTRACE2_median_per_pheno),
                    width = 0.05, height = 0, alpha = 0.5, shape = 21,
                    stroke = 0.1, size = 1) + theme_classic() +
                  scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                    limits = c(0, 1), sec.axis = sec_axis(trans = ~.,
                      breaks = seq(0, 1, by = 1/12), labels = c("",
                        "Differentiated", "", "Unipotent", "",
                        "Oligopotent", "", "Multipotent", "",
                        "Pluripotent", "", "Totipotent", ""))) +
                  scale_fill_gradientn(colors = rev(colors),
                    breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1), limits = c(0,
                      1), labels = labels) + scale_color_gradientn(colors = rev(colors),
                  breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1), limits = c(0,
                    1), labels = labels) + scale_x_discrete(labels = function(x) str_wrap(x,
                  width = 10)) + labs(x = "Phenotype", y = "Potency score") +
                  ggtitle("Developmental potential by phenotype") +
                  theme(legend.position = "None", axis.text = element_text(size = 8),
                    axis.text.x = element_text(angle = 90, vjust = 0.5),
                    axis.title = element_text(size = 12), legend.text = element_text(size = 12),
                    plot.title = element_text(size = 12, face = "bold",
                      hjust = 0.5, margin = margin(b = 20)),
                    axis.ticks.y.right = element_line(color = c("black",
                      NA, "black", NA, "black", NA, "black",
                      NA, "black", NA, "black", NA, "black")),
                    aspect.ratio = 0.8, axis.ticks.length.y.right = unit(0.3,
                      "cm"))
                plot_list <- c(plot_list, setNames(list(potencyBoxplot_byPheno),
                  "CytoTRACE2_Boxplot_byPheno"))
            }
        })
    })

    message("Done. You can access any plot directly from the returned list by '$' operator (i.e. plots$CytoTRACE2_Potency_UMAP).")

    return(plot_list)
}
