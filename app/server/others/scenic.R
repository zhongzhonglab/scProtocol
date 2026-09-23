output[["ui_scenic"]] <- renderUI({
	if (is.null(obj[["so"]])) {
		out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
	} else {
		out <- fluidRow(
			column(12, div(strongTitleHTML("Visualize SCENIC Results")), align = "center"), 
			hr(), 
			hr(), 
			column(12, uiOutput("ui_scenic_input")), 
			column(12, uiOutput("ui_scenic_results"))
		)
	}
	
	return(out)
})


output[["ui_scenic_input"]] <- renderUI({
	fluidRow(
		column(12, 
			myBox(
        title = "Import SCENIC Result", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = FALSE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
        	column(10, 
        		fileInput(
	            "fileinput_scenic_result_loom_file", 
	            label = "Upload SCENIC result file (.loom): ", 
	            multiple = TRUE, 
	            width = "100%", 
	            accept = c(".loom")
	          )
        	), 
        	column(2, 
        		actionButton(
							"btn_reset_scenic_result", 
							"Reset"
						),
						align = "center"
        	)
        )
      )
		)
	)
})


observeEvent(input[["fileinput_scenic_result_loom_file"]], {
	obj[["fileinput_scenic_result_loom_file"]] <- input[["fileinput_scenic_result_loom_file"]]
})


observe({
  shiny::req(obj[["fileinput_scenic_result_loom_file"]])
  fdata <- obj[["fileinput_scenic_result_loom_file"]]

  ext <- tools::file_ext(fdata$datapath)
  obj$imported_data_or_file_name <- fdata$name
  # shiny::validate(need(ext == "csv", "Please upload a csv file!"))
  # req(!obj$clearDataFile)

  if (ext %in% c("loom"))
  {
  	showModal(
      modalDialog(
        title="Message", 
        "Loading SCENIC results file...", 
        size="m", 
        easyClose=FALSE, 
        fade=TRUE, 
        footer=NULL
      )
    )

		scenicLoomPath <- fdata$datapath
  	loom <- SCopeLoomR::open_loom(scenicLoomPath)
    # Read information from loom file:
    exprMat <- get_dgem(loom)  # row is gene, column is cell
    obj[["scenic_exprMat"]] <- exprMat

    # if (ncol(exprMat) != ncol(obj[["so"]])) {
    if (all(colnames(exprMat) %in% colnames(obj[["so"]])) == FALSE) {
    	removeModal()
	  	showModal(
	      modalDialog(
	          title="Error", 
	          "Loom file and Seurat object have different cell names!", 
	          size="m", 
	          easyClose=FALSE, 
	          fade=TRUE, 
	          footer=modalButton("OK")
	      )
	    )
	    shinyjs::reset("fileinput_scenic_result_loom_file")
	    obj[["fileinput_scenic_result_loom_file"]] <- NULL
    } else {
	    # exprMat_log <- log2(exprMat+1) # Better if it is logged/normalized
	    regulons_incidMat <- SCopeLoomR::get_regulons(loom, column.attr.name="Regulons")
	    regulons <- SCENIC::regulonsToGeneLists(regulons_incidMat)
	    regulonAUC_obj <- SCopeLoomR::get_regulons_AUC(loom, column.attr.name='RegulonsAUC')
	    obj[["regulonAUC"]] <- regulonAUC_obj

	    so_scenic <- obj[["so"]][, colnames(exprMat)]
	    so_scenic <- SeuratExtend::ImportPyscenicLoom(
		    scenicLoomPath, 
		    seu = so_scenic)

	    # #### Clustering / dimensionality reduction on the regulon activity
			# Add embedding (AUC score) to seurat object.
			# 创建一个 Seurat Reduction 对象
			# reduction_name <- "regulon_auc"
			# tf_auc <- so_scenic@misc$SCENIC$RegulonsAUC
			# tf_auc_2 <- as.matrix(tf_auc)
			# colnames(tf_auc_2) <- paste0("RegulonAUC", 1:ncol(tf_auc_2))
			# custom_reduction <- CreateDimReducObject(
			#   embeddings = tf_auc_2, 
			#   key = reduction_name, 
			#   assay = DefaultAssay(so_scenic)
			# )
			# # 将其添加到 Seurat 对象的 reductions 槽中
			# so_scenic@reductions[[reduction_name]] <- custom_reduction
			# # 降维
			# so_scenic <- Seurat::RunUMAP(
      #   so_scenic,
      #   reduction.name = 'umap_regulon_auc',
      #   reduction = reduction_name,
      #   dims = 1:ncol(tf_auc_2),
      #   n.components = 2
      # )

			obj[["so_scenic"]] <- so_scenic

	    # regulonAucThresholds <- get_regulon_thresholds(loom)
	    close_loom(loom)

	    removeModal()
	    showModal(
	      modalDialog(
	          title="Message", 
	          "Loom file is loaded!", 
	          size="m", 
	          easyClose=FALSE, 
	          fade=TRUE, 
	          footer=modalButton("OK")
	      )
	    )
	  }
        
  } else {
  	removeModal()
  	showModal(
      modalDialog(
          title="Error", 
          "Please upload a loom file!", 
          size="m", 
          easyClose=FALSE, 
          fade=TRUE, 
          footer=modalButton("OK")
      )
    )
    shinyjs::reset("fileinput_scenic_result_loom_file")
    obj[["fileinput_scenic_result_loom_file"]] <- NULL
  }

  # removeModal()

})


observeEvent(input[["btn_reset_scenic_result"]], {
	obj[["so_scenic"]] <- NULL
	obj[["regulonAUC"]] <- NULL
	shinyjs::reset("fileinput_scenic_result_loom_file")
	obj[["fileinput_scenic_result_loom_file"]] <- NULL
})


output[["ui_scenic_results"]] <- renderUI({
	shiny::req(obj[["so_scenic"]])

	out <- list(
		# fluidRow(
		# 	column(12, 
		# 		myBox(
		# 			title = "AUC Score Matrix", 
		# 			closable = FALSE, 
		# 		  status = "purple", 
		# 		  solidHeader = TRUE, 
		# 		  width = 12, 
		# 		  collapsible = TRUE, 
		# 		  collapsed = FALSE, 
		# 		  sidebar = NULL, 
		# 		  content = reactableOutput("dt_scenic_auc_matrix") %>% shinycssloaders::withSpinner(type = 6)
		# 		)
		# 	)
		# ), 
		# hr(), 
		fluidRow(
			column(12, 
				myBox(
					title = "Heatmap of Regulons AUCell Score", 
					closable = FALSE, 
				  status = "purple", 
				  solidHeader = TRUE, 
				  width = 12, 
					collapsible = TRUE, 
					collapsed = FALSE, 
					sidebar = NULL, 
					content = uiOutput("ui_scenic_box_heatmap")
				)
			)
		), 
	  hr(), 
	  fluidRow(
	  	column(12, 
				myBox(
					title = "FeaturePlot of Regulons AUCell Score", 
					closable = FALSE, 
				  status = "purple", 
				  solidHeader = TRUE, 
				  width = 12, 
					collapsible = TRUE, 
					collapsed = FALSE, 
					sidebar = NULL, 
					content = uiOutput("ui_scenic_box_dimensional_reduction")
				)
			)
	  )
	  # hr(), 
	  # fluidRow(
	  # 	column(12, 
		# 		myBox(
		# 			title = "Heatmap of TF-Target Relation in a Group", 
		# 			closable = FALSE, 
		# 		  status = "purple", 
		# 		  solidHeader = TRUE, 
		# 		  width = 12, 
		# 			collapsible = TRUE, 
		# 			collapsed = FALSE, 
		# 			sidebar = NULL, 
		# 			content = uiOutput("ui_scenic_box_tf_target_relation")
		# 		)
		# 	)
	  # )
	)
	return(out)
})


### dt_scenic_auc_matrix
{
	output[["dt_scenic_auc_matrix"]] <- renderReactable({
		shiny::req(obj[["regulonAUC"]])
		rea <- reactable(as.data.frame(AUCell::getAUC(obj[["regulonAUC"]])), 
      resizable = TRUE, 
      wrap = FALSE, 
      bordered = TRUE, 
      showSortable = TRUE, 
      filterable = FALSE, 
      searchable = TRUE, 
      showPageSizeOptions = TRUE, 
      pageSizeOptions = seq(5, 25, 10), 
      defaultPageSize = 15, 
      paginationType = "jump", 
      pagination = TRUE, 
      highlight = TRUE

    )
    return(rea)
	})
} # End dt_scenic_auc_matrix






### ui_scenic_box_heatmap
{
	output[["ui_scenic_box_heatmap"]] <- renderUI({
		shiny::req(obj[["so_scenic"]])
		picker_attributes <- get_attributes_picker_content(obj[["so_scenic"]], CANDIDATE_GROUP_NAME)
		out <- fluidRow(
			column(12, 
				column(4, 
					selectInput(
            inputId = "picker_scenic_heatmap_attribute", 
            label = "Select an attribute of cells:", 
            choices = picker_attributes,
            selected = picker_attributes[[1]][1]
          )
				), 
				column(4, 
					selectInput(
            inputId = "picker_scenic_heatmap_attribute_value", 
            label = "Select values of attribute to show:", 
            choices = NULL,
            selected = NULL, 
            multiple = TRUE
          )
				), 
				column(4, 
					selectInput(
            inputId = "picker_scenic_heatmap_n", 
            label = "Top n regulons for each cluster:", 
            choices = c(3:15, Inf),
            selected = 3
          )
				)
			), 
			column(12, 
				plotOutput(outputId="figure_scenic_heatmap") %>% shinycssloaders::withSpinner(type = 6)
			), 
			column(1, 
	      shinyWidgets::dropdown(
	        tagList(
	          sliderInput(
	            inputId = "scenic_heatmap_width",
	            label = "width:",
	            min = 1,
	            max = 40,
	            value = 8), 
	          sliderInput(
	            inputId = "scenic_heatmap_height",
	            label = "height:",
	            min = 1,
	            max = 40,
	            value = 6), 
	          sliderInput(
	            inputId = "scenic_heatmap_font_size",
	            label = "font size:",
	            min = 1,
	            max = 40,
	            value = 12), 
	          radioButtons(
	            "radiobutton_heatmap_file_format", 
	            label = "Select the download file format:", 
	            choices = c(".pdf", ".png", ".svg"), 
	            inline = TRUE), 
	          bs4Dash::tooltip(
	            actionButton("btn_download_scenic_heatmap", "Download", icon=icon("download")), 
	            title = "Download figure", 
	            placement = "right"
	          )
	        ), 
	        size = "xs", 
	        width = "300px", 
	        icon = shiny::icon("download", class = "opt"), 
	        up = TRUE
	      )
	    )
		)

		return(out)
	})


	observeEvent(input[["picker_scenic_heatmap_attribute"]], {
    groupby <- input[["picker_scenic_heatmap_attribute"]]
    updateSelectInput(
      session = session, 
      inputId = "picker_scenic_heatmap_attribute_value",
      # choices = NULL, 
      choices = unique(obj[["so_scenic"]]@meta.data[, groupby]) %>% gtools::mixedsort(), 
      selected = unique(obj[["so_scenic"]]@meta.data[, groupby]) %>% gtools::mixedsort()
    )
  })


	output[["figure_scenic_heatmap"]] <- renderPlot({
		shiny::req(
			obj[["so_scenic"]], 
			input[["picker_scenic_heatmap_attribute_value"]]
		)

		groupby <- input[["picker_scenic_heatmap_attribute"]]
		selected_clusters <- input[["picker_scenic_heatmap_attribute_value"]]
		n <- input[["picker_scenic_heatmap_n"]] %>% as.numeric() # Top n rows for each cluster
		so_scenic <- obj[["so_scenic"]]
		font_size <- input[["scenic_heatmap_font_size"]] %>% as.numeric()

		tf_auc <- so_scenic@misc$SCENIC$RegulonsAUC
		## Identifying Top Activated Mouse Hypospadias TFs in groups
		tf_zscore <- SeuratExtend::CalcStats(
		  tf_auc, 
		  method = "zscore", 
		  f = so_scenic@meta.data[rownames(tf_auc), groupby], 
		  p.threshold = 0.05, 
		  order = "p", 
		  n = n, 
		  t = TRUE)

		p <- SeuratExtend::Heatmap(as.data.frame(t(tf_zscore))[selected_clusters, ], lab_fill = "zscore") + 
		  theme(
		  	plot.margin = unit(c(1,1,1,1), "cm"), 
		  	axis.text.x = element_text(size = font_size), 
		  	axis.text.y = element_text(size = font_size)
		  )
		obj[["figure_scenic_heatmap"]] <- p
		return(p)
	})


	observeEvent(input[["btn_download_scenic_heatmap"]], {
    p <- obj[["figure_scenic_heatmap"]]
    file_name <- "scenic_heatmap"
    file_format <- input[["radiobutton_heatmap_file_format"]]

    # 创建文件
    pdf_name <- paste0(file_name, file_format)
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    # 生成PDF
    # pdf(pdf_file)
    ggsave(
      pdf_path,
      p,
      height = input[["scenic_heatmap_height"]],
      width = input[["scenic_heatmap_width"]], 
      dpi = 600
    )
    # dev.off()
    
    # 将临时目录添加为静态资源路径
    # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
    resource_path <- "temp_figure"
    addResourcePath(resource_path, dirname(pdf_path))
    
    # 构建可访问的URL
    pdf_url <- paste0(resource_path, "/", pdf_name)

    # 使用JavaScript在新标签页打开文件
    shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
  })

}


# ui_scenic_box_dimensional_reduction
{
	output[["ui_scenic_box_dimensional_reduction"]] <- renderUI({
		shiny::req(
			obj[["so_scenic"]], 
			obj[["regulonAUC"]]
		)

		picker_attributes <- get_attributes_picker_content(obj[["so_scenic"]], CANDIDATE_GROUP_NAME)

		reduction_names <- obj[["so_scenic"]]@reductions %>% names()

		out <- fluidRow(
			column(12, 
				column(4, 
					selectInput(
            inputId = "picker_scenic_dr_projection_method", 
            label = "Projection:", 
            choices = reduction_names,
            selected = find_umap_tsne_name(reduction_names)
          )
				), 
				column(4, 
					selectInput(
            inputId = "picker_scenic_dr_attribute", 
            label = "Select an attribute of cells:", 
            choices = picker_attributes,
            selected = picker_attributes[[1]][1]
          )
				), 
				column(4, 
					virtualSelectInput(
		    		inputId = "picker_scenic_dr_regulon", 
		    		label = "Select a regulon to display:", 
		    		choices = rownames(AUCell::getAUC(obj[["regulonAUC"]])) %>% sort(), 
		    		showValueAsTags = TRUE, 
		    		search = TRUE, 
		    		multiple = FALSE, 
		    		selected = NULL
		    	)
				)
			), 
			column(12, 
				column(4, 
					tagList(
						plotOutput("figure_scenic_dr_cell") %>% shinycssloaders::withSpinner(type = 6), 
						br(), 
						column(1, 
				      shinyWidgets::dropdown(
				        tagList(
				          sliderInput(
				            inputId = "scenic_dr_cell_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "scenic_dr_cell_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          bs4Dash::tooltip(
				            actionButton("btn_download_scenic_dr_cell", "Download", icon=icon("download")), 
				            title = "Download figure", 
				            placement = "right"
				          )
				        ), 
				        size = "xs", 
				        width = "300px", 
				        icon = shiny::icon("download", class = "opt"), 
				        up = TRUE
				      )
				    )
					)
					
				), 
				column(8, 
					tagList(
						plotOutput("figure_scenic_dr_regulon") %>% shinycssloaders::withSpinner(type = 6), 
						br(), 
						column(1, 
				      shinyWidgets::dropdown(
				        tagList(
				          sliderInput(
				            inputId = "scenic_dr_regulon_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "scenic_dr_regulon_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          bs4Dash::tooltip(
				            actionButton("btn_download_scenic_dr_regulon", "Download", icon=icon("download")), 
				            title = "Download figure", 
				            placement = "right"
				          )
				        ), 
				        size = "xs", 
				        width = "300px", 
				        icon = shiny::icon("download", class = "opt"), 
				        up = TRUE
				      )
				    )
					)
				)
			)
		)

		out <- list(out, 
			br(), 
			br(), 
			br(), 
			br(), 
			fluidRow(
				column(12, 
					visNetwork::visNetworkOutput("plot_scenic_regulon", height = "600px")
				)
			), 
			fluidRow(
				column(12, 
					wellPanel(htmlOutput("text_tf_target_list"))
				)
			)
		)

		return(out)
	})


	output[["figure_scenic_dr_cell"]] <- renderPlot({
		shiny::req(
			obj[["so_scenic"]], 
			input[["picker_scenic_dr_attribute"]]
		)

		so_scenic <- obj[["so_scenic"]]

    p <- myCellDimPlot(
      so = obj[["so_scenic"]], 
      group = input[["picker_scenic_dr_attribute"]], 
      reduction = input[["picker_scenic_dr_projection_method"]], 
      group_colors = NULL
    )
    obj[["figure_scenic_dr_cell"]] <- p
    return(p)
	})

	output[["figure_scenic_dr_regulon"]] <- renderPlot({
		shiny::req(
			obj[["so_scenic"]], 
			input[["picker_scenic_dr_regulon"]]
		)

		so_scenic <- obj[["so_scenic"]]
		regulonToPlot <- input[["picker_scenic_dr_regulon"]]
		
    p1 <- SeuratExtend::DimPlot2(
      so_scenic,
      features = c(stringr::str_replace_all(regulonToPlot, "\\(.\\)", "")), 
      reduction = input[["picker_scenic_dr_projection_method"]], 
      cols = "BuGn",
      theme = theme_umap_arrows()
    )

    Seurat::DefaultAssay(so_scenic) <- "TF"
    p2 <- SeuratExtend::DimPlot2(
      so_scenic,
      features = regulonToPlot, 
      reduction = input[["picker_scenic_dr_projection_method"]], 
      cols = "OrRd",
      theme = theme_umap_arrows()
    )
    Seurat::DefaultAssay(so_scenic) <- "TF"

    p <- p1 + p2 + plot_layout(ncol = 2)
    obj[["figure_scenic_dr_regulon"]] <- p
    return(p)
	})


	observeEvent(input[["btn_download_scenic_dr_cell"]], {
    p <- obj[["figure_scenic_dr_cell"]]
    file_name <- "scenic_CellDimPlot"

    # 创建文件
    pdf_name <- paste0(file_name, ".pdf")
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    # 生成PDF
    # pdf(pdf_file)
    ggsave(
      pdf_path,
      p,
      height = input[["scenic_dr_cell_height"]],
      width = input[["scenic_dr_cell_width"]], 
      dpi = 600
    )
    # dev.off()
    
    # 将临时目录添加为静态资源路径
    # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
    resource_path <- "temp_figure"
    addResourcePath(resource_path, dirname(pdf_path))
    
    # 构建可访问的URL
    pdf_url <- paste0(resource_path, "/", pdf_name)

    # 使用JavaScript在新标签页打开文件
    shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
  })

  
  observeEvent(input[["btn_download_scenic_dr_regulon"]], {
    p <- obj[["figure_scenic_dr_regulon"]]
    file_name <- "scenic_regulon_FeaturePlot"

    # 创建文件
    pdf_name <- paste0(file_name, ".pdf")
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    # 生成PDF
    # pdf(pdf_file)
    ggsave(
      pdf_path,
      p,
      height = input[["scenic_dr_regulon_height"]],
      width = input[["scenic_dr_regulon_width"]], 
      dpi = 600
    )
    # dev.off()
    
    # 将临时目录添加为静态资源路径
    # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
    resource_path <- "temp_figure"
    addResourcePath(resource_path, dirname(pdf_path))
    
    # 构建可访问的URL
    pdf_url <- paste0(resource_path, "/", pdf_name)

    # 使用JavaScript在新标签页打开文件
    shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
  })

	
} # End ui_scenic_box_dimensional_reduction


output[["text_tf_target_list"]] <- renderText({
	shiny::req(
		obj[["so_scenic"]], 
		input[["picker_scenic_dr_regulon"]]
	)

	tf_gene_list <- obj[["so_scenic"]]@misc$SCENIC$Regulons
	tf <- stringr::str_replace_all(input[["picker_scenic_dr_regulon"]], "\\(.\\)", "")
	target_genes <- tf_gene_list[[input[["picker_scenic_dr_regulon"]]]] %>% sort()

	# print(tf)
	# print(target_genes)

	txt <- glue::glue(
		"Target genes (predicted by SCENIC) of <i><strong>{tf}</strong></i>: {paste0('<i>', target_genes, '</i>', collapse = ', ')}"
	)

	return(txt)
})


output[["plot_scenic_regulon"]] <- visNetwork::renderVisNetwork({
	shiny::req(
		obj[["so_scenic"]], 
		obj[["scenic_exprMat"]], 
		input[["picker_scenic_dr_regulon"]]
	)

	exprMat <- obj[["scenic_exprMat"]]
	tf_gene_list <- obj[["so_scenic"]]@misc$SCENIC$Regulons
	TF <- stringr::str_replace_all(input[["picker_scenic_dr_regulon"]], "\\(.\\)", "")
	targets <- tf_gene_list[[input[["picker_scenic_dr_regulon"]]]] %>% sort()
	targets <- setdiff(targets, TF)

	# 节点数据
	# nodes_id <- seq(1, length(c(TF, targets)))
	nodes_id <- c(TF, targets)
	nodes <- data.frame(
	  id = nodes_id,
	  label = nodes_id,
	  color = "#68945c", # 庭芜绿
	  shape = "dot",
	  size = 10,
	  title = nodes_id,
	  stringsAsFactors = FALSE
	)
	nodes[, "color"][match(TF, nodes[, "id"])] <- "#e5a84b" # 黄河琉璃

	# 边数据（TF 指向所有 targets）
	edges <- data.frame(
	  from = rep(TF, length(targets)),
	  to = targets,
	  # color = sample(c("red", "blue"), size = length(targets), replace = TRUE),
	  stringsAsFactors = FALSE
	)
	color_vec <- c()
	correlation_vec <- c()
	for (i in 1:length(targets)) {
	  tar <- targets[i]
	  cor <- cor(exprMat[TF, ], exprMat[tar, ], method = "spearman")
	  correlation_vec <- c(correlation_vec, cor)
	  if (cor > 0) {
	    color_vec <- c(color_vec, "#d23918") # 洛神珠
	  } else if (cor < 0) {
	    color_vec <- c(color_vec, "#5aa4ae") # 天水碧
	  } else {
	    color_vec <- c(color_vec, "#dfe0d9") # 二木鱼
	  }
	}
	edges <- edges %>% dplyr::mutate(color = color_vec, correlation = correlation_vec, title = paste0("Correlation (spearman): ", round(correlation_vec, 3)))

	# print(nodes)
	# print(edges)

	# 星形布局
	g <- igraph::graph_from_data_frame(edges, vertices = nodes, directed = TRUE)
	center_id <- which(igraph::V(g)$name == TF)[1]
	layout_coords <- igraph::layout_as_star(g, center = center_id) * 400
	nodes$x <- layout_coords[, 1]
	nodes$y <- layout_coords[, 2]

	visNetwork::visNetwork(nodes, edges, 
		main = glue::glue('{input[["picker_scenic_dr_regulon"]]} Regulon'), 
		footer = glue::glue('The number of target genes: {length(targets)}')) %>% 
	  visNetwork::visNodes(
	  	fixed = TRUE, 
	  	font = list(size = 8, vadjust = 0)
	  ) %>% 
	  visNetwork::visEdges(
	  	arrows = list(to = list(enabled = TRUE, scaleFactor = 0.5)),  # 调整箭头大小
      smooth = FALSE
	  ) %>% 
	  visNetwork::visInteraction(
	  	hover = TRUE, 
	  	tooltipDelay = 300
	  ) %>% 
	  visNetwork::visLegend(
	  	enabled = TRUE,
      position = "right",
      main = "Edge color",
      addNodes = NULL
      # addEdges = data.frame(
      #   label = c("red", "blue", "gray"),
      #   color = c("red", "blue", "gray"),
      #   arrows = "to"
      # )
	  ) %>%
    visNetwork::visPhysics(enabled = FALSE) %>%
    visNetwork::visOptions(
      highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
      nodesIdSelection = TRUE
    )
})



















# # ui_scenic_box_tf_target_relation
# {
# 	output[["ui_scenic_box_tf_target_relation"]] <- renderUI({
# 		shiny::req(
# 			obj[["so_scenic"]], 
# 			obj[["regulonAUC"]]
# 		)

# 		out <- fluidPage(
# 		  title = NULL,
# 		  sidebarLayout(
# 		    sidebarPanel(
# 		    	pickerInput(
# 		        inputId = "picker_scenic_group_name_tf_target_relation", 
# 		        label = "Select a variable of group:", 
# 		        choices = getCellGroupNames(obj[["so_scenic"]]),
# 			      selected = NULL), 
# 		    	pickerInput(
# 		        inputId = "picker_scenic_group_values_tf_target_relation", 
# 		        label = "Select a group value to display:", 
# 		        choices = NULL, 
# 		        multiple = FALSE, 
# 		        options = list(`actions-box` = FALSE, `live-search` = FALSE)), 
# 		    	virtualSelectInput(
# 		    		inputId = "picker_scenic_regulon_to_display_tf_target_relation", 
# 		    		label = "Select a regulon to display:", 
# 		    		choices = rownames(AUCell::getAUC(obj[["regulonAUC"]])) %>% sort(), 
# 		    		showValueAsTags = TRUE, 
# 		    		search = TRUE, 
# 		    		multiple = FALSE, 
# 		    		selected = NULL
# 		    	), 
# 		    	sliderInput(
# 		    		inputId = "slider_figure_size", 
# 		    		label = "Plot Size:", 
# 		    		min = 200, 
# 		    		max = 1000, 
# 		    		value = 400
# 		    	), 
# 		    	# pickerInput(
# 			    #     inputId = "picker_scenic_regulon_to_display_dimensional_reduction", 
# 			    #     label = "Select a regulon to display:", 
# 			    #     choices = rownames(obj[["regulonAUC"]]), 
# 			    #     multiple = FALSE, 
# 			    #     options = list(`actions-box` = FALSE, `live-search` = TRUE)
# 			    # ), 
# 		      width = 3
# 		    ),

# 		    # Show a plot of the generated distribution
# 		    mainPanel(
# 		    	fluidRow(
# 		    		plotOutput("figure_scenic_heatmap_tf_target_relation") %>% shinycssloaders::withSpinner(type = 6), 
# 			      # plotly::plotlyOutput("figure_gene_expression_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6), 
# 			      br(), 
# 			      htmlOutput("text_tf_target_list")
# 		    	), 
# 		      width = 9
# 		    )
# 		  )
# 		)
# 		return(out)
# 	})


# 	observeEvent(input[["picker_scenic_group_name_tf_target_relation"]], {
# 		# shiny::req(obj[["so"]])
# 		group_name <- input[["picker_scenic_group_name_tf_target_relation"]]
# 		updatePickerInput(
#       session = session, 
#       inputId = "picker_scenic_group_values_tf_target_relation",
#       choices = unique(obj[["so_scenic"]]@meta.data[, group_name]),
#       # multiple = TRUE, 
# 			options = list(`actions-box` = FALSE, `live-search` = FALSE, `max-options` = 30)
#     )
# 	})


# 	output[["figure_scenic_heatmap_tf_target_relation"]] <- renderPlot({
# 		shiny::req(
# 			obj[["so_scenic"]], 
# 			input[["picker_scenic_regulon_to_display_tf_target_relation"]], 
# 			input[["picker_scenic_group_name_tf_target_relation"]], 
# 			input[["picker_scenic_group_values_tf_target_relation"]]
# 		)

# 		so_scenic <- obj[["so_scenic"]]
# 		regulon_name <- input[["picker_scenic_regulon_to_display_tf_target_relation"]]
# 		group_name <- input[["picker_scenic_group_name_tf_target_relation"]]
# 		group_value <- input[["picker_scenic_group_values_tf_target_relation"]]
# 		tf <- stringr::str_replace_all(regulon_name, "\\(.\\)", "")
# 		tf_gene_list <- so_scenic@misc$SCENIC$Regulons

# 		Idents(so_scenic) <- group_name
# 		tf_target_data <- FetchData(
# 			object=subset(x=so_scenic, idents=group_value, invert=FALSE), 
# 			vars=c(tf, tf_gene_list[[regulon_name]]))


# 		# 方法1：Pearson相关系数（默认）
# 		cor_pearson <- cor(tf_target_data, method="pearson")

# 		# # 方法2：Spearman秩相关（非参数）
# 		# cor_spearman <- cor(tf_target_data, method="spearman")

# 		# # 方法3：互信息（需安装minet包）
# 		# # install.packages("minet")
# 		# library(minet)
# 		# mi_matrix <- build.mim(tf_target_data, estimator="spearman")

# 		# # 方法4：偏相关系数（控制其他基因影响）
# 		# # install.packages("ppcor")
# 		# library(ppcor)
# 		# pcor_result <- pcor(tf_target_data)$estimate

# 		# 可视化热图
# 		# pdf(paste0("G:/工作/广州妇儿/Projects/CNCC_gini_genes/heatmap.pdf"), width = 12, height = 8)
# 		set.seed(2025)
# 		p <- ComplexHeatmap::Heatmap(
# 		  cor_pearson, 
# 		  col = circlize::colorRamp2(c(-1, 0, 1), c("green", "white", "red")), 
# 		  name = "PCC", 
# 		  row_dend_reorder = TRUE, 
# 	    column_names_rot = 45, 
# 		  # rect_gp = gpar(col = "white", lwd = 2),
# 		  show_row_names = FALSE)

# 		return(p)
# 	}, res = 120)


# 	# output[["text_tf_target_list"]] <- renderText({
# 	# 	shiny::req(
# 	# 		obj[["so_scenic"]], 
# 	# 		input[["picker_scenic_regulon_to_display_tf_target_relation"]]
# 	# 	)

# 	# 	tf_gene_list <- obj[["so_scenic"]]@misc$SCENIC$Regulons
# 	# 	tf <- stringr::str_replace_all(input[["picker_scenic_regulon_to_display_tf_target_relation"]], "\\(.\\)", "")
# 	# 	target_genes <- tf_gene_list[[input[["picker_scenic_regulon_to_display_tf_target_relation"]]]] %>% sort()

# 	# 	print(tf)
# 	# 	print(target_genes)

# 	# 	txt <- glue::glue(
# 	# 		"Target genes (predicted by SCENIC) of <i><strong>{tf}</strong></i>: {paste0('<i>', target_genes, '</i>', collapse = ', ')}"
# 	# 	)
# 	# })


# } # End ui_scenic_box_tf_target_relation
















# ### ui_scenic_box_heatmap
# {
# 	output[["ui_scenic_box_heatmap"]] <- renderUI({
# 		shiny::req(obj[["regulonAUC"]])
# 		out <- fluidPage(
# 			sidebarLayout(
# 		    # Sidebar with a slider input
# 		    sidebarPanel(
# 		    	pickerInput(
# 		        inputId = "picker_scenic_box_heatmap_group_to_display", 
# 		        label = "Select group to display:", 
# 		        choices = getCellGroupNames(obj[["so"]]),
# 		        selected = NULL), 
# 		      width = 3
# 		    ),

# 		    # Show a plot of the generated distribution
# 		    mainPanel(
# 		      tabsetPanel(
# 						tabPanel(
# 						  "tab1", 
# 						  column(12, 
# 						   	plotOutput(outputId="figure_scenic_heatmap_1") %>% shinycssloaders::withSpinner(type = 6)
# 						  )
						        
# 						),
# 						tabPanel(
# 							"tab2", 
# 						  plotOutput(outputId="figure_scenic_heatmap_2") %>% shinycssloaders::withSpinner(type = 6)
# 						)
# 					), 
# 		      width = 9
# 		    )
# 		  )
# 		)

		
# 	})


# 	output[["figure_scenic_heatmap_1"]] <- renderPlot({
# 		shiny::req(obj[["regulonAUC"]])

# 		# Split the cells by cluster:
#     cellsPerCluster <- split(rownames(obj[["so"]]@meta.data), obj[["so"]]@meta.data[, input[["picker_scenic_box_heatmap_group_to_display"]]])

#     regulonAUC <- obj[["regulonAUC"]]
#     regulonAUC <- regulonAUC[SCENIC::onlyNonDuplicatedExtended(rownames(regulonAUC)),]
#     # Calculate average expression:
#     regulonActivity_byCellType <- sapply(cellsPerCluster,
#                                          function(cells) rowMeans(AUCell::getAUC(regulonAUC)[, cells]))
#     # Scale expression:
#     regulonActivity_byCellType_Scaled <- t(scale(t(regulonActivity_byCellType), center = T, scale=T))

#     set.seed(2025)
#     p <- ComplexHeatmap::Heatmap(
# 	    regulonActivity_byCellType_Scaled, 
# 	    name="Regulon activity",
# 	    # row_names_gp=grid::gpar(fontsize=6), # row font size
# 	    row_dend_reorder = TRUE, 
# 	    show_row_names = FALSE, 
# 	    column_names_rot = 45, 
# 	    row_km = length(cellsPerCluster), 
# 	    border = TRUE)
#     return(p)
# 	})


# 	output[["figure_scenic_heatmap_2"]] <- renderPlot({
# 		shiny::req(
# 			obj[["regulonAUC"]], 
# 			obj[["so_scenic"]]
# 		)

# 		# Split the cells by cluster:
#     cellsPerCluster <- split(rownames(obj[["so"]]@meta.data), obj[["so"]]@meta.data[, input[["picker_scenic_box_heatmap_group_to_display"]]])

#     regulonAUC <- obj[["regulonAUC"]]
#     regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)),]
#     # Calculate average expression:
#     regulonActivity_byCellType <- sapply(cellsPerCluster,
#                                          function(cells) rowMeans(AUCell::getAUC(regulonAUC)[, cells]))
#     # Scale expression:
#     regulonActivity_byCellType_Scaled <- t(scale(t(regulonActivity_byCellType), center = T, scale=T))
	  
#     tf_auc <- obj[["so_scenic"]]@misc$SCENIC$RegulonsAUC

#     ## Identifying Top Activated Mouse Hypospadias TFs in groups
#     tf_zscore <- SeuratExtend::CalcStats(
#       tf_auc, 
#       method = "zscore", 
#       f = obj[["so_scenic"]]@meta.data[, input[["picker_scenic_box_heatmap_group_to_display"]]], 
#       p.threshold = 0.05, 
#       order = "p", 
#       n = Inf, 
#       t = TRUE)

#     human_hypospadias_tfs <- config$geneset_settings[["Human Hypospadias TFs"]]
#     mouse_hypospadias_tfs <- capitalize_first(human_hypospadias_tfs)

#     ## 以下是hypospadias regulons可视化 ##
#     mouse_hypospadias_activated_regulons_vec <- c()
#     for (tf in mouse_hypospadias_tfs) {
#       # print(tf)
#       tmp <- rownames(tf_zscore)[grep(tf, rownames(tf_zscore))]
#       # print(tmp)
#       cat("\n\n")

#       if (length(tmp) > 0) {
#         mouse_hypospadias_activated_regulons_vec <- c(mouse_hypospadias_activated_regulons_vec, tmp)
#       }
#     }
#     mouse_hypospadias_activated_regulons_vec_sorted <- c()
#     for (i in 1:nrow(tf_zscore)) {
#       if (rownames(tf_zscore)[i] %in% mouse_hypospadias_activated_regulons_vec) {
#         mouse_hypospadias_activated_regulons_vec_sorted <- c(
#           mouse_hypospadias_activated_regulons_vec_sorted, 
#           rownames(tf_zscore)[i]
#         )
#       }
#     }

#     set.seed(2025)
#     p <- ComplexHeatmap::Heatmap(
#       regulonActivity_byCellType_Scaled[c(mouse_hypospadias_activated_regulons_vec_sorted), ],
#       name="Regulon activity",
#       # row_names_gp=grid::gpar(fontsize=6), # row font size
#       # row_dend_reorder = TRUE,
#       show_row_names = TRUE,
#       column_names_rot = 45)
#     return(p)
# 	})

# } # End ui_scenic_box_heatmap