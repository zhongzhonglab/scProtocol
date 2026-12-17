############################## Gene Expression ##############################
{
	output[["ui_gene_expression_sidebar"]] <- renderUI({
		out <- tagList(
			selectInput(
        inputId = "picker_gene_expression_gene_name", 
        label = "Select gene(s):", 
        choices = NULL, 
        multiple = TRUE
      ), 
    	radioButtons(
        inputId = "radiobutton_gene_expression_plot_type", 
        label = "Select visualization type:", 
        choices = c("Gene ViolinPlot", "Gene FeaturePlot"), 
        inline = FALSE
      ), 
      hr(), 
      checkboxInput("checkbox_gene_expression_download_figure", "Download figure", FALSE), 
      conditionalPanel(
        condition = "input.checkbox_gene_expression_download_figure == true", 
        tagList(
          sliderInput(
            inputId = "gene_expression_width",
            label = "width:",
            min = 1,
            max = 40,
            value = 8), 
          sliderInput(
            inputId = "gene_expression_height",
            label = "height:",
            min = 1,
            max = 40,
            value = 6), 
          selectizeInput(
            inputId = "gene_expression_dpi", 
            label = "dpi: ", 
            choices = c(150, 300, 600),
            selected = 300), 
          radioButtons(
            inputId = "radiobutton_gene_expression_file_format", 
            label = "Select the download file format:", 
            choices = c(".pdf", ".png", ".svg"), 
            inline = TRUE), 
          bs4Dash::tooltip(
            actionButton(
              "btn_download_gene_expression", 
              "Download", 
              icon=icon("download"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            title = "Download figure.", 
            placement = "right"
          )
        )
      )
		)

		return(out)
	})
	outputOptions(output, "ui_gene_expression_sidebar", suspendWhenHidden = FALSE)

	output[["ui_gene_expression"]] <- renderUI({
		shiny::req(
			length(cell_attributes_gene_violinplot()) > 0
		)

		# print(cell_attributes_gene_violinplot())
		# print(length(cell_attributes_gene_violinplot()))

		# if (isolate(length(cell_attributes_gene_violinplot()) == 0)) {return(NULL)}

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("Gene Expression"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings of Plots", 
				    	width = card_sidebar_width, 
				      tagList(
			          conditionalPanel(
			          	condition = "input.radiobutton_gene_expression_plot_type == 'Gene ViolinPlot'", 
			          	tagList(
			          		selectInput(
	                    inputId = "picker_gene_expression_violinplot_attribute", 
	                    label = "Group by:", 
	                    choices = NULL, 
	                    multiple = FALSE
	                  )
			          	)
			          ), 
			          conditionalPanel(
			          	condition = "input.radiobutton_gene_expression_plot_type == 'Gene FeaturePlot'", 
			          	tagList(
			          		selectInput(
		                  inputId = "picker_reduction_method_gene_featureplot", 
		                  label = "Reduction:", 
		                  choices = NULL, 
		                  # selected = find_umap_tsne_name(names(obj[["so_filter"]]@reductions)), 
		                  multiple=FALSE, 
		                  width = "100%"
		                ), 
		                br(), 
		                selectizeInput(
					            inputId = "picker_gene_featureplot_ncol", 
					            label = "Number of columns in the plot grid", 
					            choices = 1:5, 
					            selected = 1, 
					            multiple = FALSE
					          )
			          	)
			          )
							), 
				      position = "right", 
				      open = TRUE, 
				      border = TRUE
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_gene_expression_plot_type == 'Gene FeaturePlot'", 
				    	plotOutput("plot_gene_featureplot") %>% shinycssloaders::withSpinner(type = 6)
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_gene_expression_plot_type == 'Gene ViolinPlot'", 
				    	plotOutput("plot_gene_violinplot") %>% shinycssloaders::withSpinner(type = 6)
				    )
				  )
				)
			)
		)

		return(out)
	})
	outputOptions(output, "ui_gene_expression", suspendWhenHidden = FALSE)
  

  
	




  


  # observe({
  # 	print(head(obj[["genes"]]))
	#   shiny::req(obj[["genes"]])

	#   updateSelectizeInput(
	#     session,
	#     inputId = "picker_gene_expression_gene_name",
	#     choices = obj[["genes"]],
	#     server = TRUE
	#   )
	  
	# })


  # Calculate the responsive expression of the gene names.
  gene_names_show_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      return(rownames(obj[["so_filter"]]) %>% sort())
    }
  })

  observeEvent(gene_names_show_choices(), {
  	choices <- gene_names_show_choices()

  	# If no reduction is available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectizeInput(
	    	session, 
	    	inputId = "picker_gene_expression_gene_name",
	      choices = character(0), 
	      selected = "")
	    return()
	  }

  	# Update drop-down box
	  updateSelectizeInput(
	  	session, 
	  	inputId = "picker_gene_expression_gene_name",
	    choices = choices, 
	    selected = NULL, 
	    server = TRUE)
  })






	# Calculate the responsive expression of the reduction option.
  reduction_gene_featureplot_show_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      return(names(obj[["so_filter"]]@reductions))
    }
  })

  observeEvent(reduction_gene_featureplot_show_choices(), {
  	choices <- reduction_gene_featureplot_show_choices()

  	# If no reduction is available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectInput(
	    	session, 
	    	"picker_reduction_method_gene_featureplot",
	      choices = character(0), 
	      selected = "")
	    return()
	  }

  	# Update drop-down box
  	selected <- find_umap_tsne_name(choices)
  	if (length(selected) == 0) {selected <- choices[1]}
	  updateSelectInput(
	  	session, 
	  	"picker_reduction_method_gene_featureplot",
	    choices = choices, 
	    selected = selected)
  })


  # Calculate the responsive expression of the attribute option
	cell_attributes_gene_violinplot <- reactive({
	  if (is.null(obj[["so_filter"]])) {
	    return(character(0))
	  } else {
	    # print(colnames(obj[["so_filter"]]@meta.data))
	    return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
	  }

	})


	observeEvent(c(cell_attributes_gene_violinplot()), {
	  choices <- cell_attributes_gene_violinplot()
	  
	  if (length(choices) == 0) {
	    updateSelectInput(
	      session, 
	      "picker_gene_expression_violinplot_attribute",
	      choices = character(0), 
	      selected = "")
	    
	    
	    return()
	  }
	  
	  selected_attr <- choices[1]
	  
	  # 更新 attribute 下拉框
	  updateSelectInput(
	    session, 
	    "picker_gene_expression_violinplot_attribute",
	    choices = choices, 
	    selected = selected_attr)
	  
	}, priority = 0)


  output[["plot_gene_violinplot"]] <- renderPlot({
    shiny::req(
      obj[["so_filter"]], 
      input[["picker_gene_expression_gene_name"]], 
      input[["picker_gene_expression_violinplot_attribute"]]
    )

    so_filter <- obj[["so_filter"]]
    gene_vec <- input[["picker_gene_expression_gene_name"]]
    Seurat::Idents(so_filter) <- input[["picker_gene_expression_violinplot_attribute"]]
    Seurat::Idents(so_filter) <- factor(Seurat::Idents(so_filter), levels = levels(Seurat::Idents(so_filter)) %>% gtools::mixedsort())
    group_values <- levels(Seurat::Idents(so_filter))

    # plot
    p <- StackedVlnPlot(
      obj = so_filter, 
      features = gene_vec, 
      cols = SCP::palette_scp(unname(group_values), palette = "Paired", type = "discrete"), 
      plot.margin = unit(c(1,1,1,1), "cm")
    )

    obj[["plot_object_gene_expression_violinplot"]] <- p
    return(p)
  })


  output[["plot_gene_featureplot"]] <- renderPlot({
    shiny::req(
      obj[["so_filter"]], 
      input[["picker_gene_expression_gene_name"]], 
      input[["picker_reduction_method_gene_featureplot"]], 
      input[["picker_gene_featureplot_ncol"]]
    )

    so_filter <- obj[["so_filter"]]
    gene_vec <- input[["picker_gene_expression_gene_name"]]

    reduction <- input[["picker_reduction_method_gene_featureplot"]]
    if (tolower(reduction) == "pca") {
    	x_label <- "PC_1"; y_label <- "PC_2"
    } else if (tolower(reduction) == "tsne") {
    	x_label <- "tSNE_1"; y_label <- "tSNE_2"
    } else if (tolower(reduction) == "umap") {
    	x_label <- "UMAP_1"; y_label <- "UMAP_2"
    } else if (tolower(reduction) == "harmony") {
    	x_label <- "Harmony_1"; y_label <- "Harmony_2"
    } else {
    	x_label <- "Dim_1"; y_label <- "Dim_2"
    }

    # plot
    plotlist <- list()
		for (i in 1:length(gene_vec)) {
		  g <- gene_vec[i]
		  p_i <- Seurat::FeaturePlot(
		    so_filter, 
		    features = g, 
		    reduction = reduction, 
		    order = TRUE) + 
		    scale_colour_gradientn(colours = RColorBrewer::brewer.pal(n = 9, name = "Reds")) + 
		    SeuratExtend::theme_umap_arrows(x_label = x_label, y_label = y_label)
		  plotlist[[i]] <- p_i
		}
		p <- cowplot::plot_grid(plotlist=plotlist, ncol=input[["picker_gene_featureplot_ncol"]] %>% as.numeric())

    obj[["plot_object_gene_expression_featureplot"]] <- p
    return(p)
  })


	observeEvent(input[["btn_download_gene_expression"]], {
		if (input[["radiobutton_gene_expression_plot_type"]] == "Gene ViolinPlot") {
			p <- obj[["plot_object_gene_expression_violinplot"]]
			file_name <- "gene_expression_violinplot"
		} else if (input[["radiobutton_gene_expression_plot_type"]] == "Gene FeaturePlot") {
			p <- obj[["plot_object_gene_expression_featureplot"]]
			file_name <- "gene_expression_featureplot"
		}

	  file_format <- input[["radiobutton_gene_expression_file_format"]]

	  if (file_format == ".pdf") {
	    device <- cairo_pdf
	  } else {
	    device <- NULL
	  }

	  # 创建文件
	  file_name <- paste0(file_name, file_format)
	  file_path <- file.path(figure_dir, file_name)
	  
	  # 生成PDF
	  # pdf(pdf_file)
	  ggsave(
	    file_path,
	    p,
	    height = input[["gene_expression_height"]],
	    width = input[["gene_expression_width"]], 
	    dpi = input[["gene_expression_dpi"]] %>% as.numeric(), 
	    device = device
	  )
	  # dev.off()
	  
	  # 将临时目录添加为静态资源路径
	  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
	  resource_path <- "temp_figure"
	  addResourcePath(resource_path, dirname(file_path))
	  
	  # Build an accessible URL
	  pdf_url <- paste0(resource_path, "/", file_name)

	  # Open the file in a new tab using JavaScript.
	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
	})
}