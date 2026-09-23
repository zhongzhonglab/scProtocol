output[["ui_gene_expression"]] <- renderUI({
	if (is.null(obj[["so_init"]])) {
		out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
	} else {
		out <- fluidRow(column(12, div(strongTitleHTML("Gene Expression")), align = "center"))
		out <- list(
			out, 
			fluidRow(
				column(12, 
					myBox(
						title = "Dimensional Reduction", 
						uiOutput("ui_gene_expression_dimensional_reduction"), 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			), 
			hr(), 
			fluidRow(
				column(12, 
					myBox(
						title = "Gene Expression in Groups by DotPlot", 
						uiOutput("ui_gene_expression_in_groups_by_dotplot"), 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			), 
			hr(), 
			fluidRow(
				column(12, 
					myBox(
						title = "Compare Gene Expression in Groups by ViolinPlot", 
						uiOutput("ui_compare_gene_expression_in_groups_by_violinplot"), 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			), 
			hr(), 
			fluidRow(
				column(12, 
					myBox(
						title = "Visualize Differential Expression Genes between Two Groups by VolcanoPlot", 
						uiOutput("ui_volcanoplot"), 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			), 
			hr(), 
			fluidRow(
				column(12, 
					myBox(
						title = "LinePlot", 
						uiOutput("ui_gene_expression_lineplot"), 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			)
		)
	}
	
	return(out)
})


# ui_gene_expression_dimensional_reduction
{
	output[["ui_gene_expression_dimensional_reduction"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    sidebarPanel(
		    	pickerInput(
		        inputId = "picker_projection_method_gene_expression", 
		        label = "Projection:", 
		        choices = obj[["so"]]@reductions %>% names(),
		        selected = names(obj[["so"]]@reductions)[1]
		      ), 
		      virtualSelectInput(
		    		inputId = "picker_gene_to_display_dimensional_reduction", 
		    		label = "Select genes (max to 3) to display:", 
		    		choices = rownames(obj[["so"]]) %>% sort(), 
		    		showValueAsTags = TRUE, 
		    		search = TRUE, 
		    		multiple = TRUE
		    	), 
		    	# pickerInput(
		      #   inputId = "picker_gene_to_display_dimensional_reduction", 
		      #   label = "Select genes (max to 3) to display:", 
		      #   choices = rownames(obj[["so"]]), 
		      #   multiple = TRUE, 
		      #   options = list(`actions-box` = TRUE, `live-search` = TRUE, `max-options` = 3)
			    # ), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_gene_expression_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_gene_expression_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
	})

	# observe({
	# 	shiny::req(input[["picker_gene_to_display_dimensional_reduction"]])

	# 	if (length(input[["picker_gene_to_display_dimensional_reduction"]]) > 3) {
	# 		updateVirtualSelect(
	# 			inputId = "picker_gene_to_display_dimensional_reduction", 
	# 			label = "Select genes (max to 3) to display:", 
	# 			choices = rownames(obj[["so"]]) %>% sort(), 
	# 			selected = NULL
	# 		)
	# 	}
	# })

	output[["figure_gene_expression_dimensional_reduction"]] <- renderPlot({
		shiny::req(
			obj[["so"]], 
			input[["picker_gene_to_display_dimensional_reduction"]])

		genes <- input[["picker_gene_to_display_dimensional_reduction"]]
		if (length(genes) > 3) {
			removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      "Exceed the number limit (max to 3). Only the first 3 genes are displayed.", 
		      size="m", 
		      easyClose=FALSE, 
		      fade=TRUE, 
		      footer=modalButton("OK")
		    )
		  )
		  genes <- genes[1:3]
		}

		# print(input[["picker_gene_to_display_dimensional_reduction"]])
		p <- SeuratExtend::FeaturePlot3(
			obj[["so"]], 
			reduction = input[["picker_projection_method_gene_expression"]], 
			feature.1 = genes[1], 
			feature.2 = genes[2], 
			feature.3 = genes[3], 
			pt.size = 1)
	  # ply <- plotly::ggplotly(p)
	  return(p)
	})
} # End ui_gene_expression_dimensional_reduction



# ui_gene_expression_in_groups_by_dotplot
{
	output[["ui_gene_expression_in_groups_by_dotplot"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	pickerInput(
			        inputId = "picker_dotplot_group_name", 
			        label = "Select a group name:", 
			        choices = getCellGroupNames(obj[["so"]]),
			        selected = getCellGroupNames(obj[["so"]])[1]), 
		    	virtualSelectInput(
		    		inputId = "picker_gene_to_display_dotplot", 
		    		label = "Select genes (max to 30) to display:", 
		    		choices = rownames(obj[["so"]]) %>% sort(), 
		    		showValueAsTags = TRUE, 
		    		search = TRUE, 
		    		multiple = TRUE
		    	), 
		    	# pickerInput(
			    #     inputId = "picker_gene_to_display_dotplot", 
			    #     label = "Select genes (max to 30) to display:", 
			    #     choices = rownames(obj[["so"]]), 
			    #     multiple = TRUE, 
			    #     options = list(`actions-box` = TRUE, `live-search` = TRUE, `max-options` = 30)
			    # ), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      # plotOutput("figure_gene_expression_dotplot") %>% shinycssloaders::withSpinner(type = 6), 
		      plotly::plotlyOutput("figure_gene_expression_dotplot") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
		
	})

	output[["figure_gene_expression_dotplot"]] <- plotly::renderPlotly({
		shiny::req(
			obj[["so"]], 
			input[["picker_gene_to_display_dotplot"]], 
			input[["picker_dotplot_group_name"]])

		genes <- input[["picker_gene_to_display_dotplot"]]
		if (length(genes) > 30) {
			removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      "Exceed the number limit (max to 30). Only the first 30 genes are displayed.", 
		      size="m", 
		      easyClose=FALSE, 
		      fade=TRUE, 
		      footer=modalButton("OK")
		    )
		  )
		  genes <- genes[1:30]
		}

		p <- DotPlot(
      obj[["so"]], 
      features = genes, 
      group.by = input[["picker_dotplot_group_name"]]) + 
      scale_color_distiller(palette = "Spectral") + 
      RotatedAxis() +
      labs(x = NULL, y = input[["picker_dotplot_group_name"]]) + 
      theme(
      	legend.position = "bottom"
      )
    ply <- plotly::ggplotly(p)
    return(ply)
	})
} # End ui_gene_expression_in_groups_by_dotplot


# ui_compare_gene_expression_in_groups_by_violinplot
{
	output[["ui_compare_gene_expression_in_groups_by_violinplot"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	virtualSelectInput(
		    		inputId = "picker_gene_to_display_violinplot", 
		    		label = "Select genes (max to 6) to display:", 
		    		choices = rownames(obj[["so"]]) %>% sort(), 
		    		showValueAsTags = TRUE, 
		    		search = TRUE, 
		    		multiple = TRUE
		    	), 
		    	# pickerInput(
		      #   inputId = "picker_gene_to_display_violinplot", 
		      #   label = "Select genes (max to 4) to display:", 
		      #   choices = rownames(obj[["so"]]), 
		      #   multiple = TRUE, 
		      #   options = list(`actions-box` = TRUE, `live-search` = TRUE, `max-options` = 4)
			    # ), 
		    	pickerInput(
		        inputId = "picker_violinplot_group_name", 
		        label = "Select a group name:", 
		        choices = getCellGroupNames(obj[["so"]]),
		        selected = NULL), 
		    	pickerInput(
		        inputId = "picker_violinplot_group_values", 
		        label = "Select group values to display:", 
		        choices = NULL, 
		        multiple = TRUE, 
		        options = list(`actions-box` = FALSE, `live-search` = FALSE, `max-options` = 30)), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_gene_expression_violinplot") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_gene_expression_violinplot") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
		
	})


	observeEvent(input[["picker_violinplot_group_name"]], {
		# shiny::req(obj[["so"]])
		group_name <- input[["picker_violinplot_group_name"]]
		updatePickerInput(
      session = session, 
      inputId = "picker_violinplot_group_values",
      choices = unique(obj[["so"]]@meta.data[, group_name]),
      # multiple = TRUE, 
			options = list(`actions-box` = FALSE, `live-search` = FALSE, `max-options` = 30)
    )
	})


	output[["figure_gene_expression_violinplot"]] <- renderPlot({
		shiny::req(
			obj[["so"]], 
			input[["picker_gene_to_display_violinplot"]], 
			input[["picker_violinplot_group_name"]], 
			length(input[["picker_violinplot_group_values"]]) > 1)

		genes <- input[["picker_gene_to_display_violinplot"]]

		if (length(genes) > 6) {
			removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      "Exceed the number limit (max to 6). Only the first 6 genes are displayed.", 
		      size="m", 
		      easyClose=FALSE, 
		      fade=TRUE, 
		      footer=modalButton("OK")
		    )
		  )
		  genes <- genes[1:6]
		}

		group_by <- isolate(input[["picker_violinplot_group_name"]])
		so <- obj[["so"]]
		Idents(so) <- group_by
		cells <- WhichCells(so, idents = input[["picker_violinplot_group_values"]])
		
		p <- SeuratExtend::VlnPlot2(
      so,  
      features = genes, 
      group.by = group_by, 
      cells = cells, 
      stat.method = "wilcox.test")
    # ply <- plotly::ggplotly(p)
    
    return(p)
	})


} # End ui_compare_gene_expression_in_groups_by_violinplot


# ui_volcanoplot
{
	output[["ui_volcanoplot"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	pickerInput(
			        inputId = "picker_volcanoplot_group_name", 
			        label = "Select a variable for grouping:", 
			        choices = getCellGroupNames(obj[["so"]]),
			        selected = NULL), 
		    	pickerInput(
			        inputId = "picker_volcanoplot_group_values", 
			        label = "Select two group names to display:", 
			        choices = NULL, 
			        multiple = TRUE, 
			        options = list(`actions-box` = FALSE, `live-search` = FALSE, `max-options` = 2)
			    ), 
			    sliderInput(
            inputId = "slider_volcanoplot_logfc_threshold", 
            label = "logFC threshold:", 
            value = 2, 
            min = 0.5, 
            max = 10, 
            step = 0.5
          ), 
          sliderInput(
            inputId = "slider_volcanoplot_pvalue_significance_level", 
            label = "p-value threshold:", 
            value = 0.05, 
            min = 1e-4, 
            max = 0.05, 
            step = 0.0001
          ), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_gene_expression_volcanoplot") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_gene_expression_volcanoplot") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
		
	})


	observeEvent(input[["picker_volcanoplot_group_name"]], {
		# shiny::req(obj[["so"]])
		group_name <- input[["picker_volcanoplot_group_name"]]
		updatePickerInput(
      session = session, 
      inputId = "picker_volcanoplot_group_values",
      choices = unique(obj[["so"]]@meta.data[, group_name]),
      # multiple = TRUE, 
			options = list(`actions-box` = FALSE, `live-search` = FALSE, `max-options` = 2)
    )
	})


	output[["figure_gene_expression_volcanoplot"]] <- renderPlot({
		shiny::req(
			obj[["so"]], 
			input[["picker_volcanoplot_group_name"]], 
			length(input[["picker_volcanoplot_group_values"]]) > 1)

		group_by <- isolate(input[["picker_volcanoplot_group_name"]])
		so <- obj[["so"]]
		Idents(so) <- group_by
		group_values <- input[["picker_volcanoplot_group_values"]]

		p <- SeuratExtend::VolcanoPlot(
			so, 
      ident.1 = group_values[1],
      ident.2 = group_values[2], 
      x.threshold = input[["slider_volcanoplot_logfc_threshold"]], 
      y.threshold = -log10(input[["slider_volcanoplot_pvalue_significance_level"]]))
		# ply <- plotly::ggplotly(p)
    # return(ply)
    return(p)
	})


} # End ui_volcanoplot


# ui_gene_expression_lineplot
{
	output[["ui_gene_expression_lineplot"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	virtualSelectInput(
		    		inputId = "virtual_select_gene_to_display_lineplot", 
		    		label = "Select genes to display:", 
		    		choices = rownames(obj[["so"]]) %>% sort(), 
		    		showValueAsTags = TRUE, 
		    		search = TRUE, 
		    		multiple = TRUE
		    	), 
		    	# pickerInput(
			    #     inputId = "picker_gene_to_display_violinplot", 
			    #     label = "Select genes (max to 4) to display:", 
			    #     choices = rownames(obj[["so"]]), 
			    #     multiple = TRUE, 
			    #     options = list(`actions-box` = TRUE, `live-search` = TRUE, `max-options` = 4)), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_gene_expression_lineplot") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_gene_expression_volcanoplot") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
		
	})


	output[["figure_gene_expression_lineplot"]] <- renderPlot({
		shiny::req(
			obj[["so"]], 
			input[["virtual_select_gene_to_display_lineplot"]]
		)

		so <- obj[["so"]]
		genes <- input[["virtual_select_gene_to_display_lineplot"]]
		if ("Sex" %in% colnames(so@meta.data) && "subcluster" %in% colnames(so@meta.data)) {
			Idents(so) <- "Sex"
			if ("M" %in% unique(Idents(so))) {
				so <- RenameIdents(
					object = so, 
					"M" = "Male", 
					"F" = "Female")
			}
			
			tmp_gm_male <- subset(so, idents = "Male", invert = FALSE)
			tmp_gm_female <- subset(so, idents = "Female", invert = FALSE)
			Idents(tmp_gm_male) <- "subcluster"
			Idents(tmp_gm_female) <- "subcluster"
			Idents(so) <- "subcluster"

			if ("Proximal" %in% unique(Idents(so))) {
				sub_celltype_vec <- c("Proximal", "Dorsal", "Ventral")
			} else if ("General Prepuce" %in% unique(Idents(so))) {
				sub_celltype_vec <- c("General Prepuce", "Subdermal Prepuce")
			}
			
			tmp_male <- tmp_gm_male
			tmp_female <- tmp_gm_female

			resDf_gm <- data.frame(Expression=NULL, gene=NULL, Eday=NULL, Sex=NULL, celltype=NULL)
			for (gene in genes) {
				for (ct in sub_celltype_vec) {
				  # male
				  tmpSo <- subset(x = tmp_male, idents = ct, invert=FALSE)
				  gene_male_df <- data.frame(
				    Expression=tmpSo[gene, ]@assays$RNA@data %>% as.vector(), 
				    gene=gene,
				    Eday=tmpSo@meta.data[, "Eday"], 
				    Sex="Male", 
				    celltype=ct)
				  # female
				  tmpSo <- subset(x = tmp_female, idents = ct, invert=FALSE)
				  gene_female_df <- data.frame(
				    Expression=tmpSo[gene, ]@assays$RNA@data %>% as.vector(), 
				    gene=gene,
				    Eday=tmpSo@meta.data[, "Eday"], 
				    Sex="Female", 
				    celltype=ct)

				  resDf_gm <- rbind(resDf_gm, gene_male_df, gene_female_df)
				}
			}

			# Plot!
			plotData <- resDf_gm %>% 
			group_by(gene, Eday, Sex, celltype) %>% 
			summarise(
			  Mean = mean(Expression),
			  SE = sd(Expression)/sqrt(n())
			)
			plotData$gene <- factor(plotData$gene, levels = genes)
			plotData$celltype <- factor(plotData$celltype, levels = sub_celltype_vec)

			p <- ggplot(
			  plotData, 
			  aes(
			    x = factor(Eday, levels = c("E14.5", "E16.5", "E18.5")), 
			    y = Mean, 
			    color = Sex,
			    group = Sex, 
			    linetype = Sex)) +
			geom_line(linewidth = 1.2) +
			geom_point(size = 3) +
			# geom_errorbar(aes(ymin = Mean-SE, ymax = Mean+SE), width = 0.2) +
			scale_color_manual(values = c("Male" = "#33c9fc", "Female" = "#fe97fd")) +
			scale_linetype_manual(values = c("Female" = "solid", "Male" = "dashed")) + 
			labs(
			  # title = glue::glue("{gene} Expression in {celltype}"),
			  x = NULL,
			  y = NULL,
			  title = "Gene Expression LinePlot", 
			  color = "Sex"
			) +
			# theme_minimal() +
			theme(
			  axis.line = element_line(color = "black", linewidth = 0.5), 
			  plot.title = element_text(hjust = 0.5, face = "bold"),
			  legend.position = "none",
			  panel.grid.major = element_blank(),
			  panel.grid.minor = element_blank()
			) +
			facet_grid(gene ~ celltype)
		} else {
			p <- ggplot()
		}

		return(p)

	})













} # End ui_gene_expression_lineplot