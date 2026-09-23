output[["ui_group_of_cells"]] <- renderUI({
	if (is.null(obj[["so_init"]])) {
		out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
	} else {
		out <- fluidRow(column(12, div(strongTitleHTML("Group of Cells")), align = "center"))
		out <- list(
			out, 
			fluidRow(
				column(12, 
					myBox(
						title = "Dimensional Reduction", 
						uiOutput("ui_group_of_cells_dimensional_reduction"), 
						# height = "600px", 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			), 
			hr(), 
			fluidRow(
				column(12, 
					myBox(
						title = "Group Composition by StackedBarPlot", 
						uiOutput("ui_group_composition_by_stackedbarplot"), 
						# height = "600px", 
						collapsible = TRUE, 
						collapsed = FALSE
					)
				)
			)
		)
	}
	
	return(out)
})


# ui_group_of_cells_dimensional_reduction
{
	output[["ui_group_of_cells_dimensional_reduction"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	pickerInput(
		        inputId = "picker_projection_method", 
		        label = "Projection:", 
		        choices = obj[["so"]]@reductions %>% names(),
		        selected = names(obj[["so"]]@reductions)[1]), 
		    	# tags$b(
		    	# 	"Select candidate groups or other groups to display: ", 
		    	# 	style = "font-size: 15px;"
		    	# ), 
		    	prettyRadioButtons(
		    		inputId = "radiobtn_select_candidate_or_other_group_dimensional_reduction", 
		    		label = "Select candidate groups or other groups to display: ", 
            # choices = c("Build-in data", "CSV-file (.csv, .txt)", "RData/rds"), 
            choices = c("Candidate groups", "Other groups"), 
            selected = "Candidate groups", 
            inline = TRUE, 
            status = "primary", 
            fill = TRUE
		    	), 
		    	conditionalPanel(
		    		condition = "input.radiobtn_select_candidate_or_other_group_dimensional_reduction == 'Candidate groups'", 
		    		pickerInput(
			        inputId = "picker_candidate_group_dimensional_reduction", 
			        label = "Select a group to display:", 
			        choices = getCandidateGroupNames(obj[["so"]]),
			        selected = getCandidateGroupNames(obj[["so"]])[1])
		    	), 
		    	conditionalPanel(
		    		condition = "input.radiobtn_select_candidate_or_other_group_dimensional_reduction == 'Other groups'", 
		    		pickerInput(
			        inputId = "picker_other_group_dimensional_reduction", 
			        label = "Select a group to display:", 
			        choices = getOtherGroupNames(obj[["so"]]),
			        selected = getOtherGroupNames(obj[["so"]])[1])
		    	), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_group_of_cells_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_group_of_cells_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
	})


	output[["figure_group_of_cells_dimensional_reduction"]] <- renderPlot({
		shiny::req(obj[["so"]])
		if (input[["radiobtn_select_candidate_or_other_group_dimensional_reduction"]] == "Candidate groups") {
			group_by <- input[["picker_candidate_group_dimensional_reduction"]]
		} else if (input[["radiobtn_select_candidate_or_other_group_dimensional_reduction"]] == "Other groups") {
			group_by <- input[["picker_other_group_dimensional_reduction"]]
		}
		p <- DimPlot(
			obj[["so"]], 
			reduction=input[["picker_projection_method"]], 
			label=TRUE, 
			group.by = group_by) + 
	    scale_color_manual(values = custom_colors_list$discrete)
	  # ply <- plotly::ggplotly(p)
	  return(p)
	})
} # End ui_group_of_cells_dimensional_reduction



# ui_group_composition_by_stackedbarplot
{
	output[["ui_group_composition_by_stackedbarplot"]] <- renderUI({
		out <- fluidPage(
		  title = NULL,
		  sidebarLayout(
		    # Sidebar with a slider input
		    sidebarPanel(
		    	pickerInput(
		        inputId = "picker_group1", 
		        label = "Select the first group name:", 
		        choices = getCellGroupNames(obj[["so"]]),
		        selected = getCellGroupNames(obj[["so"]])[1]
		      ), 
		    	pickerInput(
		        inputId = "picker_group2", 
		        label = "Select the second group name:", 
		        choices = getCellGroupNames(obj[["so"]]),
		        selected = tail(getCellGroupNames(obj[["so"]]), 1)
		      ), 
		      width = 3
		    ),

		    # Show a plot of the generated distribution
		    mainPanel(
		      plotOutput("figure_group_of_cells_group_composition") %>% shinycssloaders::withSpinner(type = 6), 
		      # plotly::plotlyOutput("figure_group_of_cells_group_composition") %>% shinycssloaders::withSpinner(type = 6), 
		      width = 9
		    )
		  )
		)
		return(out)
	})


	output[["figure_group_of_cells_group_composition"]] <- renderPlot({
		shiny::req(
			obj[["so"]], 
			input[["picker_group1"]], 
			input[["picker_group2"]]
		)

		so <- obj[["so"]]
		g1 <- input[["picker_group1"]]
		g2 <- input[["picker_group2"]]

		if (identical(g1, g2)) {
			removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      "The two groups cannot be the same.", 
		      size="m", 
		      easyClose=FALSE, 
		      fade=TRUE, 
		      footer=modalButton("OK")
		    )
		  )
		  return(ggplot())
		}
		g2_colors <- custom_colors_list$discrete[1:length(unique(so@meta.data[, g2]))]
		par(mar = c(1, 1, 1, 1))
		p <- plot.stack.bar(
      so = so, 
      x = g1, 
      group_name = g2, 
      new_group_name_in_legend = "CellType", 
      group_colors = g2_colors, 
      y_numeric_type = "percentage", # "percentage" or "number"
      y_axis_label_name = "Percentage [%]", 
      legend.position = "right", 
      x_axis_angle = 45, 
      x_axis_hjust = 1, 
      x_axis_vjust = 1
    )
    return(p)
	})


} # End ui_group_composition_by_stackedbarplot