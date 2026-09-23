
# 计算 attribute 选项的响应式表达式
cell_attributes_scenic_show_choices <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
    return(getCellGroupNames(obj[["so_filter"]]))
  }

})

observeEvent(cell_attributes_scenic_show_choices(), {
  choices <- cell_attributes_scenic_show_choices()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_scenic_celltype_attribute",
      choices = character(0), 
      selected = "")
    
    updateSelectizeInput(
      session = session,
      inputId = "picker_scenic_celltype_attribute_values",
      choices = character(0),
      selected = "")
    
    return()
  }
  
  selected_attr <- choices[1]
  
  # 1. 更新 attribute 下拉框
  updateSelectInput(
    session, 
    "picker_scenic_celltype_attribute",
    choices = choices, 
    selected = selected_attr)
  
  # 2. 直接用 selected_attr（而不是读 input）更新 values
  attr_values <- unique(obj[["so_filter"]]@meta.data[, selected_attr]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_scenic_celltype_attribute_values",
    choices = attr_values, 
    selected = attr_values[1]
  )
  
}, priority = 0)

# 单独监听用户手动切换 attribute 的事件
observeEvent(input[["picker_scenic_celltype_attribute"]], {
  shiny::req(obj[["so_filter"]])
  group_name <- input[["picker_scenic_celltype_attribute"]]
  
  choices <- unique(obj[["so_filter"]]@meta.data[, group_name]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_scenic_celltype_attribute_values",
    choices = choices, 
    selected = choices[1]
  )
}, priority = 0)


observeEvent(input[["btn_submit_scenic"]], {
	run_scenic_flag <- FALSE
	if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
		showModal(
	    modalDialog(
	      title="Error", 
	      "Please import your single-cell data.", 
	      size = "m", 
	      easyColse = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
	}

	if (!is.null(obj[["so_filter"]])) {
		if (get_seurat_version(obj[["so_filter"]]) == "V5") {
			layer_vec <- names(obj[["so_filter"]][["RNA"]]@layers)
		} else {
			layer_vec <- methods::slotNames(obj[["so_filter"]][["RNA"]])
		}

		if (any(grepl("data", layer_vec)) == FALSE) { # no data layer
			showModal(
		    modalDialog(
		      title="Error", 
		      "Please run QC and Normalization.", 
		      size = "m", 
		      easyColse = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		} else if (("pca" %in% names(obj[["so_filter"]]@reductions)) == FALSE && ("PCA" %in% names(obj[["so_filter"]]@reductions)) == FALSE) {
			showModal(
		    modalDialog(
		      title="Error", 
		      "Please run dimensional reduction.", 
		      size = "m", 
		      easyColse = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		} else {
			run_scenic_flag <- TRUE
		}
	}

	if (run_scenic_flag) {
		if (rv$scenic_task_status == "running") {
      showModal(
		    modalDialog(
		      title="Error", 
		      glue::glue("An existing task ({rv$scenic_task_type}) is running, please wait until it is finished before submitting a new task."), 
		      size = "m", 
		      easyColse = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
      return()
    }

    showModal(
    	modalDialog(
	      shinyWidgets::progressBar(
	        id = "pb_scenic_submit", 
	        value = 1, 
	        total = 2, 
	        title = "Submitting task...", 
	        display_pct = TRUE
	      ), 
	      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
	      footer = NULL
	    )
    )

		free_cores <- parallelly::freeCores(memory = "5min", fraction = 0.9)
		if (as.numeric(input[["slider_ncores_scenic"]]) > free_cores) {
			showNotification(
				glue::glue("Core allocation warning: Requested parallel workers exceed the number of 
					idle CPU cores detected (#idle CPU cores: {free_cores}). The system will adjust the 
					worker count to the maximum safe idle core count to prevent resource contention. This 
					adjusted value will be used for SCENIC analysis."),
				action = NULL,
				duration = 30,
				closeButton = TRUE,
				id = NULL,
				type = "warning"
			)
		}

		so_filter <- obj[["so_filter"]]
		attribute <- input[["picker_scenic_celltype_attribute"]]
		attribute_values <- input[["picker_scenic_celltype_attribute_values"]]

		so_filter <- so_filter[Seurat::VariableFeatures(so_filter)[1:50], ]

		Seurat::Idents(so_filter) <- attribute
		so_scenic <- subset(so_filter, idents = attribute_values, invert = FALSE)
		so_scenic <- sample_from_seuratobj(
			so_scenic, 
			group.by = attribute, 
			prop = as.numeric(input[["slider_downsample_pct_scenic"]]) / 100)

		# save counts
		if (get_seurat_version(so_scenic) == "V5") {
			so_scenic <- SeuratObject::JoinLayers(so_scenic)
		}
		counts <- SeuratObject::GetAssayData(so_scenic, layer = "counts")
		# else {
		# 	counts <- SeuratObject::GetAssayData(so_scenic, slot = "counts")
		# }
		if (class(counts) %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
			counts <- as(counts, "dgCMatrix")
	    rownames(counts) <- rownames(so_scenic)
	    colnames(counts) <- colnames(so_scenic)
		}
		write.csv(counts, file = "JobManagement/SCENIC/inputs/inputData.csv")
		
		# Build bash command
    bash_script_path <- "utils/SCENIC/run_pySCENIC.sh"
    py_scenic_script_path <- "utils/SCENIC/pySCENIC_argv.py"
    expression_matrix_path <- "JobManagement/SCENIC/inputs/inputData.csv"
    scenic_database_path <- "extdata/SCENIC/"
    species <- obj[["species"]]
    num_workers <- input[["slider_ncores_scenic"]]
    output_dir <- "JobManagement/SCENIC/outputs/"
    log_file <- file.path(output_dir, "log.txt")

    # remove SCENIC result file
    idx <- which(grepl("scenic_result.loom", list.files(output_dir)))
    if (length(idx) > 0) { # file is existed
    	f <- list.files(output_dir, full.names = TRUE)[idx]
    	unlink(f)
    }
    
    # Run bash command
    proc <- processx::process$new(
      command = "bash",
      args = c(
      	bash_script_path, 
      	py_scenic_script_path, 
      	expression_matrix_path, 
      	scenic_database_path, 
      	species, 
      	as.character(num_workers), 
      	output_dir
      ),
      stdout = log_file,
      stderr = log_file,
      cleanup = TRUE
    )
    
    rv$task_type <- "SCENIC"
    rv$scenic_current_process <- proc
    rv$scenic_main_pid <- proc$get_pid()   # main pid
    rv$scenic_all_pids <- get_all_pids_in_tree(rv$scenic_main_pid)
    rv$scenic_main_exit_code <- NULL       # exit code of main pid
    rv$scenic_task_status <- "running"
    rv$scenic_task_start_time <- Sys.time()
    rv$scenic_task_cpu_time <- NA
    rv$scenic_task_memory_rss <- NA
    rv$scenic_task_failed <- FALSE

    shinyWidgets::updateProgressBar(
    	session = session, 
    	id = "pb_scenic_submit", 
    	value = 2, 
    	total = 2, 
    	title = "The task was submitted successfully and is running in the background."
    )

    Sys.sleep(2)
	  shiny::removeModal()

	  obj[["so_scenic"]] <- so_scenic

	}

})



#####################################################
############# Task Status (important!) ##############
#####################################################
auto_invalidate <- reactiveTimer(10000) # 1000ms=1s
observe({
  auto_invalidate()

  
  if (rv$scenic_task_status != "running") return()
  if (is.null(rv$scenic_all_pids)) return()

  system2("ps", args = c("auxf", "--forest"), stdout = TRUE) %>% cat(sep = "\n")
  

  rv$scenic_all_pids <- get_all_pids_in_tree(rv$scenic_all_pids)
  print(rv$scenic_all_pids)
  
  # Update the resource usage of the whole process tree (only if there are still surviving processes in the tree)
  if (is_process_tree_alive(rv$scenic_all_pids)) {
  	print("tree alive")
    tree_res <- tryCatch(get_tree_resources(rv$scenic_all_pids), error = function(e) {list(cpu = NA, mem = NA)})
    print(tree_res)
    rv$scenic_task_cpu_time <- tree_res$cpu
    rv$scenic_task_memory_rss <- tree_res$mem
  } else {
  	print("tree not alive")
    
    # 根据是否存在SCENIC结果文件或者文件大小决定任务是否成功
    output_dir <- "JobManagement/SCENIC/outputs/"
    idx <- which(grepl("scProtocol_scenic_result.loom", list.files(output_dir)))
    print(idx)
    loom_file <- list.files(output_dir, full.names = TRUE)[idx]
    if (length(idx) > 0 && file.size(loom_file) == 0) { # SCENIC result file is existed and size=0
    	rv$scenic_task_status <- "fail"
      rv$scenic_task_failed <- TRUE
    } else if (any(grepl("scProtocol_scenic_result.loom", list.files(output_dir))) == FALSE) { # SCENIC result file is not existed
      rv$scenic_task_status <- "fail"
      rv$scenic_task_failed <- TRUE
    } else {
      rv$scenic_task_status <- "success"
      rv$scenic_task_failed <- FALSE
      obj[["scenic_result_loom"]] <- SCopeLoomR::open_loom(loom_file)
    }
    rv$scenic_task_end_time <- Sys.time()

    # 整个进程树已经结束
    reset_task_state()
    rv$scenic_main_pid <- NULL
    rv$scenic_all_pids <- NULL

    showNotification(
      if (rv$scenic_task_status == "success") "Task Execution Successful!" else "Task failed.",
      type = if (rv$scenic_task_status == "success") "message" else "error",
      duration = 3
    )

  }
})


observeEvent(input[["btn_abort_scenic"]], {
  # task_running <- (rv$scenic_task_status == "running") && (!is.null(rv$scenic_all_pids))
  if (rv$scenic_task_status != "running") {
  	showNotification("There are currently no running tasks.", type = "warning", duration = 5)
  	return()
  }

  showModal(
    modalDialog(
      "Terminating the task. Please wait.", 
      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
      footer = NULL
    )
  )

  flag <- TRUE
  while (flag) {
  	if (length(rv$scenic_all_pids) > 0) {
  		rv$scenic_all_pids <- get_all_pids_in_tree(rv$scenic_all_pids)
	    delete_nonexistent_process_server()
  		pid_to_kill <- rv$scenic_all_pids
  		kill_process_tree(pid_to_kill)
  	} else {
  		reset_task_all_state()
  		rv$scenic_task_status <- "waiting"
  		flag <- FALSE
  		removeModal()
  		showNotification("The task has been terminated by the user.", type = "warning", duration = 5)
  	}
  }

})


# output[["scenic_job_status_display"]] <- renderPrint({
#   status <- rv$scenic_task_status
#   icon_status <- switch(status,
#                         waiting = "⏳ Waiting",
#                         running = "🔄 Running",
#                         success = "✅ Success",
#                         fail = "❌ Fail")
#   cat("Current state: ", icon_status, "\n")
#   if (status == "running") {
#     cat("提示: 任务正在后台执行，日志将在结束后自动显示。\n")
#   } else if (status == "success") {
#     cat("任务已成功完成，下方显示完整的日志输出。\n")
#   } else if (status == "fail") {
#     cat("任务执行失败，请检查日志中的错误信息。\n")
#   } else {
#     cat("Click 【Submit】 button to run SCENIC.\n")
#   }
# })


output[["ui_scenic_job_status"]] <- renderUI({
	status <- rv$scenic_task_status
  icon_status <- switch(status,
                        waiting = "⏳ Waiting",
                        running = "🔄 Running",
                        success = "✅ Success",
                        fail = "❌ Fail")

	tagList(
    h4("📋 Task Status"),
    p(strong("Current status: "), icon_status), 
    p(strong("Task submission time: "), format(rv$scenic_task_start_time, "%Y-%m-%d %H:%M:%S")), 
    p(strong("Task completion time: "), format(rv$scenic_task_end_time, "%Y-%m-%d %H:%M:%S"))
  )
})


output[["ui_scenic_resource_usage"]] <- renderUI({
	if (rv$scenic_task_status == "running" && !is.null(rv$scenic_task_cpu_time)) {
    elapsed_secs <- as.numeric(difftime(Sys.time(), rv$scenic_task_start_time, units = "secs"))
    elapsed_str <- sprintf("%.1f s", elapsed_secs)
    cpu_time_str <- if (is.na(rv$scenic_task_cpu_time)) "NA" else sprintf("%.2f s", rv$scenic_task_cpu_time)
    mem_str <- if (is.na(rv$scenic_task_memory_rss)) "NA" else xfun::format_bytes(rv$scenic_task_memory_rss)
    
    tagList(
      h4("📊 Real-time Resource Monitoring"),
      p(strong("Run Time: "), elapsed_str),
      p(strong("Cumulative CPU Time: "), cpu_time_str),
      p(strong("Memory Occupation (RSS): "), mem_str)
    )
  } else if (rv$scenic_task_status == "success" && !is.null(rv$scenic_task_start_time)) {
    elapsed_secs <- as.numeric(difftime(Sys.time(), rv$scenic_task_start_time, units = "secs"))
    elapsed_str <- sprintf("%.1f s", elapsed_secs)
    cpu_time_str <- if (is.na(rv$scenic_task_cpu_time)) "NA" else sprintf("%.2f s", rv$scenic_task_cpu_time)
    mem_str <- if (is.na(rv$scenic_task_memory_rss)) "NA" else xfun::format_bytes(rv$scenic_task_memory_rss)
    
    tagList(
      h4("📊 Final Resource Consumption"),
      p(strong("Total Runtime: "), elapsed_str),
      p(strong("Cumulative CPU Time: "), cpu_time_str),
      p(strong("Maximum Memory Occupation (RSS): "), mem_str)
    )
  } else if (rv$scenic_task_status == "fail") {
    tagList(
      h4("⚠️ Task Failed"),
      p("Task execution failed and no resource data is available for display.")
    )
  } else {
    NULL
  }
})


########################################################
########## Load SCENIC Results (regulonAUC_obj) ########
########################################################
# # observeEvent(obj[["scenic_result_loom"]], {
# observe({
# 	# loom <- obj[["scenic_result_loom"]]

# 	output_dir <- "JobManagement/SCENIC/outputs/"
#   idx <- which(grepl("human_mandible_mesenchyme_3000HVGs_scenic_result.loom", list.files(output_dir)))
#   loom_file <- list.files(output_dir, full.names = TRUE)[idx]
# 	loom <- SCopeLoomR::open_loom(loom_file)
	
# 	so <- qs::qread("example_data/so_human_mandible_integration_3v3_20251110.qs")
# 	# so <- qs2::qs_read("example_data/so_v5_human_mandible_integration_3v3_20251110.qs2")
# 	# so <- obj[["so_scenic"]]



# 	regulons_incidMat <- SCopeLoomR::get_regulons(loom, column.attr.name="Regulons")
# 	regulons <- SCENIC::regulonsToGeneLists(regulons_incidMat)
# 	regulonAUC_obj <- SCopeLoomR::get_regulons_AUC(loom, column.attr.name='RegulonsAUC')
	

# 	common_cells <- intersect(colnames(regulonAUC_obj), rownames(so@meta.data))
# 	regulonAUC_obj <- regulonAUC_obj[, common_cells]
# 	so_scenic <- so[, common_cells]
# 	so_scenic <- SeuratExtend::ImportPyscenicLoom(
# 	  loom_file, 
# 	  seu = so_scenic)

# 	AUCmatrix <- regulonAUC_obj@assays@data@listData$AUC
#   AUCmatrix <- data.frame(t(AUCmatrix), check.names=FALSE)
#   so_scenic <- Seurat::AddMetaData(so_scenic, metadata = AUCmatrix)

# 	obj[["so_scenic"]] <- so_scenic
# 	obj[["regulonAUC_obj"]] <- regulonAUC_obj
# 	obj[["AUCmatrix"]] <- AUCmatrix


# 	SCopeLoomR::close_loom(loom)
# })


################################
############ Plot ##############
################################
observe({
	shiny::req(
		obj[["regulonAUC_obj"]], 
		obj[["so_scenic"]], 
		input[["picker_scenic_rssplot_celltype_attribute"]]
	)

	regulonAUC_obj <- obj[["regulonAUC_obj"]]
	so <- obj[["so_scenic"]]
	group_show <- input[["picker_scenic_rssplot_celltype_attribute"]]

	common_cells <- intersect(colnames(regulonAUC_obj), rownames(so@meta.data))
	regulonAUC_obj <- regulonAUC_obj[, common_cells]
	cellInfo <- so@meta.data[common_cells, ]
	cellInfo[, group_show] <- factor(cellInfo[, group_show], levels = gtools::mixedsort(unique(cellInfo[, group_show])))
	# cellInfo <- so@meta.data
	rss <- SCENIC::calcRSS(
		AUC=AUCell::getAUC(regulonAUC_obj), 
		cellAnnotation=cellInfo[colnames(regulonAUC_obj), group_show])
	rss <- na.omit(rss)  #去除含有NA的行
	colnames(rss)
	order <- gtools::mixedsort(colnames(rss))
	rss <- rss[, order]
	rssDotPlot <- SCENIC::plotRSS(rss, 
		zThreshold = 1.0, 
		cluster_columns = FALSE, 
		order_rows = TRUE, 
		thr=0.1, # RSS 的最小阈值
		varName = group_show, 
		col.low = '#330066', 
		col.mid = '#66CC66', 
		col.high = '#FFCC33')
	obj[["rssDotPlot"]] <- rssDotPlot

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
	  celltype_regulon_list[[celltype_vec[i]]] <- regulon_vec
	  celltype_TF_list[[celltype_vec[i]]] <- stringr::str_replace_all(regulon_vec, "\\(.\\)", "")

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
	    	force = 1, 
	    	max.iter = 3e3, 
	    	max.overlaps = 20)
	  rssRanklist[[i]] <- p
	}
	obj[["rssRanklist"]] <- rssRanklist




	
})


output[["ui_scenic_plot_rss"]] <- renderUI({
	shiny::req(obj[["so_scenic"]])

	# out <- fluidRow(
	# 	column(12, 
	# 		h2("QC metrics per sample (before QC)")
	# 	), 
	# 	column(9, 
	# 		plotOutput("plot_scenic_rss_dotplot")
	# 	), 
	# 	column(3, 
	# 		shinyWidgets::dropdownButton(
	# 			circle = FALSE, 
	# 			icon = shiny::icon("gear"), 
	# 			width = "300px", 
	# 			tooltip = shinyWidgets::tooltipOptions(title = "Click to see inputs !"), 
	# 			tagList(
	# 				selectizeInput(
  #           inputId = "picker_scenic_celltype_attribute", 
  #           label = "Select an attribute of cells: ", 
  #           choices = NULL
  #         ), 
  #         selectizeInput(
  #           inputId = "picker_scenic_celltype_attribute_values", 
  #           label = "Select values of attribute:", 
  #           choices = NULL, 
  #           selected = NULL, 
  #           multiple = TRUE
  #         )
	# 			)
	# 		)
	# 	)
	# )
	attribute_vec <- getCellGroupNames(obj[["so_scenic"]])
	attribute_selected <- find_elements(CELLTYPE_KEYWORD, attribute_vec)
	if (length(attribute_selected) == 0) {
		attribute_selected <- attribute_vec[1]
	}
	out <- fluidRow(
		column(12, 
			bslib::card(
			  height = card_height,
			  full_screen = TRUE,
			  bslib::card_header("RSS Plot"),
			  bslib::layout_sidebar(
			    fillable = TRUE, 
			    border_radius = TRUE, 
			    sidebar = bslib::sidebar(
			    	title = "Settings of Plots", 
			    	width = 400, 
			      tagList(
			      	radioButtons(
		            inputId = "radiobutton_type_of_rssplot", 
		            label = "Select a type of plot:", 
		            choices = c("Dot Plot", "Rank Plot"), 
		            inline = TRUE
		          ), 
							selectizeInput(
		            inputId = "picker_scenic_rssplot_celltype_attribute", 
		            label = "Select an attribute of cells: ", 
		            choices = attribute_vec, 
		            selected = attribute_selected[1]
		          ), 
		          # conditionalPanel(
		          # 	condition = "input.radiobutton_type_of_rssplot == 'Rank Plot'", 
		          # 	selectizeInput(
			        #     inputId = "picker_scenic_rssplot_celltype_attribute_values", 
			        #     label = "Select a value of selected attribute:", 
			        #     choices = NULL, 
			        #     selected = NULL, 
			        #     multiple = FALSE
			        #   )
		          # ), 
		          conditionalPanel(
		          	condition = "input.radiobutton_type_of_rssplot == 'Rank Plot'", 
		          	selectizeInput(
			            inputId = "picker_scenic_rssplot_rank_ncol", 
			            label = "Number of columns in the plot grid", 
			            choices = NULL, 
			            selected = NULL, 
			            multiple = FALSE
			          )
		          ), 
		          hr(), 
		          shinyWidgets::dropdownButton(
								circle = FALSE, 
								icon = shiny::icon("download"), 
								label = "Download", 
								width = "100%", 
								tooltip = shinyWidgets::tooltipOptions(title = "Click to show settings."), 
								tagList(
				          sliderInput(
				            inputId = "rssplot_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "rssplot_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          selectizeInput(
				            inputId = "rssplot_dpi", 
				            label = "dpi: ", 
				            choices = c(150, 300, 600),
				            selected = 300
				          ), 
				          radioButtons(
				            inputId = "radiobutton_rssplot_file_format", 
				            label = "Select the download file format:", 
				            choices = c(".pdf", ".png", ".svg"), 
				            inline = TRUE
				          ), 
				          bs4Dash::tooltip(
				            actionButton(
				            	"btn_download_rssplot", 
				            	"Download", 
				            	icon=icon("download"), 
				            	style = "margin-bottom: 10px; width: 100%;"
				            ), 
				            title = "Download figure.", 
				            placement = "right"
				          )
				        )
							)
						), 
			      position = "right", 
			      open = TRUE, 
			      border = TRUE
			    ), 
			    conditionalPanel(
			    	condition = "input.radiobutton_type_of_rssplot == 'Dot Plot'", 
			    	plotOutput("plot_scenic_rss_dotplot")
			    ), 
			    conditionalPanel(
			    	condition = "input.radiobutton_type_of_rssplot == 'Rank Plot'", 
			    	plotOutput("plot_scenic_rss_rankplot")
			    )
			  )
			)
		)
	)

	return(out)
})


output[["plot_scenic_rss_dotplot"]] <- renderPlot({
	shiny::req(obj[["rssDotPlot"]])
	obj[["rssDotPlot"]]
}, height = 800)

output[["plot_scenic_rss_rankplot"]] <- renderPlot({
	shiny::req(obj[["rssRanklist"]], input[["picker_scenic_rssplot_rank_ncol"]])
	rssRanklist <- obj[["rssRanklist"]]
	p <- cowplot::plot_grid(
		plotlist = rssRanklist, 
		ncol = as.numeric(input[["picker_scenic_rssplot_rank_ncol"]])
	)
	obj[["rssRankPlot"]] <- p
	return(p)
}, height = 800)


# observe({
# 	shiny::req(obj[["so_scenic"]])
# 	shiny::req(input[["picker_scenic_rssplot_celltype_attribute"]])
# 	group_name <- input[["picker_scenic_rssplot_celltype_attribute"]]
#   choices <- unique(obj[["so_scenic"]]@meta.data[, group_name]) %>% gtools::mixedsort()
#   updateSelectizeInput(
#     session = session, 
#     inputId = "picker_scenic_rssplot_celltype_attribute_values",
#     # choices = NULL, 
#     choices = choices, 
#     selected = choices[1]
#   )
# })


observe({
	shiny::req(obj[["rssRanklist"]])
	
  len <- length(obj[["rssRanklist"]])
  updateSelectizeInput(
    session = session, 
    inputId = "picker_scenic_rssplot_rank_ncol",
    # choices = NULL, 
    choices = 1:len, 
    selected = len
  )
})



observeEvent(input[["btn_download_rssplot"]], {
	if (input[["radiobutton_type_of_rssplot"]] == "Dot Plot") {
		p <- obj[["rssDotPlot"]]$plot
		file_name <- "scenic_RSS_Dotplot"
	} else if (input[["radiobutton_type_of_rssplot"]] == "Rank Plot") {
		p <- obj[["rssRankPlot"]]
		file_name <- "scenic_RSS_Rankplot"
	}
  
  
  file_format <- input[["radiobutton_rssplot_file_format"]]

  # 创建文件
  file_name <- paste0(file_name, file_format)
  file_path <- file.path(figure_dir, file_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    file_path,
    p,
    height = input[["rssplot_height"]],
    width = input[["rssplot_width"]], 
    dpi = input[["rssplot_dpi"]] %>% as.numeric()
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(file_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", file_name)

  # 使用JavaScript在新标签页打开文件
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})









output[["ui_scenic_plot_regulon_activity"]] <- renderUI({
	shiny::req(obj[["so_scenic"]], obj[["AUCmatrix"]])

	attribute_vec <- getCellGroupNames(obj[["so_scenic"]])
	attribute_selected <- find_elements(CELLTYPE_KEYWORD, attribute_vec)
	if (length(attribute_selected) == 0) {
		attribute_selected <- attribute_vec[1]
	}
	regulon_vec <- colnames(obj[["AUCmatrix"]])
	reduction_vec <- SeuratObject::Reductions(obj[["so_scenic"]])
	reduction_selected <- find_umap_tsne_name(reduction_vec)
	out <- fluidRow(
		column(12, 
			bslib::card(
			  height = card_height,
			  full_screen = TRUE,
			  bslib::card_header("Regulon Activity Plot"),
			  bslib::layout_sidebar(
			    fillable = TRUE, 
			    border_radius = TRUE, 
			    sidebar = bslib::sidebar(
			    	title = "Settings of Plots", 
			    	width = 400, 
			      tagList(
			      	radioButtons(
		            inputId = "radiobutton_type_of_regulon_activity_plot", 
		            label = "Select a type of plot:", 
		            choices = c("Heatmap", "Single Regulon"), 
		            inline = FALSE
		          ), 
		          conditionalPanel(
		          	condition = "input.radiobutton_type_of_regulon_activity_plot == 'Heatmap'", 
		          	selectizeInput(
			            inputId = "picker_scenic_regulon_activity_plot_celltype_attribute", 
			            label = "Select an attribute of cells: ", 
			            choices = attribute_vec, 
			            selected = attribute_selected[1]
			          ), 
			          selectizeInput(
			            inputId = "picker_scenic_regulon_activity_plot_topn", 
			            label = "Top n regulons for each cluster: ", 
			            choices = c(1:8, Inf), 
			            selected = 4
			          )
		          ), 
		          conditionalPanel(
		          	condition = "input.radiobutton_type_of_regulon_activity_plot == 'Single Regulon'", 
		          	selectizeInput(
			            inputId = "picker_scenic_regulon_activity_plot_single_regulon", 
			            label = "Choose a regulon: ", 
			            choices = regulon_vec
			          ), 
			          selectInput(
                  inputId = "picker_scenic_regulon_activity_plot_reduction", 
                  label = "Reduction:", 
                  choices = reduction_vec, 
                  selected = reduction_selected, 
                  multiple = FALSE, 
                  width = "100%"
                )
		          ), 
		          hr(), 
		          shinyWidgets::dropdownButton(
								circle = FALSE, 
								icon = shiny::icon("download"), 
								label = "Download", 
								width = "100%", 
								tooltip = shinyWidgets::tooltipOptions(title = "Click to show settings."), 
								tagList(
				          sliderInput(
				            inputId = "regulon_activity_plot_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "regulon_activity_plot_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          selectizeInput(
				            inputId = "regulon_activity_plot_dpi", 
				            label = "dpi: ", 
				            choices = c(150, 300, 600),
				            selected = 300
				          ), 
				          radioButtons(
				            inputId = "radiobutton_regulon_activity_plot_file_format", 
				            label = "Select the download file format:", 
				            choices = c(".pdf", ".png", ".svg"), 
				            inline = TRUE
				          ), 
				          bs4Dash::tooltip(
				            actionButton(
				            	"btn_download_regulon_activity_plot", 
				            	"Download", 
				            	icon=icon("download"), 
				            	style = "margin-bottom: 10px; width: 100%;"
				            ), 
				            title = "Download figure.", 
				            placement = "right"
				          )
				        )
							)
						), 
			      position = "right", 
			      open = TRUE, 
			      border = TRUE
			    ), 
			    conditionalPanel(
		        condition = "input.radiobutton_type_of_regulon_activity_plot == 'Heatmap'", 
			      plotOutput("plot_scenic_regulon_activity_heatmap")
			    ), 
			    conditionalPanel(
		        condition = "input.radiobutton_type_of_regulon_activity_plot == 'Single Regulon'", 
		        plotOutput("plot_scenic_regulon_activity_single_regulon")
		      )
			  )
			)
		)
	)

	return(out)
})


output[["plot_scenic_regulon_activity_heatmap"]] <- renderPlot({
	shiny::req(obj[["so_scenic"]])

	group_show <- input[["picker_scenic_regulon_activity_plot_celltype_attribute"]]
	so_scenic <- obj[["so_scenic"]]

	cellInfo <- so_scenic@meta.data
	selected_clusters <- gtools::mixedsort(unique(as.character(cellInfo[, group_show])))

	top_n <- as.numeric(input[["picker_scenic_regulon_activity_plot_topn"]]) # Top n rows for each cluster
	font_size <- 12

	tf_auc <- so_scenic@misc$SCENIC$RegulonsAUC

	## Identifying Top Activated Mouse Hypospadias TFs in groups
	tf_zscore <- SeuratExtend::CalcStats(
	  tf_auc, 
	  method = "zscore", 
	  f = cellInfo[rownames(tf_auc), group_show], 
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

	obj[["regulon_activity_heatmap"]] <- p

	return(p)
})


output[["plot_scenic_regulon_activity_single_regulon"]] <- renderPlot({
	shiny::req(obj[["AUCmatrix"]], obj[["so_scenic"]])

	regulonToPlot <- input[["picker_scenic_regulon_activity_plot_single_regulon"]]
	reduction <- input[["picker_scenic_regulon_activity_plot_reduction"]]
	so_scenic <- obj[["so_scenic"]]

	Seurat::DefaultAssay(so_scenic) <- "TF"
	p1 <- SeuratExtend::DimPlot2(
	  so_scenic,
	  features = regulonToPlot, 
	  reduction = reduction, 
	  cols = "OrRd",
	  theme = SeuratExtend::theme_umap_arrows()
	)
	Seurat::DefaultAssay(so_scenic) <- "RNA"


	p2 <- SeuratExtend::DimPlot2(
	  so_scenic,
	  features = c(stringr::str_replace_all(regulonToPlot, "\\(.\\)", "")), 
	  reduction = reduction, 
	  cols = "BuGn",
	  theme = SeuratExtend::theme_umap_arrows()
	)

	plotlist <- list(p1, p2)
	p <- cowplot::plot_grid(
	  plotlist = plotlist, 
	  ncol = length(plotlist), 
	  rel_widths = c(1,1)
	)

	obj[["regulon_activity_single_regulon"]] <- p

	return(p)
})


observeEvent(input[["btn_download_regulon_activity_plot"]], {  
  p <- obj[["regulon_activity_heatmap"]]
  file_format <- input[["radiobutton_rssplot_file_format"]]
  file_name <- "scenic_regulon_activity_heatmap"

  # 创建文件
  file_name <- paste0(file_name, file_format)
  file_path <- file.path(figure_dir, file_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    file_path,
    p,
    height = input[["regulon_activity_plot_height"]],
    width = input[["regulon_activity_plot_width"]], 
    dpi = input[["regulon_activity_plot_dpi"]] %>% as.numeric()
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(file_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", file_name)

  # 使用JavaScript在新标签页打开文件
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})