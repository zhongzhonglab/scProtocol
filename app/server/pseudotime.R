
# 计算 attribute 选项的响应式表达式
cell_attributes_pseudotime_show_choices_for_analysis <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
  	# print(colnames(obj[["so_filter"]]@meta.data))
    return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
  }

})



observeEvent(c(cell_attributes_pseudotime_show_choices_for_analysis()), {
  choices <- cell_attributes_pseudotime_show_choices_for_analysis()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_pseudotime_celltype_attribute",
      choices = character(0), 
      selected = "")
    
    updateSelectizeInput(
      session = session,
      inputId = "picker_pseudotime_celltype_attribute_values",
      choices = character(0),
      selected = "")
    
    return()
  }
  
  selected_attr <- choices[1]
  
  # 1. 更新 attribute 下拉框
  updateSelectInput(
    session, 
    "picker_pseudotime_celltype_attribute",
    choices = choices, 
    selected = selected_attr)
  
  # 2. 直接用 selected_attr（而不是读 input）更新 values
  attr_values <- unique(obj[["so_filter"]]@meta.data[, selected_attr]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_pseudotime_celltype_attribute_values",
    choices = attr_values, 
    selected = attr_values[1]
  )
  
}, priority = 0)

# 单独监听用户手动切换 attribute 的事件
observeEvent(input[["picker_pseudotime_celltype_attribute"]], {
  shiny::req(obj[["so_filter"]])
  group_name <- input[["picker_pseudotime_celltype_attribute"]]
  
  choices <- unique(obj[["so_filter"]]@meta.data[, group_name]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_pseudotime_celltype_attribute_values",
    choices = choices, 
    selected = choices[1]
  )
}, priority = 0)


observe({
	shiny::req(input[["picker_pseudotime_celltype_attribute_values"]])
	choices <- input[["picker_pseudotime_celltype_attribute_values"]]
	updateSelectizeInput(
  	session, 
  	"picker_pseudotime_start_cluster",
    choices = choices, 
    selected = choices[1])
})





# 计算 reduction 选项的响应式表达式
reduction_pseudotime <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
    return(names(obj[["so_filter"]]@reductions))
  }
})

observeEvent(reduction_pseudotime(), {
	choices <- reduction_pseudotime()

	# 如果没有可用的 reduction，禁用或清空选择框
  if (length(choices) == 0) {
    updateSelectInput(
    	session, 
    	"picker_pseudotime_reduction",
      choices = character(0), 
      selected = "")
    return()
  }

	# 更新下拉框
  updateSelectInput(
  	session, 
  	"picker_pseudotime_reduction",
    choices = choices, 
    selected = choices[1])
})







observeEvent(input[["btn_submit_pseudotime"]], {
	obj[["so_pseudotime"]] <- NULL
	obj[["pseudotime_df"]] <- NULL
	output_dir <- "JobManagement/Pseudotime/outputs/"
	if (file.exists(file.path(output_dir, "so_pseudotime_output.qs2"))) {unlink(file.path(output_dir, "so_pseudotime_output.qs2"))}
	if (file.exists(file.path(output_dir, "pseudotime_df.qs2"))) {unlink(file.path(output_dir, "pseudotime_df.qs2"))}


	run_pseudotime_flag <- FALSE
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
			run_pseudotime_flag <- TRUE
		}
	}

	if (run_pseudotime_flag) {
		if (rv$pseudotime_task_status == "running") {
      showModal(
		    modalDialog(
		      title="Error", 
		      glue::glue("An existing task ({rv$pseudotime_task_type}) is running, please wait until it is finished before submitting a new task."), 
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
	        id = "pb_pseudotime_submit", 
	        value = 1, 
	        total = 2, 
	        title = "Submitting task...", 
	        display_pct = TRUE
	      ), 
	      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
	      footer = NULL
	    )
    )


		so_filter <- obj[["so_filter"]]
		attribute <- input[["picker_pseudotime_celltype_attribute"]]
		attribute_values <- input[["picker_pseudotime_celltype_attribute_values"]]
		start_cluster <- input[["picker_pseudotime_start_cluster"]]
		reduction <- input[["picker_pseudotime_reduction"]]


		Seurat::Idents(so_filter) <- attribute
		so_pseudotime <- subset(so_filter, idents = attribute_values, invert = FALSE)
		so_pseudotime <- sample_from_seuratobj(
			so_pseudotime, 
			group.by = attribute, 
			prop = as.numeric(input[["slider_downsample_pct_pseudotime"]]) / 100)

		# if (get_seurat_version(so_pseudotime) == "V5") {
		# 	so_pseudotime <- SeuratObject::JoinLayers(so_pseudotime)
		# }

		if (dir.exists("JobManagement/Pseudotime/inputs/") == FALSE) {dir.create("JobManagement/Pseudotime/inputs/", recursive = TRUE)}
		if (dir.exists("JobManagement/Pseudotime/outputs/") == FALSE) {dir.create("JobManagement/Pseudotime/outputs/", recursive = TRUE)}
		qs2::qs_save(so_pseudotime, file = "JobManagement/Pseudotime/inputs/so_pseudotime_input.qs2")
		
		# Build bash command
    bash_script_path <- "utils/Pseudotime/run_slingshot.sh"
    r_pseudotime_script_path <- "utils/Pseudotime/runSlingshot_argv.R"
    seurat_object_path <- "JobManagement/Pseudotime/inputs/so_pseudotime_input.qs2"
    log_file <- file.path(output_dir, "log.txt")

    # remove pseudotime result file
    idx <- which(grepl("so_pseudotime_output.qs2", list.files(output_dir)))
    if (length(idx) > 0) { # file is existed
    	f <- list.files(output_dir, full.names = TRUE)[idx]
    	unlink(f)
    }
    
    # Run bash command
    proc <- processx::process$new(
      command = "bash",
      args = c(
      	bash_script_path, 
      	r_pseudotime_script_path, 
      	seurat_object_path, 
      	attribute, 
      	start_cluster, 
      	reduction, 
      	output_dir
      ),
      stdout = log_file,
      stderr = log_file,
      cleanup = TRUE
    )
    
    rv$task_type <- "Pseudotime Analysis"
    rv$pseudotime_current_process <- proc
    rv$pseudotime_main_pid <- proc$get_pid()   # main pid
    # rv$pseudotime_all_pids <- get_all_pids_in_tree(rv$pseudotime_main_pid)
    rv$pseudotime_task_status <- "running"
    rv$pseudotime_task_start_time <- Sys.time()
    rv$pseudotime_task_cpu_time <- NA
    rv$pseudotime_task_memory_rss <- NA
    rv$pseudotime_task_failed <- FALSE

    shinyWidgets::updateProgressBar(
    	session = session, 
    	id = "pb_pseudotime_submit", 
    	value = 2, 
    	total = 2, 
    	title = "The task was submitted successfully and is running in the background."
    )

    Sys.sleep(2)
	  shiny::removeModal()

	  print(proc)
	  print("main pid:")
	  print(rv$pseudotime_main_pid)

	}

})



#####################################################
############# Task Status (important!) ##############
#####################################################
auto_invalidate <- reactiveTimer(10000) # 1000ms=1s
observe({
  auto_invalidate()
  
  # print("=========================================================================")
  rv$pseudotime_all_pids <- get_all_pids_in_tree(rv$pseudotime_main_pid)
  # print(rv$pseudotime_all_pids)
  # print("=========================================================================")

  # print(glue::glue("task_status: {rv$pseudotime_task_status}"))
  if (rv$pseudotime_task_status != "running") return()

  system2("ps", args = c("auxf", "--forest"), stdout = TRUE) %>% cat(sep = "\n")
  
  # 先检查进程是否存活，再决定如何处理
  if (!is.null(rv$pseudotime_all_pids) && is_process_tree_alive(rv$pseudotime_all_pids)) {
    # 进程存活，更新树PID和资源
    rv$pseudotime_all_pids <- get_all_pids_in_tree(rv$pseudotime_all_pids)
    print(rv$pseudotime_all_pids)
    
    print("tree alive")
    tree_res <- tryCatch(get_tree_resources(rv$pseudotime_all_pids), 
                         error = function(e) {list(cpu = NA, mem = NA)})
    print(tree_res)
    rv$pseudotime_task_cpu_time <- tree_res$cpu
    rv$pseudotime_task_memory_rss <- tree_res$mem
  } else if (is.null(rv$pseudotime_all_pids) || 
             (!is.null(rv$pseudotime_all_pids) && !is_process_tree_alive(rv$pseudotime_all_pids))) {
    # 所有PIDs为空，或者进程树不再存活
    print("tree not alive")
    
    # 检查结果文件
    output_dir <- "JobManagement/Pseudotime/outputs/"
    files <- list.files(output_dir)
    idx <- which(grepl("so_pseudotime_output.qs2", files))
    print(glue::glue("idx: {idx}"))
    
    if (length(idx) > 0) {
      so_file <- file.path(output_dir, files[idx])
      print(so_file)
      print(file.size(so_file))
      if (file.size(so_file) == 0) {
        rv$pseudotime_task_status <- "fail"
        rv$pseudotime_task_failed <- TRUE
      } else {
        rv$pseudotime_task_status <- "success"
        rv$pseudotime_task_failed <- FALSE
      }
    } else {
      rv$pseudotime_task_status <- "fail"
      rv$pseudotime_task_failed <- TRUE
    }
    
    rv$pseudotime_task_end_time <- Sys.time()
    reset_task_state()
    rv$pseudotime_main_pid <- NULL
    rv$pseudotime_all_pids <- NULL
    
    showNotification(
      if (rv$pseudotime_task_status == "success") "Task Execution Successful!" else "Task failed.",
      type = if (rv$pseudotime_task_status == "success") "message" else "error",
      duration = 3
    )
  }
})


# observe({
#   auto_invalidate()

#   print(glue::glue("task_status: {rv$pseudotime_task_status}"))
#   if (rv$pseudotime_task_status != "running") return()
#   if (is.null(rv$pseudotime_all_pids)) return()

#   system2("ps", args = c("auxf", "--forest"), stdout = TRUE) %>% cat(sep = "\n")
  

#   rv$pseudotime_all_pids <- get_all_pids_in_tree(rv$pseudotime_all_pids)
#   print(rv$pseudotime_all_pids)
  
#   # Update the resource usage of the whole process tree (only if there are still surviving processes in the tree)
#   if (is_process_tree_alive(rv$pseudotime_all_pids)) {
#   	print("tree alive")
#     tree_res <- tryCatch(get_tree_resources(rv$pseudotime_all_pids), error = function(e) {list(cpu = NA, mem = NA)})
#     print(tree_res)
#     rv$pseudotime_task_cpu_time <- tree_res$cpu
#     rv$pseudotime_task_memory_rss <- tree_res$mem
#   } else {
#   	print("tree not alive")
    
#     # 根据是否存在pseudotime结果文件或者文件大小决定任务是否成功
#     output_dir <- "JobManagement/Pseudotime/outputs/"
#     idx <- which(grepl("so_pseudotime_output.qs2", list.files(output_dir)))
#     so_file <- list.files(output_dir, full.names = TRUE)[idx]
#     if (length(idx) > 0 && file.size(so_file) == 0) { # pseudotime result file is existed and size=0
#     	rv$pseudotime_task_status <- "fail"
#       rv$pseudotime_task_failed <- TRUE
#     } else if (any(grepl("so_pseudotime_output.qs2", list.files(output_dir))) == FALSE) { # pseudotime result file is not existed
#       rv$pseudotime_task_status <- "fail"
#       rv$pseudotime_task_failed <- TRUE
#     } else {
#       rv$pseudotime_task_status <- "success"
#       rv$pseudotime_task_failed <- FALSE
#     }
#     rv$pseudotime_task_end_time <- Sys.time()

#     # 整个进程树已经结束
#     reset_task_state()
#     rv$pseudotime_main_pid <- NULL
#     rv$pseudotime_all_pids <- NULL

#     showNotification(
#       if (rv$pseudotime_task_status == "success") "Task Execution Successful!" else "Task failed.",
#       type = if (rv$pseudotime_task_status == "success") "message" else "error",
#       duration = 3
#     )

#   }
# })


observeEvent(input[["btn_abort_pseudotime"]], {
  # task_running <- (rv$pseudotime_task_status == "running") && (!is.null(rv$pseudotime_all_pids))
  if (rv$pseudotime_task_status != "running") {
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
  	if (length(rv$pseudotime_all_pids) > 0) {
  		rv$pseudotime_all_pids <- get_all_pids_in_tree(rv$pseudotime_all_pids)
	    delete_nonexistent_process_server()
  		pid_to_kill <- rv$pseudotime_all_pids
  		kill_process_tree(pid_to_kill)
  	} else {
  		reset_task_all_state()
  		rv$pseudotime_task_status <- "waiting"
  		flag <- FALSE
  		removeModal()
  		showNotification("The task has been terminated by the user.", type = "warning", duration = 5)
  	}
  }

})


output[["pseudotime_job_status_display"]] <- renderPrint({
  status <- rv$pseudotime_task_status
  icon_status <- switch(status,
                        waiting = "⏳ Waiting",
                        running = "🔄 Running",
                        success = "✅ Success",
                        fail = "❌ Fail")
  cat("Current state: ", icon_status, "\n")
  if (status == "running") {
    cat("提示: 任务正在后台执行，日志将在结束后自动显示。\n")
  } else if (status == "success") {
    cat("任务已成功完成，下方显示完整的日志输出。\n")
  } else if (status == "fail") {
    cat("任务执行失败，请检查日志中的错误信息。\n")
  } else {
    cat("Click 【Submit】 button to run pseudotime.\n")
  }
})


output[["ui_pseudotime_job_status"]] <- renderUI({
	status <- rv$pseudotime_task_status
  icon_status <- switch(status,
                        waiting = "⏳ Waiting",
                        running = "🔄 Running",
                        success = "✅ Success",
                        fail = "❌ Fail")

	tagList(
    h4("📋 Task Status"),
    p(strong("Current status: "), icon_status), 
    p(strong("Task submission time: "), format(rv$pseudotime_task_start_time, "%Y-%m-%d %H:%M:%S")), 
    p(strong("Task completion time: "), format(rv$pseudotime_task_end_time, "%Y-%m-%d %H:%M:%S"))
  )
})


output[["ui_pseudotime_resource_usage"]] <- renderUI({
	if (rv$pseudotime_task_status == "running" && !is.null(rv$pseudotime_task_cpu_time)) {
    elapsed_secs <- as.numeric(difftime(Sys.time(), rv$pseudotime_task_start_time, units = "secs"))
    elapsed_str <- sprintf("%.1f s", elapsed_secs)
    cpu_time_str <- if (is.na(rv$pseudotime_task_cpu_time)) "NA" else sprintf("%.2f s", rv$pseudotime_task_cpu_time)
    mem_str <- if (is.na(rv$pseudotime_task_memory_rss)) "NA" else xfun::format_bytes(rv$pseudotime_task_memory_rss)
    
    tagList(
      h4("📊 Real-time Resource Monitoring"),
      p(strong("Run Time: "), elapsed_str),
      p(strong("Cumulative CPU Time: "), cpu_time_str),
      p(strong("Memory Occupation (RSS): "), mem_str)
    )
  } else if (rv$pseudotime_task_status == "success" && !is.null(rv$pseudotime_task_start_time)) {
    elapsed_secs <- as.numeric(difftime(Sys.time(), rv$pseudotime_task_start_time, units = "secs"))
    elapsed_str <- sprintf("%.1f s", elapsed_secs)
    cpu_time_str <- if (is.na(rv$pseudotime_task_cpu_time)) "NA" else sprintf("%.2f s", rv$pseudotime_task_cpu_time)
    mem_str <- if (is.na(rv$pseudotime_task_memory_rss)) "NA" else xfun::format_bytes(rv$pseudotime_task_memory_rss)
    
    tagList(
      h4("📊 Final Resource Consumption"),
      p(strong("Total Runtime: "), elapsed_str),
      p(strong("Cumulative CPU Time: "), cpu_time_str),
      p(strong("Maximum Memory Occupation (RSS): "), mem_str)
    )
  } else if (rv$pseudotime_task_status == "fail") {
    tagList(
      h4("⚠️ Task Failed"),
      p("Task execution failed and no resource data is available for display.")
    )
  } else {
    NULL
  }
})


###########################################
########## Load pseudotime Results ########
###########################################
auto_invalidate <- reactiveTimer(10000) # 1000ms=1s
observe({
  auto_invalidate()
  
  # 如果数据已存在则不再读取
  if (!is.null(obj[["so_pseudotime"]]) || !is.null(obj[["pseudotime_df"]])) {
    return()
  }
  
  output_dir <- "JobManagement/Pseudotime/outputs/"
  so_file <- file.path(output_dir, "so_pseudotime_output.qs2")
  df_file <- file.path(output_dir, "pseudotime_df.qs2")
  
  # 尝试读取 so_pseudotime，失败时仅警告并保留 NULL
  if (file.exists(so_file)) {
    tryCatch({
      obj[["so_pseudotime"]] <- qs2::qs_read(so_file)
    }, error = function(e) {
      warning("Failed to read so_pseudotime_output.qs2: ", e$message)
    })
  }
  
  # 尝试读取 pseudotime_df，失败时仅警告并保留 NULL
  if (file.exists(df_file)) {
    tryCatch({
      obj[["pseudotime_df"]] <- qs2::qs_read(df_file) %>% as.data.frame()
      colnames(obj[["pseudotime_df"]]) <- paste0("Lineage", 1:ncol(obj[["pseudotime_df"]]))
    }, error = function(e) {
      warning("Failed to read pseudotime_df.qs2: ", e$message)
    })
  }
})


################################
############ Plot ##############
################################
# 计算 attribute 选项的响应式表达式
cell_attributes_pseudotime_show_choices_for_display <- reactive({
  if (is.null(obj[["so_pseudotime"]])) {
    return(character(0))
  } else {
    return(getCellGroupNames(obj[["so_pseudotime"]]))
  }

})



output[["ui_pseudotime_plot_pseudotime_scatterplot"]] <- renderUI({
	shiny::req(obj[["so_pseudotime"]])

	choices <- cell_attributes_pseudotime_show_choices_for_display()
	choices_selected <- find_elements(CELLTYPE_KEYWORD, choices)
	if (length(choices_selected) == 0) {
		choices_selected <- choices[1]
	}

  reduction_vec <- SeuratObject::Reductions(obj[["so_pseudotime"]])
	reduction_selected <- find_umap_tsne_name(reduction_vec)
	if (length(reduction_selected) == 0) {reduction_selected <- reduction_vec[1]}

	# attribute_vec <- getCellGroupNames(obj[["so_pseudotime"]])
	# attribute_selected <- find_elements(CELLTYPE_KEYWORD, attribute_vec)
	# if (length(attribute_selected) == 0) {
	# 	attribute_selected <- attribute_vec[1]
	# }

	out <- fluidRow(
		column(12, 
			bslib::card(
			  height = card_height,
			  full_screen = TRUE,
			  bslib::card_header("Pseudotime Scatter Plot"),
			  bslib::layout_sidebar(
			    fillable = TRUE, 
			    border_radius = TRUE, 
			    sidebar = bslib::sidebar(
			    	title = "Settings of Plots", 
			    	width = card_sidebar_width, 
			      tagList(
			      	radioButtons(
		            inputId = "radiobutton_type_of_pseudotime_scatterplot", 
		            label = "Select a type of plot:", 
		            choices = c("Trajectory Plot", "Pseudotime Value Plot"), 
		            inline = FALSE
		          ), 
							selectizeInput(
		            inputId = "picker_pseudotime_plot_reduction", 
		            label = "Reduction: ", 
		            choices = reduction_vec, 
		            selected = reduction_selected
		          ), 
		          conditionalPanel(
		          	condition = "input.radiobutton_type_of_pseudotime_scatterplot == 'Trajectory Plot'", 
		          	selectizeInput(
	                inputId = "picker_pseudotime_scatterplot_group_by", 
	                label = "Colored cells by:", 
	                choices = choices, 
	                selected = choices_selected
	              )
		          ), 
		          conditionalPanel(
		          	condition = "input.radiobutton_type_of_pseudotime_scatterplot == 'Pseudotime Value Plot'", 
		          	selectizeInput(
			            inputId = "picker_pseudotime_value_plot_ncol", 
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
				            inputId = "pseudotime_scatterplot_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "pseudotime_scatterplot_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          selectizeInput(
				            inputId = "pseudotime_scatterplot_dpi", 
				            label = "dpi: ", 
				            choices = c(150, 300, 600),
				            selected = 300
				          ), 
				          radioButtons(
				            inputId = "radiobutton_pseudotime_scatterplot_file_format", 
				            label = "Select the download file format:", 
				            choices = c(".pdf", ".png", ".svg"), 
				            inline = TRUE
				          ), 
				          bs4Dash::tooltip(
				            actionButton(
				            	"btn_download_pseudotime_scatterplot", 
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
			    	condition = "input.radiobutton_type_of_pseudotime_scatterplot == 'Trajectory Plot'", 
			    	plotOutput("plot_pseudotime_trajectory_plot") %>% shinycssloaders::withSpinner(type = 6)
			    ), 
			    conditionalPanel(
			    	condition = "input.radiobutton_type_of_pseudotime_scatterplot == 'Pseudotime Value Plot'", 
			    	plotOutput("plot_pseudotime_value_plot") %>% shinycssloaders::withSpinner(type = 6)
			    )
			  )
			)
		)
	)

	return(out)
})


output[["plot_pseudotime_trajectory_plot"]] <- renderPlot({
	shiny::req(obj[["so_pseudotime"]], obj[["pseudotime_df"]])

	reduction <- input[["picker_pseudotime_plot_reduction"]]
	group_by <- input[["picker_pseudotime_scatterplot_group_by"]]
	so_pseudotime <- obj[["so_pseudotime"]]
	pseudotime_df <- obj[["pseudotime_df"]]

	so_pseudotime@meta.data[, colnames(pseudotime_df)] <- as.data.frame(pseudotime_df)

	p <- SCP_CellDimPlot_2(
		so_pseudotime, 
		group.by = group_by, 
		reduction = reduction, 
		lineages = colnames(pseudotime_df), 
		show_stat = FALSE
	)
	obj[["plot_object_pseudotime_scatterplot_trajectory"]] <- p
	p
}, height = 600, width = 1000)


output[["plot_pseudotime_value_plot"]] <- renderPlot({
	shiny::req(obj[["so_pseudotime"]], obj[["pseudotime_df"]], input[["picker_pseudotime_value_plot_ncol"]])

	reduction <- input[["picker_pseudotime_plot_reduction"]]
	ncol <- input[["picker_pseudotime_value_plot_ncol"]] %>% as.numeric()
	so_pseudotime <- obj[["so_pseudotime"]]
	pseudotime_df <- obj[["pseudotime_df"]]

	so_pseudotime@meta.data[, colnames(pseudotime_df)] <- as.data.frame(pseudotime_df)
	# p <- SeuratExtend::DimPlot2(
	# 	so_pseudotime, 
	# 	reduction = reduction, 
	# 	features = colnames(pseudotime_df), 
	# 	cols = "C", 
	# 	theme = NoAxes()
	# )
	p <- SCP::FeatureDimPlot(
		so_pseudotime, 
		features = colnames(pseudotime_df), 
		reduction = reduction, 
		ncol = ncol, 
		theme_use = "theme_blank"
	)
	obj[["plot_object_pseudotime_scatterplot_split_lineage"]] <- p
	p
}, height = 600, width = 1000)



outputOptions(output, "ui_pseudotime_plot_pseudotime_scatterplot", suspendWhenHidden = FALSE)
observe({
	shiny::req(obj[["pseudotime_df"]])
	
  len <- ncol(obj[["pseudotime_df"]])
  updateSelectizeInput(
    session = session, 
    inputId = "picker_pseudotime_value_plot_ncol",
    # choices = NULL, 
    choices = 1:len, 
    selected = len
  )
})




observeEvent(input[["btn_download_pseudotime_scatterplot"]], {
	if (input[["radiobutton_type_of_pseudotime_scatterplot"]] == "Trajectory Plot") {
		p <- obj[["plot_object_pseudotime_scatterplot_trajectory"]]
		file_name <- "pseudotime_scatterplot_trajectory"
	} else if (input[["radiobutton_type_of_pseudotime_scatterplot"]] == "Pseudotime Value Plot") {
		p <- obj[["plot_object_pseudotime_scatterplot_split_lineage"]]
		file_name <- "pseudotime_scatterplot_split_lineage"
	}
	
  file_format <- input[["radiobutton_pseudotime_scatterplot_file_format"]]

  # 创建文件
  file_name <- paste0(file_name, file_format)
  file_path <- file.path(figure_dir, file_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    file_path,
    p,
    height = input[["pseudotime_scatterplot_height"]],
    width = input[["pseudotime_scatterplot_width"]], 
    dpi = input[["pseudotime_scatterplot_dpi"]] %>% as.numeric()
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



output[["ui_pseudotime_plot_gene_trend"]] <- renderUI({
	shiny::req(obj[["so_pseudotime"]], obj[["pseudotime_df"]])

	choices <- cell_attributes_pseudotime_show_choices_for_display()
	choices_selected <- find_elements(CELLTYPE_KEYWORD, choices)
	if (length(choices_selected) == 0) {
		choices_selected <- choices[1]
	}

	so_pseudotime <- obj[["so_pseudotime"]]
	pseudotime_df <- obj[["pseudotime_df"]]

	lineage_vec <- colnames(pseudotime_df)

	reduction_vec <- so_pseudotime@reductions %>% names()
	dim_name_vec <- c()
	for (i in 1:length(reduction_vec)) {
		r <- reduction_vec[i]
		df_coordinate <- so_pseudotime@reductions[[r]]@cell.embeddings[, 1:2]
		pseudotime_df <- cbind(pseudotime_df, df_coordinate)
		dim_name_vec <- c(dim_name_vec, colnames(df_coordinate))
	}
	x_variable_vec <- c("Pseudotime", dim_name_vec)

	out <- fluidRow(
		column(12, 
			bslib::card(
			  height = card_height,
			  full_screen = TRUE,
			  bslib::card_header("Gene Trend Plot"),
			  bslib::layout_sidebar(
			    fillable = TRUE, 
			    border_radius = TRUE, 
			    sidebar = bslib::sidebar(
			    	title = "Settings of Plots", 
			    	width = card_sidebar_width, 
			      tagList(
			      	# shinyvs::virtualSelectInput(
			        #   inputId = "picker_pseudotime_gene_trend_gene_name", 
			        #   label = "Select gene(s):", 
			        #   choices = obj[["so_pseudotime"]] %>% rownames() %>% sort(), 
			        #   selected = NULL, 
			        #   multiple = TRUE, 
			        #   search = TRUE, 
			        #   width = "100%", 
			        #   inline = FALSE, 
			        #   # maxValues = 18
			        #   # options = list(
							#   #   dropup = FALSE,        # 强制向下展开
							#   #   # appendToBody = TRUE    # 避免被父容器裁剪
							#   #   dropboxWrapper = "body"  # 关键：将下拉框渲染到 body 元素，避免被侧边栏遮挡
							#   # )
			        # ), 
			        selectInput(
			        	inputId = "picker_pseudotime_gene_trend_gene_name", 
			          label = "Select gene(s):", 
			          choices = NULL, 
			          multiple = TRUE
			        ), 
			        selectizeInput(
                inputId = "picker_pseudotime_gene_trend_group_by", 
                label = "Colored cells by:", 
                choices = choices, 
                selected = choices_selected
              ), 
              selectizeInput(
                inputId = "picker_pseudotime_gene_trend_lineage", 
                label = "Select a lineage: ", 
                choices = lineage_vec, 
                selected = lineage_vec[1]
              ), 
              selectizeInput(
                inputId = "picker_pseudotime_gene_trend_x_variable", 
                label = "x-axis: ", 
                choices = x_variable_vec, 
                selected = x_variable_vec[1]
              ), 
              sliderInput(
		            inputId = "pseudotime_gene_trend_point_size",
		            label = "Point size:",
		            min = 0.1,
		            max = 4,
		            value = 1, 
		            step = 0.1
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
				            inputId = "pseudotime_gene_trend_plot_width",
				            label = "width:",
				            min = 1,
				            max = 40,
				            value = 8), 
				          sliderInput(
				            inputId = "pseudotime_gene_trend_plot_height",
				            label = "height:",
				            min = 1,
				            max = 40,
				            value = 6), 
				          selectizeInput(
				            inputId = "pseudotime_gene_trend_plot_dpi", 
				            label = "dpi: ", 
				            choices = c(150, 300, 600),
				            selected = 300
				          ), 
				          radioButtons(
				            inputId = "radiobutton_pseudotime_gene_trend_plot_file_format", 
				            label = "Select the download file format:", 
				            choices = c(".pdf", ".png", ".svg"), 
				            inline = TRUE
				          ), 
				          bs4Dash::tooltip(
				            actionButton(
				            	"btn_download_pseudotime_gene_trend_plot", 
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
			    plotOutput("plot_pseudotime_gene_trend")
			  )
			)
		)
	)

	return(out)
})

outputOptions(output, "ui_pseudotime_plot_gene_trend", suspendWhenHidden = FALSE)

observe({
  shiny::req(obj[["so_pseudotime"]])

  choices <- rownames(obj[["so_pseudotime"]]) %>% sort()

  updateSelectizeInput(
    session,
    inputId = "picker_pseudotime_gene_trend_gene_name",
    choices = choices,
    server = TRUE
  )
})


output[["plot_pseudotime_gene_trend"]] <- renderPlot({
	shiny::req(obj[["so_pseudotime"]], obj[["pseudotime_df"]], input[["picker_pseudotime_gene_trend_gene_name"]])

	so_pseudotime <- obj[["so_pseudotime"]]
	pseudotime_df <- obj[["pseudotime_df"]]
	group_by <- input[["picker_pseudotime_gene_trend_group_by"]]
	gene_vec <- input[["picker_pseudotime_gene_trend_gene_name"]]
	lineage <- input[["picker_pseudotime_gene_trend_lineage"]]
	x_variable <- input[["picker_pseudotime_gene_trend_x_variable"]]

	fate_names <- colnames(pseudotime_df)
	pseudotime_df[, group_by] <- so_pseudotime@meta.data[, group_by]

	# add reduction to pseudotime_df
	reduction_vec <- so_pseudotime@reductions %>% names()
	dim_name_vec <- c()
	for (i in 1:length(reduction_vec)) {
		r <- reduction_vec[i]
		df_coordinate <- so_pseudotime@reductions[[r]]@cell.embeddings[, 1:2]
		pseudotime_df <- cbind(pseudotime_df, df_coordinate)
		dim_name_vec <- c(dim_name_vec, colnames(df_coordinate))
	}

	if (get_seurat_version(so_pseudotime) == "V5") {
		so_pseudotime <- SeuratObject::JoinLayers(so_pseudotime)
	}
	df <- cbind(
		pseudotime_df, 
		Seurat::FetchData(so_pseudotime, vars = gene_vec, layer="data", clean = "none")
	)
	df <- tibble::rownames_to_column(df, var = "cell") %>% as.data.frame()

	# print(head(df))

	df_melt_gene <- reshape2::melt(
		df, 
		id.vars = c("cell", dim_name_vec, group_by, fate_names), 
		measure.vars = gene_vec,
	  variable.name = "Gene", 
	  value.name = "Expression"
	)

	# print(head(df_melt_gene))

	df_melt <- reshape2::melt(
		df_melt_gene, 
		id.vars = c("cell", dim_name_vec, group_by, "Gene", "Expression"),
	  measure.vars = fate_names, 
	  variable.name = "cell_fate",
	  value.name = "Pseudotime"
	)
	df_melt$Gene <- factor(df_melt$Gene, levels = unique(df_melt$Gene))
	df_melt <- na.omit(df_melt)

	# print(head(df_melt))
  plotData <- df_melt %>% dplyr::filter(cell_fate == lineage)

	### gam regression ###
	# predictions <- my_perform_gam_analysis(
	# 	plotData, 
	# 	x_variable = x_variable, 
	# 	gene_vec,
	#   fate_names
	# )

	pt.size <- input[["pseudotime_gene_trend_point_size"]]
	ncol <- length(gene_vec)
	group_values <- gtools::mixedsort(plotData[, group_by] %>% unique())
	plotData[, group_by] <- factor(plotData[, group_by], levels = group_values)

	p <- ggplot() + 
	  geom_point(
	  	data = plotData, 
	  	aes(!!sym(x_variable), Expression, color = !!sym(group_by)), 
	  	alpha = 1, 
	  	size = pt.size,
	    shape = 16) + 
		geom_smooth(
			data = plotData, 
			aes(x = !!sym(x_variable), y = Expression), 
			linewidth = 1,
	    se = TRUE
	  ) + 
	  labs(x = x_variable, y = "Gene Expression", color = "Cell Group") + 
	  ggtitle(lineage) + 
	  scale_color_manual(
	  	values = SCP::palette_scp(group_values, palette = "Paired", type = "discrete"), 
	  	guide = guide_legend(override.aes = list(size = 4))
	  ) + 
	  theme_classic() + 
	  theme(
	  	strip.background = element_blank(),
	    strip.placement = "outside", 
	    strip.text.x = element_text(face = "bold", size = 10), 
	    legend.text = element_text(size = 15), 
	    legend.title = element_text(size = 12, face = "bold"), 
      plot.title = element_text(hjust = 0.5, face = "bold")
	  ) + 
	  facet_wrap(~Gene, scales = "free", ncol = ncol) + 
	  scale_x_continuous(expand = c(0, 0))


	# if (x_variable == "Pseudotime") {
	# 	p <- SCP::DynamicPlot(
	# 	  srt = so_pseudotime, 
	# 	  lineages = fate_names, 
	# 	  group.by = group_by,
	# 	  features = gene_vec,
	# 	  compare_lineages = TRUE, 
	# 	  compare_features = FALSE
	# 	)
	# } else {
	# 	p <- ggplot() + 
	# 	  geom_point(
	# 	  	data = plotData, 
	# 	  	aes(!!sym(x_variable), Expression, color = !!sym(group_by)), 
	# 	  	alpha = pt.alpha, 
	# 	  	size = pt.size,
	# 	    shape = 16) + 
	# 		geom_smooth(
	# 			data = plotData, 
	# 			aes(x = !!sym(x_variable), y = Expression), 
	# 			linewidth = 1,
	# 	    se = TRUE
	# 	  ) + 
	# 	  labs(x = x_variable, y = "Gene Expression", color = "Cell Group") + 
	# 	  ggtitle(lineage) + 
	# 	  scale_color_manual(values = palette_scp(group_values, palette = "Paired", type = "discrete")) + 
	# 	  theme_classic() + 
	# 	  theme(
	# 	  	strip.background = element_blank(),
	# 	    strip.placement = "outside", 
	# 	    strip.text.x = element_text(face = "bold", size = 10)
	# 	  ) + 
	# 	  facet_wrap(~Gene, scales = "free", ncol = ncol) + 
	# 	  scale_x_continuous(expand = c(0, 0))
	# }

	# p <- ggplot() + 
	#   geom_point(
	#   	data = plotData, 
	#   	aes(!!sym(x_variable), Expression, color = !!sym(group_by)), 
	#   	alpha = pt.alpha, 
	#   	size = pt.size,
	#     shape = 16) + 
	#   # geom_line(
	# 	# 	data = predictions, 
	# 	# 	aes(!!sym(x_variable), Predicted, color = cell_fate), 
	# 	# 	linewidth = 1
	# 	# ) + 
	# 	scale_color_manual(
	# 		name = "Cell Type", 
	# 		values = setNames(
	# 			c("#8dd3c7", "#ffffb3", "#bebada", "#fb7f71")[1:length(group_values)], 
	# 			group_values
	# 		)
	#   ) + 
	# 	ggnewscale::new_scale_color() + 
	# 	geom_smooth(
	# 		data = plotData, 
	# 		aes(x = !!sym(x_variable), y = Expression, color = cell_fate), 
	# 		linewidth = 1,
	#     se = TRUE, 
	#     show.legend = ifelse(length(fate_names) > 1, TRUE, FALSE)
	#   ) + 
	#   labs(x = x_variable, y = "Gene Expression", color = "Cell Fate") + 
	#   ggtitle(lineage) + 
	#   scale_color_manual(
	# 		values = setNames(
	# 			c("#6b5458", "#ebeee8", "#efc4ce", "#420b2f")[1:length(fate_names)], 
	# 			fate_names
	# 		)
	#   ) + 
	#   theme_classic() + 
	#   theme(
	#   	strip.background = element_blank(),
	#     strip.placement = "outside", 
	#     strip.text.x = element_text(face = "bold", size = 10)) + 
	#   facet_wrap(~Gene, scales = "free", ncol = ncol) + 
	#   scale_x_continuous(expand = c(0, 0))

	obj[["plot_object_pseudotime_gene_trend"]] <- p
	p
}, height = 600, width = 1000)



observeEvent(input[["btn_download_pseudotime_gene_trend_plot"]], {  
  p <- obj[["plot_object_pseudotime_gene_trend"]]
  file_format <- input[["radiobutton_pseudotime_gene_trend_plot_file_format"]]
  file_name <- "pseudotime_pseudotime_gene_trend"

  # 创建文件
  file_name <- paste0(file_name, file_format)
  file_path <- file.path(figure_dir, file_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    file_path,
    p,
    height = input[["pseudotime_gene_trend_plot_height"]],
    width = input[["pseudotime_gene_trend_plot_width"]], 
    dpi = input[["pseudotime_gene_trend_plot_dpi"]] %>% as.numeric()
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




















# observeEvent(c(cell_attributes_pseudotime_show_choices_for_analysis()), {
# 	choices <- cell_attributes_pseudotime_show_choices_for_analysis()

# 	print("load data!!!!!!!!!!!!!!!!!!!!!!!!!")
# 	print(choices)

# 	# 如果没有可用的 attribute，禁用或清空选择框
#   if (length(choices) == 0) {
#     updateSelectInput(
#     	session, 
#     	"picker_pseudotime_celltype_attribute",
#       choices = character(0), 
#       selected = "")

#     return()
#   }

# 	# 更新下拉框
#   updateSelectInput(
#   	session, 
#   	"picker_pseudotime_celltype_attribute",
#     choices = choices, 
#     selected = choices[1])

#   # updateSelectInput(
#   # 	session, 
#   # 	"picker_pseudotime_gene_trend_group_by",
#   #   choices = choices, 
#   #   selected = choices[1])
# }, priority = 1000)


# observeEvent(c(cell_attributes_pseudotime_show_choices_for_analysis()), {
#   choices <- cell_attributes_pseudotime_show_choices_for_analysis()

#   print(choices)
  
#   if (length(choices) == 0) {
#     updateSelectInput(
#       session, 
#       "picker_pseudotime_celltype_attribute",
#       choices = character(0), 
#       selected = "")
    
#     updateSelectizeInput(
#       session = session,
#       inputId = "picker_pseudotime_celltype_attribute_values",
#       choices = character(0),
#       selected = "")
    
#     return()
#   }
  
#   selected_attr <- choices[1]
  
#   # 同时更新两个下拉框
#   updateSelectInput(
#     session, 
#     "picker_pseudotime_celltype_attribute",
#     choices = choices, 
#     selected = selected_attr)

  
# }, priority = 1000)


# observe({
# 	shiny::req(obj[["so_filter"]])
# 	shiny::req(input[["picker_pseudotime_celltype_attribute"]])
# 	group_name <- input[["picker_pseudotime_celltype_attribute"]]
# 	print(group_name)
#   choices <- unique(obj[["so_filter"]]@meta.data[, group_name]) %>% sort()
#   updateSelectizeInput(
#     session = session, 
#     inputId = "picker_pseudotime_celltype_attribute_values",
#     choices = choices, 
#     selected = choices[1]
#   )
#   print(choices)
# })