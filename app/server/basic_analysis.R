cellranger_job <- reactiveValues(
  running = FALSE,
  pid = NULL,             # setsid 会话首进程 PID
  status_file = NULL,     # 后台脚本写入的进度文件
  log_file = NULL,
  processed_dir = NULL,   # 完成后供 load_data_dir 使用的 10x 目录
  out_dir = NULL,
  message = "",           # 侧边栏当前显示文字
  error = NULL
)


volumes <- c("App Directory" = getwd(), Home = fs::path_home(), shinyFiles::getVolumes()())





# Writes the metadata of Seurat object to the database.
update_cell_metadata_db <- function(so) {
  if (is.null(so)) return()
  
  meta <- so@meta.data
  
  # 处理重复列名（大小写不敏感）
  col_names_orig <- colnames(meta)
  col_names_lower <- tolower(col_names_orig)
  if (any(duplicated(col_names_lower))) {
    dup_idx <- which(duplicated(col_names_lower))
    for (i in dup_idx) {
      col_names_orig[i] <- paste0(col_names_orig[i], "_", i)
    }
    colnames(meta) <- col_names_orig
    warning("Duplicate column names (case-insensitive) detected. Renamed: ",
            paste(col_names_orig[dup_idx], collapse = ", "))
  }
  
  if ("cell_barcode" %in% colnames(meta)) {
    meta <- modify_column_name(meta, old_name = "cell_barcode", new_name = "cell_barcode_raw")
  }
  meta <- tibble::rownames_to_column(meta, var = "cell_barcode")
  rownames(meta) <- 1:nrow(meta)
  
  if ("id" %in% colnames(meta)) {
    meta <- modify_column_name(meta, old_name = "id", new_name = "id_raw")
  }
  meta <- tibble::rownames_to_column(meta, var = "id")
  
  # 分批写入（覆盖）
  by <- 10000
  if (nrow(meta) < by) {
    dbWriteTable(db_pool, "cell_metadata", meta, overwrite = TRUE)
  } else {
    # 分批写入，先删除旧表再逐批追加
    dbRemoveTable(db_pool, "cell_metadata", fail_if_missing = FALSE)
    for (i in seq(1, nrow(meta), by = by)) {
      dbWriteTable(
        db_pool,
        "cell_metadata",
        meta[i:min(i - 1 + by, nrow(meta)), ],
        append = TRUE
      )
    }
  }

  rv_db_version(rv_db_version() + 1)
}



# # 同步 so_filter 的元数据（使与 so_raw 一致）
# sync_filter_metadata <- function() {
#   if (!is.null(obj$so_raw) && !is.null(obj$so_filter)) {
#   	m1 <- obj[["so_raw"]]@meta.data
#   	m2 <- obj[["so_filter"]]@meta.data
#     common_cells <- intersect(rownames(m1), rownames(m2))
#     m1 <- m1[common_cells, , drop = FALSE]
#     m2 <- m2[common_cells, , drop = FALSE]
#     m <- cbind(m1, m2[, setdiff(colnames(m2), colnames(m1))])
#     obj$so_filter@meta.data <- m
#   }
# }


# 同步 so_raw 的元数据（使与 so_filter 一致）
sync_raw_metadata <- function() {
  if (!is.null(obj$so_raw) && !is.null(obj$so_filter)) {
    m1 <- obj[["so_raw"]]@meta.data
    m2 <- obj[["so_filter"]]@meta.data
    common_cells <- intersect(rownames(m1), rownames(m2))
    m1 <- m1[common_cells, , drop = FALSE]
    m2 <- m2[common_cells, , drop = FALSE]
    m <- cbind(m1, m2[, setdiff(colnames(m2), colnames(m1))])
    obj[["so_raw"]]@meta.data <- m
  }
}






############################
### Load fastq directory ###
############################
shinyFiles::shinyDirChoose(
  input,
  "btn_cellranger_ref",
  roots = volumes,
  session = session,
  restrictions = system.file(package = "base"), 
  allowDirCreate = FALSE
)

cellranger_ref_path <- reactiveVal(NULL)

observeEvent(input[["btn_cellranger_ref"]], {
  ref <- shinyFiles::parseDirPath(volumes, input[["btn_cellranger_ref"]])

  if (length(ref) == 0 || nchar(ref) == 0) {
    return()
  }

  ref <- as.character(ref)

  if (!dir.exists(ref)) {
    showModal(
      modalDialog(
        title = "Error",
        "Selected reference directory does not exist.",
        easyClose = TRUE,
        footer = modalButton("OK")
      )
    )
    return()
  }

  # 可选：校验是不是 Cell Ranger 参考基因组目录
  if (!file.exists(file.path(ref, "reference.json"))) {
    showModal(
      modalDialog(
        title = "Error",
        "reference.json not found. This directory may not be a valid Cell Ranger reference.",
        easyClose = TRUE,
        footer = modalButton("OK")
      )
    )
    return()
  }

  cellranger_ref_path(ref)

  showNotification(
    paste("CellRanger reference set to:", ref),
    type = "message",
    duration = 10
  )
}, ignoreInit = TRUE)


shinyFiles::shinyDirChoose(
	input, 
	"btn_fastq_directory", 
	roots = volumes, 
	session = session, 
	restrictions = system.file(package = "base"), 
	allowDirCreate = TRUE)


observeEvent(input[["btn_fastq_directory"]], {
	if (isTRUE(cellranger_job$running) && is_process_tree_alive(cellranger_job$pid)) {
	  showNotification("CellRanger is still running.", type = "warning"); return()
	}

	# Define the progress update callback function
  update_pb <- function(current, total, current_item) {
    percent <- round(current / total * 100, 0)
    shinyWidgets::updateProgressBar(
    	session = session, 
    	id = "pb_load_data_dir", 
    	value = percent, 
    	title = glue::glue("Processing {current_item}... ({current}/{total})")
    )
  }

	path <- shinyFiles::parseDirPath(volumes, input[["btn_fastq_directory"]])
	shiny::req(nchar(path) > 0)

	sample_dirs <- list.dirs(path, recursive = FALSE)
	
	if (length(sample_dirs) == 0) {
		sample_dirs <- path
	}

	# Check whether there is a fastq.gz file in any subfolder.
	has_fastq <- FALSE
	if (length(sample_dirs) > 0) {
		for (sdir in sample_dirs) {
			fq_files <- list.files(sdir, pattern = "\\.fastq\\.gz$", ignore.case = TRUE)
			if (length(fq_files) > 0) {
				has_fastq <- TRUE
				break
			}
		}
	}

	# If FASTQ is detected, the cellranger count process is called first.
	if (has_fastq) {
		cellranger_ref <- cellranger_ref_path()

		if (is.null(cellranger_ref) ||
      length(cellranger_ref) == 0 ||
      nchar(cellranger_ref) == 0 ||
      !dir.exists(cellranger_ref)) {
			showModal(
		    modalDialog(
		      title = "Error", 
		      "Detected FASTQ files but CellRanger reference genome is not set. Please select a valid reference directory first.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}

		# Create the cellranger output root directory
		cellranger_outdir <- file.path(app_dir, "cellranger_output", basename(path))
		if (dir.exists(cellranger_outdir)) unlink(cellranger_outdir, recursive = TRUE)
		dir.create(cellranger_outdir, recursive = TRUE, showWarnings = FALSE)
		
		# Create a standardized directory for load_data_dir to read (each subdirectory is a 10x matrix).
		processed_dir <- file.path(app_dir, "processed_10x", basename(path))
		if (dir.exists(processed_dir)) unlink(processed_dir, recursive = TRUE)
		dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

		# Write a sample list to a txt file (one sample directory per line)
		samples_file <- file.path(cellranger_outdir, "samples.txt")
		writeLines(sample_dirs, samples_file)

		status_file <- file.path(cellranger_outdir, "status.txt")
		log_file    <- file.path(cellranger_outdir, "cellranger_run.log")
		writeLines("PENDING", status_file)

		script_path <- file.path(cellranger_outdir, "run_cellranger.sh")
		writeLines(sprintf(
		  paste(
		    '#!/bin/bash',
		    'set -uo pipefail',
		    'STATUS_FILE="$1"; REF="$2"; SAMPLES_FILE="$3"; OUTDIR="$4"; PROCESSED_DIR="$5"; CORES="$6"; MEM="$7"',
		    'echo $$ > "%s/pid.txt"',
		    'source /root/miniforge3/etc/profile.d/conda.sh && conda deactivate',
		    'i=0; total=$(wc -l < "$SAMPLES_FILE")',
		    'while IFS= read -r sample_dir; do',
		    '  sample_name=$(basename "$sample_dir")',
		    '  i=$((i+1))',
		    '  echo "RUNNING $i $total $sample_name" > "$STATUS_FILE"',
		    '  sample_workdir="$OUTDIR/$sample_name"; mkdir -p "$sample_workdir"; cd "$sample_workdir" || exit 1',
		    '  cellranger count --id="cellranger_${sample_name}" --transcriptome="$REF" \\',
		    '    --fastqs="$sample_dir" --create-bam false --sample="$sample_name" \\',
		    '    --localcores="$CORES" --localmem="$MEM" --nosecondary > logs.txt 2>&1',
		    '  rc=$?; if [ $rc -ne 0 ]; then echo "ERROR $sample_name $rc" > "$STATUS_FILE"; exit 1; fi',
		    '  matrix_dir="$sample_workdir/cellranger_${sample_name}/outs/filtered_feature_bc_matrix"',
		    '  if [ -d "$matrix_dir" ]; then rm -rf "$PROCESSED_DIR/$sample_name"; ln -s "$matrix_dir" "$PROCESSED_DIR/$sample_name";',
		    '  else echo "ERROR $sample_name matrix_not_found" > "$STATUS_FILE"; exit 1; fi',
		    'done < "$SAMPLES_FILE"',
		    'echo "DONE" > "$STATUS_FILE"',
		    sep = "\n"
		  ),
		  cellranger_outdir  # for pid.txt
		), script_path)

		# Start in the background with setsid and return immediately (without blocking the UI)
    cores_selected <- input[["slider_cores_cellranger"]]
    ram_selected <- input[["slider_ram_cellranger"]]
		launch_cmd <- sprintf(
		  "setsid bash %s %s %s %s %s %s %s %s > %s 2>&1 & echo $!",
		  shQuote(script_path), shQuote(status_file), shQuote(cellranger_ref),
		  shQuote(samples_file), shQuote(cellranger_outdir), shQuote(processed_dir),
		  shQuote(as.character(cores_selected)),
		  shQuote(as.character(ram_selected)), shQuote(log_file)
		)
		print(launch_cmd)
		writeLines(launch_cmd, file.path(cellranger_outdir, "launch_cmd.txt"))
		pid <- as.integer(trimws(system(launch_cmd, intern = TRUE)))

		# Record cellranger task status
		cellranger_job$running <- TRUE
		cellranger_job$pid <- pid
		cellranger_job$status_file <- status_file
		cellranger_job$log_file <- log_file
		cellranger_job$processed_dir <- processed_dir
		cellranger_job$out_dir <- cellranger_outdir
		cellranger_job$error <- NULL
		cellranger_job$message <- "CellRanger started in background..."

		# showNotification("CellRanger count started in background. Progress is shown in the sidebar.", type = "message")

		showModal(
	    modalDialog(
	      title="Message", 
	      "CellRanger count started in background. Progress is shown in the sidebar.", 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )


	} else {
		# showNotification("No FASTQ found", type="warning")
		showModal(
	    modalDialog(
	      title="Error", 
	      "No FASTQ found.", 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
		return()
	}
	

}, ignoreInit = TRUE)



# ------------------------------ Status of Backend of CellRanger -------------------------- #
cellranger_timer <- shiny::reactiveTimer(30000)  # every 30 seconds
observe({
  cellranger_timer()
  if (!isTRUE(cellranger_job$running)) return()

  st <- cellranger_job$status_file
  alive <- is_process_tree_alive(cellranger_job$pid)
  last <- if (file.exists(st)) tail(readLines(st, warn = FALSE), 1) else ""

  if (grepl("^RUNNING", last)) {
    p <- strsplit(last, " ", fixed = TRUE)[[1]]
    cellranger_job$message <- sprintf("Processing %s (%s/%s) ...", p[4], p[2], p[3])
  } else if (grepl("^DONE", last)) {
    cellranger_job$running <- FALSE
    cellranger_job$message <- "CellRanger finished. Click 'Import results' to load."
  } else if (grepl("^ERROR", last)) {
    cellranger_job$running <- FALSE
    cellranger_job$error <- last
    cellranger_job$message <- paste("CellRanger error:", last)
  } else if (!alive) {   # Process disappeared without writing DONE/ERROR: abnormal exit.
    cellranger_job$running <- FALSE
    cellranger_job$error <- "CellRanger exited unexpectedly."
    cellranger_job$message <- cellranger_job$error
  }
})


output[["ui_cellranger_progress_text"]] <- renderUI({
  msg <- cellranger_job$message
  if (is.null(msg) || nchar(msg) == 0) return(NULL)
  col <- if (!is.null(cellranger_job$error)) "#d9534f" else
         if (isTRUE(cellranger_job$running)) "#0275d8" else "#5cb85c"
  tags$div(
    style = paste0("margin-top:8px; padding:6px; font-size:12px; color:", col,
                   "; border:1px solid ", col, "; border-radius:4px; background:#f7f7f7;"),
    icon("circle-info"), msg
  )
})


observeEvent(input[["btn_download_cellranger"]], {
  pdir <- cellranger_job$processed_dir
  if (is.null(pdir) || !dir.exists(pdir)) {
    showNotification("No CellRanger results yet.", type = "warning"); return()
  }
  if (isTRUE(cellranger_job$running)) {
    showNotification("CellRanger still running. Please wait.", type = "warning"); return()
  }
  dl_dir <- file.path(app_dir, "temp_download"); dir.create(dl_dir, showWarnings = FALSE)
  fname <- paste0(basename(pdir), "_10x_results.tar.gz")
  fpath <- file.path(dl_dir, fname)
  # -h 解引用软链接，把真实表达矩阵文件（barcodes/features/matrix）打包
  system2("tar", args = c("-chzf", fpath, "-C", dirname(pdir), basename(pdir)))
  addResourcePath("temp_download", dl_dir)
  shinyjs::runjs(sprintf("window.open('temp_download/%s', '_blank');", fname))
})



import_data_dir <- function(path) {
  update_pb <- function(current, total, current_item) {
    cellranger_job$message <- sprintf("Loading %s ... (%s/%s)", current_item, current, total)
  }
  cellranger_job$message <- "Loading single-cell data..."

  n <- length(list.dirs(path))
	showModal(
    modalDialog(
      shinyWidgets::progressBar(
        id = "pb_load_data_dir", 
        value = 1, 
        total = n, 
        title = "Loading single-cell data...", 
        display_pct = TRUE
      ), 
      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
      footer = NULL
    )
  )

  res <- load_data_dir(path, use_bpcells = TRUE, progress_callback = update_pb)

  shinyWidgets::updateProgressBar(
  	session = session, 
  	id = "pb_load_data_dir", 
  	value = n, 
  	title = "Finished."
  )

	Sys.sleep(1)
	shiny::removeModal()

  update_cell_metadata_db(obj[["so_raw"]])
	obj[["input_data_path"]] <- path
	obj[["species"]] <- res$species
	obj[["so_raw"]] <- res$seurat_object
  cellranger_job$message <- "Finished loading data."
}


observeEvent(input[["btn_import_cellranger"]], {
  pdir <- cellranger_job$processed_dir
  
  if (is.null(pdir) || !dir.exists(pdir)) {
    showNotification("No CellRanger results available yet.", type = "warning"); return()
  }
  if (isTRUE(cellranger_job$running)) {
    showNotification("CellRanger still running. Please wait.", type = "warning"); return()
  }
  import_data_dir(pdir)
}, ignoreInit = TRUE)



###########################
### Load data directory ###
###########################
shinyFiles::shinyDirChoose(
	input, 
	"btn_directory", 
	roots = volumes, 
	session = session, 
	restrictions = system.file(package = "base"), 
	allowDirCreate = TRUE)

observeEvent(input[["btn_directory"]], {
	# Define the progress update callback function
  update_pb <- function(current, total, current_item) {
    percent <- round(current / total * 100, 0)
    shinyWidgets::updateProgressBar(
    	session = session, 
    	id = "pb_load_data_dir", 
    	value = percent, 
    	title = glue::glue("Processing {current_item}... ({current}/{total})")
    )
  }

	path <- shinyFiles::parseDirPath(volumes, input[["btn_directory"]])
	shiny::req(nchar(path) > 0)

	n <- length(list.dirs(path)) - 1

	if (n == 0) {
		n <- 1
	}

	showModal(
    modalDialog(
      shinyWidgets::progressBar(
        id = "pb_load_data_dir", 
        value = 0, 
        total = n, 
        title = "Loading single-cell data...", 
        display_pct = TRUE
      ), 
      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
      footer = NULL
    )
  )
  res <- tryCatch({
  	load_data_dir(
		  path, 
		  use_bpcells = TRUE, 
		  progress_callback = update_pb
		)
  }, error = function(e) {
  	return(e$message)
  })

	if (class(res) == "character") {
		Sys.sleep(0.5)
		shiny::removeModal()
		showModal(
	    modalDialog(
	      title="Error", 
	      res, 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
	  return()
	}

	Sys.sleep(1)
	shiny::removeModal()

	obj[["input_data_path"]] <- path
	obj[["species"]] <- res$species
	obj[["so_raw"]] <- res$seurat_object

	update_cell_metadata_db(obj[["so_raw"]])
}, ignoreInit = TRUE)



######################
### Load data file ###
######################
shinyFiles::shinyFileChoose(input, "btn_file", roots = volumes, session = session)

observeEvent(input[["btn_file"]], {
	shiny::req(!is.null(input[["btn_file"]]) && is.integer(input[["btn_file"]]) == FALSE)
	df <- shinyFiles::parseFilePaths(volumes, input[["btn_file"]])
	path <- df$datapath
	file_extension <- tools::file_ext(path)

	showModal(
	  modalDialog(
	    shinyWidgets::progressBar(
	      id = "pb_load_data_file", 
	      value = 1, 
	      total = 2, 
	      title = "Loading file...", 
	      display_pct = TRUE
	    ), 
	    # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
	    footer = NULL
	  )
	)

	if (file_extension == "qs2") {
		obj[["so_raw"]] <- tryCatch({
			qs2::qs_read(path)
		}, error = function(e) {
			return(e$message)
		})
		if (class(obj[["so_raw"]]) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      obj[["so_raw"]], 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}
	} else if (file_extension == "qs") {
		obj[["so_raw"]] <- tryCatch({
			qs::qread(path)
		}, error = function(e) {
			return(e$message)
		})
		if (class(obj[["so_raw"]]) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      obj[["so_raw"]], 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}
	} else if (file_extension == "RData") {
		obj[["so_raw"]] <- tryCatch({
			get(load(path))
		}, error = function(e) {
			return(e$message)
		})
		if (class(obj[["so_raw"]]) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      obj[["so_raw"]], 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}
	} else if (file_extension == "h5ad") {
		obj[["so_raw"]] <- tryCatch({
			read_h5ad(path)
		}, error = function(e) {
			return(e$message)
		})
		if (class(obj[["so_raw"]]) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      obj[["so_raw"]], 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}
	} else if (file_extension == "csv") {
		counts <- tryCatch({
			read.csv(path, header=TRUE, stringsAsFactors=FALSE)
		}, error = function(e) {
			return(e$message)
		})
		if (class(counts) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      obj[["so_raw"]], 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}

		counts <- sum_genes(counts)
		obj[["so_raw"]] <- Seurat::CreateSeuratObject(counts = counts) # create seurat object
	} else {
		Sys.sleep(0.5)
		shiny::removeModal()
    showModal(
	    modalDialog(
	      title="Error", 
	      glue::glue("Imported file (.{file_extension}) is invalid."), 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
	  return()
	}

  if (attr(class(obj[["so_raw"]]), "package") != "SeuratObject") {
  	Sys.sleep(0.5)
  	shiny::removeModal()
  	showModal(
	    modalDialog(
	      title="Error", 
	      glue::glue("Imported file is not a Seurat object."), 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
  	return()
  }

	update_cell_metadata_db(obj[["so_raw"]])

	obj[["input_data_path"]] <- path
	obj[["species"]] <- determine_species(rownames(obj[["so_raw"]]))

	shinyWidgets::updateProgressBar(
	  session = session, 
	  id = "pb_load_data_file", 
	  value = 2, 
	  total = 2, 
	  title = "Finished."
	)

	Sys.sleep(2)
	shiny::removeModal()

}, ignoreInit = TRUE)



######################
### Save data file ###
######################
shinyFiles::shinyFileSave(
	input, 
	"btn_save", 
	roots = volumes, 
	session = session, 
	restrictions = system.file(package = "base")
)

observe({
	if (is.null(obj[["so_raw"]])) {
		shinyjs::disable(id = "btn_save")
	} else {
		shinyjs::enable(id = "btn_save")
	}
})


observeEvent(input[["btn_save"]], {
	shiny::req(!is.null(input[["btn_save"]]) && is.integer(input[["btn_save"]]) == FALSE)

	df <- shinyFiles::parseSavePath(volumes, input[["btn_save"]])
	path <- df$datapath
	file_extension <- tools::file_ext(path)

	# shiny::req(file_extension)

	if (!is.null(obj[["so_filter"]])) {
		so <- obj[["so_filter"]]
	} else if (!is.null(obj[["so_raw"]])) {
		so <- obj[["so_raw"]]
	}

	showModal(
    modalDialog(
      shinyWidgets::progressBar(
        id = "pb_save_data", 
        value = 1, 
        total = 2, 
        title = glue::glue("Saving Seurat object as {file_extension} file..."), 
        display_pct = TRUE
      ), 
      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
      footer = NULL
    )
  )

	if (file_extension == "qs2") {
		qs2::qs_save(so, file = path)
	} else if (file_extension == "qs") {
		qs::qsave(so, file = path)
	} else if (file_extension == "RData") {
		save(so, file = path)
	} else if (file_extension == "h5ad") {
		res <- tryCatch({
	  	save_h5ad(so, file = path)
	  }, error = function(e) {
	  	return(e$message)
	  })

		if (class(res) == "character") {
			Sys.sleep(0.5)
			shiny::removeModal()
			showModal(
		    modalDialog(
		      title="Error", 
		      res, 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}
	}


	shinyWidgets::updateProgressBar(
  	session = session, 
  	id = "pb_save_data", 
  	value = 2, 
  	total = 2, 
  	title = "Finished."
  )

  Sys.sleep(1)
  removeModal()

  showNotification(
		glue::glue("The file is saved in {path} ({round(as.numeric(object.size(so)) / 1024 / 1024, 2)} MB)."), 
		type = "message", 
		duration = 5
	)

	rm(so)
	rm(df)
})


##########################
### Load cell metadata ###
##########################
shinyFiles::shinyFileChoose(input, "link_load_cell_metadata", roots = volumes, session = session)
observeEvent(input[["link_load_cell_metadata"]], {
  shiny::req(!is.null(input[["link_load_cell_metadata"]]) && is.integer(input[["link_load_cell_metadata"]]) == FALSE)

  if (is.null(obj[["so_raw"]])) {
    showModal(
      modalDialog(
        title = "Error",
        "Please import your single-cell data.",
        size = "m", easyClose = FALSE, fade = TRUE,
        footer = modalButton("OK")
      )
    )
    return()
  }

  so_raw <- obj[["so_raw"]]

  df <- shinyFiles::parseFilePaths(volumes, input[["link_load_cell_metadata"]])
  path <- df$datapath

  old_meta <- so_raw@meta.data
  all_cells <- rownames(old_meta)

  new_meta <- read.table(path, header = TRUE)

  cell_name_key <- find_barcode_column(new_meta)

  if (cell_name_key != "row name") {
    rownames(new_meta) <- new_meta[[cell_name_key]]
    new_meta <- new_meta[, setdiff(colnames(new_meta), cell_name_key), drop = FALSE]
  }

  # Keep only the cells in the file that match so_raw (discard the extra cells in the file).
  new_meta <- new_meta[rownames(new_meta) %in% all_cells, , drop = FALSE]

  # Key step: rearrange all cells according to so_raw, and replenish NA for the missing cells.
  new_meta_full <- new_meta[match(all_cells, rownames(new_meta)), , drop = FALSE]
  rownames(new_meta_full) <- all_cells
  new_meta_full[is.na(rownames(new_meta)[match(all_cells, rownames(new_meta))]), ] <- NA

  # Merge: remove the same column name as the old metadata to prevent column name conflict.
  cols_keep <- setdiff(colnames(new_meta_full), colnames(old_meta))
  combind_meta <- cbind(old_meta, new_meta_full[, cols_keep, drop = FALSE])

  so_raw@meta.data <- combind_meta

  obj[["so_raw"]] <- so_raw

  update_cell_metadata_db(so_raw)
  sync_raw_metadata()
})



#########################
### Add new attribute ###
#########################
rv_text_input <- reactiveVal("")
rv_picker_old_attribute <- reactiveVal()

# Get attribute (reactive value)
new_attributes_show_choices <- reactive({
  if (is.null(obj[["so_raw"]])) {
    return(character(0))
  } else {
  	if (is.null(obj[["so_filter"]])) {
  		return(getCellGroupNames(obj[["so_raw"]]) %>% sort())
  	} else {
  		return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
  	}
  }
})

# observeEvent(new_attributes_show_choices(), {
#   choices <- new_attributes_show_choices()
#   print(choices)

#   # If no attribute is available, disable or empty the selection box.
#   if (length(choices) == 0) {
#     updateSelectInput(
#       session, 
#       "picker_old_attribute",
#       choices = character(0), 
#       selected = "")

#     return()
#   }

#   selected_value <- choices[1]

#   # Update drop-down box
#   updateSelectInput(
#     session, 
#     "picker_old_attribute",
#     choices = choices, 
#     selected = selected_value)

# })

observeEvent(input[["link_add_new_attribute"]], {
	if (is.null(obj[["so_raw"]])) {
		showModal(
	    modalDialog(
	      title="Error", 
	      "Please import your single-cell data.", 
	      size = "m", 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = modalButton("OK")
	    )
	  )
	  return()
	}

	choices <- new_attributes_show_choices()
	if (length(choices) == 0) {
		choices <- NULL
		selected_value <- NULL
	} else {
		selected_value <- choices[1]
	}

	showModal(
    modalDialog(
    	tagList(
    		selectInput(
          inputId = "picker_old_attribute", 
          label = "Select an attribute of cells:", 
          choices = choices,
          selected = selected_value, 
          width = "100%"
        ), 
        textInput(
        	inputId = "text_new_attribute", 
        	label = "Please fill in the name of the new attribute:", 
        	value = rv_text_input()
        ), 
    		rhandsontable::rHandsontableOutput("hot_add_new_attribute")
    	), 
      size = "m", 
      title = "Add new attribute base on old attribute.", 
      easyClose = FALSE, 
      fade = TRUE, 
      footer = tagList(
      	modalButton("Cancel"), 
      	actionButton("btn_add_new_attribute_reset", "Reset", class = "btn-warning"), 
			  actionButton("btn_add_new_attribute_ok", "OK", class = "btn-success")
			)
    )
  )
  
})


observe({
	shiny::req(obj[["so_raw"]], nchar(input[["text_new_attribute"]]) > 0)

	if (is.null(obj[["so_filter"]])) {
		so <- obj[["so_raw"]]
	} else {
		so <- obj[["so_filter"]]
	}

	# initialize obj[["df_add_new_attribute"]]
	if (is.null(obj[["df_add_new_attribute"]])) {
		meta <- so@meta.data
	  attribute_vec_old <- meta[, rv_picker_old_attribute()] %>% unique() %>% gtools::mixedsort()
	  df_to_display <- data.frame(x = attribute_vec_old, y = rep("", length(attribute_vec_old)))
	  colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())
		obj[["df_add_new_attribute"]] <- df_to_display
	}


	rv_text_input(input[["text_new_attribute"]]) # record text_input
	old_picker <- rv_picker_old_attribute()
	rv_picker_old_attribute(input[["picker_old_attribute"]])

	# When the control changes, the table also changes.
	if (!is.null(obj[["df_add_new_attribute"]])) {
		df_to_display <- obj[["df_add_new_attribute"]]
		meta <- so@meta.data

		if (identical(old_picker, rv_picker_old_attribute()) == FALSE) { # picker changes, resetting table
			attribute_vec_old <- meta[, rv_picker_old_attribute()] %>% unique() %>% gtools::mixedsort()
			df_to_display <- data.frame(x = attribute_vec_old, y = rep("", length(attribute_vec_old))) # resetting table
			colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())
		} else {
			colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())
		}
	  
		obj[["df_add_new_attribute"]] <- df_to_display
	}
	
})



output[["hot_add_new_attribute"]] <- rhandsontable::renderRHandsontable({
	shiny::req(nchar(rv_text_input()) > 0)

	col_name <- rv_text_input()

	# print(obj[["df_add_new_attribute"]])


	# create rhandsontable object，allowing editing of cell_type column
  rhandsontable::rhandsontable(
  	obj[["df_add_new_attribute"]], 
  	# width = "100%", 
    # height = 400,
    stretchH = "all",
    rowHeaderWidth = 50, 
    licenseKey = "non-commercial-and-evaluation") %>%
    rhandsontable::hot_col(col_name, 
            type = "text",
            allowInvalid = FALSE,
            placeholder = "") %>%
    rhandsontable::hot_col(rv_picker_old_attribute(), readOnly = TRUE) %>%
    rhandsontable::hot_context_menu(allowRowEdit = FALSE, allowColEdit = FALSE) %>%
    rhandsontable::hot_table(highlightCol = TRUE, highlightRow = TRUE) %>% 
    htmlwidgets::onRender(
      "function(el){
        var hot = this.hot;
        setTimeout(function(){ hot.render(); }, 500);
      }"
    )
  
})


# Listen to table editing events and synchronize to obj[["df_add_new_attribute"]]
observeEvent(input[["hot_add_new_attribute"]], {
  shiny::req(obj[["df_add_new_attribute"]], input[["hot_add_new_attribute"]])

  # Obtaining the edited table data
  edited_data <- rhandsontable::hot_to_r(input[["hot_add_new_attribute"]])

  col_name <- rv_text_input()
  df_to_display <- obj[["df_add_new_attribute"]]
  colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())

  # Update cell_type by cluster matching (assuming the cluster is unique).
  if (!is.null(edited_data) && nrow(edited_data) == nrow(df_to_display)) {
    if (col_name %in% colnames(edited_data)) {
      for (i in 1:nrow(df_to_display)) {
        old_attr <- as.character(df_to_display[, rv_picker_old_attribute()][i])
        matched_row <- which(as.character(edited_data[, rv_picker_old_attribute()]) == old_attr)
        if (length(matched_row) == 1) {
          df_to_display[, col_name][i] <- edited_data[, col_name][matched_row]
        }
      }
    }
  }
  obj[["df_add_new_attribute"]] <- df_to_display
})


observeEvent(input[["btn_add_new_attribute_reset"]], {
	shiny::req(obj[["df_add_new_attribute"]])

	col_name <- rv_text_input()
	df_to_display <- obj[["df_add_new_attribute"]]
	colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())
	df_to_display[, col_name] <- rep("", nrow(df_to_display))
	obj[["df_add_new_attribute"]] <- df_to_display

})



# Monitor whether it is completely filled in, and if it is complete, update the new attribute information into seurat object.
observeEvent(input[["btn_add_new_attribute_ok"]], {
	shiny::removeModal()
	shiny::req(obj[["df_add_new_attribute"]])

	col_name <- rv_text_input()
	df_to_display <- obj[["df_add_new_attribute"]]
	colnames(df_to_display) <- c(rv_picker_old_attribute(), rv_text_input())

	if (col_name %in% colnames(obj[["so_raw"]]@meta.data)) {
		showNotification(
    	"The new column name cannot be duplicate with the column name of meta.data of Seurat object.", 
    	type = "error", 
    	duration = 5)
		return()
	}

	total_old_attribute_value <- nrow(df_to_display)
	new_attribute_value_vec <- df_to_display[, col_name]
	annotated <- sum(nchar(new_attribute_value_vec) > 0)
	
	if (annotated == total_old_attribute_value && total_old_attribute_value > 0) {

    so_raw <- obj[["so_raw"]]
    meta <- so_raw@meta.data
    key_old_attribute <- rv_picker_old_attribute()
    old_attribute_value_vec <- meta[, key_old_attribute] %>% as.character()
    idx <- match(old_attribute_value_vec, df_to_display[, key_old_attribute])
    meta[, col_name] <- new_attribute_value_vec[idx]
    so_raw@meta.data <- meta

    obj[["so_raw"]] <- so_raw

    update_cell_metadata_db(obj[["so_raw"]])
    sync_raw_metadata()


    rm(so_raw)
    rm(meta)
    showNotification(
    	"Finished.", 
    	type = "message", 
    	duration = 3)

  } else if (annotated > 0) {
    showNotification(
    	"Some blanks are still existed. Please continue to complete.", 
    	type = "warning", 
    	duration = 3)
  } else {
    showNotification(
    	"Some blanks are still existed. Please continue to complete.", 
    	type = "warning", 
    	duration = 3)
  }
})



############# test ###############
observe({
	shiny::req(obj[["so_raw"]])
	
	# obj[["genes"]] <- rownames(obj[["so_raw"]]) %>% gtools::mixedsort()

	so <- obj[["so_raw"]]

	#### save original qc info
	so$orig_nCount_RNA    <- so$nCount_RNA
  so$orig_nFeature_RNA  <- so$nFeature_RNA
  so$orig_percent_mito  <- so$percent.mt

  # Save the total number of original cells of each sample (assign the original total number of all cells of the sample to each row of the sample)
  sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(so@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))
  cell_counts <- table(so@meta.data[[sample_attribute]])
  so$orig_cell_count <- as.numeric(cell_counts[as.character(so@meta.data[[sample_attribute]])])

  obj[["so_raw"]] <- so

	if (get_seurat_version(so) == "V5") {
		so <- SeuratObject::JoinLayers(so)
		layer_vec <- names(so[["RNA"]]@layers)
	} else {
		layer_vec <- methods::slotNames(so[["RNA"]])
	}

	if (any(grepl("data", layer_vec))) {
		obj[["so_filter"]] <- so

	}
})


#############
# Data Info #
#############
{
	output[["ui_data_info"]] <- renderUI({
		shiny::req(
			obj[["so_raw"]], 
			obj[["species"]],
			obj[["input_data_path"]]
		)

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("Data Information"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings", 
				    	width = card_sidebar_width, 
				      tagList(
				      	radioButtons(
			            inputId = "radiobutton_data_info", 
			            label = NULL, 
			            choices = c("Data Overview", "Cell Metadata"), 
			            inline = FALSE
			          ), 
			          conditionalPanel(
			          	condition = "input.radiobutton_data_info == 'Cell Metadata'", 
			          	tagList(
			          		numericInput(
					            "cell_metadata_page_size", 
					            "#Rows per page:", 
					            value = 10, 
					            min = 5, 
					            max = 200), 
			          		br(), 
				          	uiOutput("ui_cell_metadata_page_nav")
			          	)
			          	
			          )
							), 
				      position = "right", 
				      open = TRUE, 
				      border = TRUE
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_data_info == 'Data Overview'", 
				    	tableOutput("df_data_overview") %>% shinycssloaders::withSpinner(type = 6)
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_data_info == 'Cell Metadata'", 
				    	tagList(
				    		htmlOutput("cell_metadata_page_info"), 
                br(), 
                DT::dataTableOutput("df_cell_metadata")
				    	) %>% shinycssloaders::withSpinner(type = 6)
				    )
				  )
				)
			)
		)
		return(out)
	})


	output[["df_data_overview"]] <- renderTable(
		rownames = TRUE, 
		colnames = FALSE, 
		striped = TRUE, 
		width = "100%",
		hover = TRUE, 
		bordered = TRUE, {
			sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(obj[["so_raw"]]@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))
			n_sample <- obj[["so_raw"]]@meta.data[, sample_attribute] %>% unique() %>% length()
			n_cell <- ncol(obj[["so_raw"]])
			n_gene <- nrow(obj[["so_raw"]])
			df <- data.frame(
				x = c(obj[["input_data_path"]], obj[["species"]], n_sample, n_cell, n_gene)
			)
			rownames(df) <- c("Data Path", "Species", "Number of Samples", "Number of Cells", "Number of Genes")
			return(df)
	  }
	)


	# reactive values
  current_page_cell_metadata <- reactiveVal(1)
  valid_page_size_cell_metadata <- reactive({
    psize <- input[["cell_metadata_page_size"]]
    if(is.na(psize) || psize < 5) 5 else min(as.integer(psize), 200)
  })
  
  # Calculation of total records
  total_records_cell_metadata <- reactive({
    shiny::req(rv_db_version())
    dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM cell_metadata")$cnt
  })
  

  # query paged data
  get_page_data_cell_metadata <- reactive({
    shiny::req(rv_db_version())
    
    offset_val <- (current_page_cell_metadata() - 1) * valid_page_size_cell_metadata()
    
    page_size <- as.integer(valid_page_size_cell_metadata())
    offset <- as.integer(offset_val)
    query <- "SELECT * FROM cell_metadata LIMIT ? OFFSET ?"
    result <- dbGetQuery(db_pool, query, params = list(page_size, offset))

    rm(query, page_size, offset)
    return(result)
  })
  

  output[["df_cell_metadata"]] <- renderDT({
    shiny::req(get_page_data_cell_metadata())

    df <- get_page_data_cell_metadata()

    res <- DT::datatable(
      df, 
      # fillContainer = TRUE, 
      # filter = "top", 
      options = list(
        # autoWidth = FALSE, 
        serverSide = FALSE, 
        processing = TRUE,
        pageLength = valid_page_size_cell_metadata(),
        dom = 'ftip', 
        ordering = FALSE,      # Disable sorting
        searchHighlight = TRUE, 
        bPaginate = FALSE
      ),
      rownames = FALSE, 
      selection = 'none'
    )

    if ('percent.mt' %in% colnames(df)) {
    	res <- res %>% formatRound('percent.mt', 3)
    } else if ('percent.hb' %in% colnames(df)) {
    	res <- res %>% formatRound('percent.hb', 3)
    } else if ('percent.ribo' %in% colnames(df)) {
    	res <- res %>% formatRound('percent.ribo', 3)
    }

    return(res)

  })
  
  # Paging navigation UI
  output[["ui_cell_metadata_page_nav"]] <- renderUI({
    shiny::req(total_records_cell_metadata())
    total_pages <- ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata())
    
    div(
      class = "btn-group",
      actionButton("cell_metadata_first_page", "Home", class = "btn-sm"),
      actionButton("cell_metadata_prev_page", "Previous", class = "btn-sm"),
      numericInput("cell_metadata_jump_page", NULL, 
                   value = current_page_cell_metadata(), 
                   min = 1, max = total_pages, 
                   width = "100px"),
      actionButton("cell_metadata_next_page", "Next", class = "btn-sm"),
      actionButton("cell_metadata_last_page", "Last", class = "btn-sm")
    )
  })
  
  # logic of paging control
  observeEvent(input[["cell_metadata_first_page"]], current_page_cell_metadata(1))
  observeEvent(input[["cell_metadata_last_page"]], {
    current_page_cell_metadata(ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata()))
  })
  observeEvent(input[["cell_metadata_prev_page"]], {
    if(current_page_cell_metadata() > 1) current_page_cell_metadata(current_page_cell_metadata() - 1)
  })
  observeEvent(input[["cell_metadata_next_page"]], {
    total_pages <- ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata())
    if(current_page_cell_metadata() < total_pages) {
      current_page_cell_metadata(current_page_cell_metadata() + 1)
    }
  })

  observeEvent(input[["cell_metadata_jump_page"]], {
    shiny::req(input[["cell_metadata_jump_page"]])
    total_pages <- ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata())
    current_page_cell_metadata(min(max(1, input[["cell_metadata_jump_page"]]), total_pages))
  })

  # Synchronous page number input box
  observeEvent(current_page_cell_metadata(), {
    updateNumericInput(session, "cell_metadata_jump_page", value = current_page_cell_metadata())
  })
  
  # Display paging information
  output[["cell_metadata_page_info"]] <- renderUI({
    shiny::req(total_records_cell_metadata())
    total_pages <- ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata())
    
    div(
      style = "margin-top: 10px; color: #666;",
      paste(
        "Total:", format(total_records_cell_metadata(), big.mark = ","),
        " |  Current page:", current_page_cell_metadata(), "/", total_pages,
        " |  #Rows per page:", valid_page_size_cell_metadata()
      )
    )
  })
  
  # Reset page number when filter condition or page size changes.
  observeEvent(input[["cell_metadata_page_size"]], {
    current_page_cell_metadata(1)
  })

}





###########################################
########### QC and Normalization ##########
###########################################
{
  observeEvent(input[["btn_run_qc_normalization"]], {
		if (is.null(obj[["so_raw"]])) {
			showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		} else {
			showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_qc_normalization", 
		        value = 0, 
		        total = 4, 
		        title = "Starting to perform qc and normaliztion...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )

			so_raw <- obj[["so_raw"]]

      if (get_seurat_version(so_raw) == "V5") {
        so_raw <- SeuratObject::JoinLayers(so_raw)
        count_mat <- so_raw[["RNA"]]@layers$counts
        seurat_version <- "V5"
      } else {
        so <- so_raw
        count_mat <- so_raw[["RNA"]]@counts
        seurat_version <- "V4"
      }
			
		  cells <- so_raw@meta.data
		  cells[, "expressed_genes"] <- colSums(count_mat > 0)

		  
		  #####################
		  ### Find doublets ###
		  #####################
		  sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(cells), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]
		  shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_qc_normalization", 
	    	value = 1, 
	    	total = 4, 
	    	title = glue::glue("Finding doublets...")
	    )

		  sce <- so2sce(so_raw, seurat_version = seurat_version)
		  sce <- scDblFinder::scDblFinder(sce, samples = cells[, sample_attribute])
		  cells$multiplet_class <- SummarizedExperiment::colData(sce)$scDblFinder.class

		  # Update so@meta.data
		  so_raw@meta.data <- cells

		  #####################
		  ######### QC ########
		  #####################
		  shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_qc_normalization", 
	    	value = 2, 
	    	total = 4, 
	    	title = glue::glue("Running QC...")
	    )

	    ########### Filter genes #########
      num_expressed_cells <- input[["num_expressed_cells"]] %>% as.numeric()
      if (class(count_mat) %in% c("RenameDims", "IterableMatrix")) {
		    res <- BPCells::matrix_stats(count_mat, row_stats="nonzero", col_stats = NULL)
		    v <- res$row_stats["nonzero", ]
		  } else {
		  	v <- Matrix::rowSums(count_mat != 0)
		  }
			genes_to_keep <- rownames(so_raw)[v >= num_expressed_cells]

      # v4
      # count_mat <- so_raw[["RNA"]]@counts
      # v5
      # so_tmp <- SeuratObject::JoinLayers(so_raw)
      # count_mat <- so_tmp[["RNA"]]@layers$counts
      # rm(so_tmp)

      # if (class(count_mat) %in% c("RenameDims", "IterableMatrix")) {
		  #   res <- BPCells::matrix_stats(count_mat, row_stats="nonzero", col_stats = NULL)
		  #   v <- res$row_stats["nonzero", ]
		  # } else {
		  # 	v <- Matrix::rowSums(count_mat != 0)
		  # }
      # genes <- tibble(
      #   gene = rownames(so_raw),
      #   count = Matrix::rowSums(count_mat),
      #   cells = v
      # )
      # genes_filtered <- genes %>% dplyr::filter(cells >= num_expressed_cells)
      # genes_to_keep <- genes_filtered %>% dplyr::pull(gene)

	    coef_of_mad <- input$coef_of_mad
		  min_nCount <- input$min_nCount
		  min_nFeature <- input$min_nFeature

		  nCount_attribute <- find_elements(pattern_vec=c("nCounts_RNA", "nCount_RNA"), table = colnames(cells))[1]
		  # median_nCount <- median(cells[, nCount_attribute])
		  # mad_nCount <- mad(cells[, nCount_attribute])

		  nFeature_attribute <- find_elements(pattern_vec=c("nFeaturess_RNA", "nFeatures_RNA", "nFeature_RNA"), table = colnames(cells))[1]
		  # median_nFeature <- median(cells[, nFeature_attribute])
		  # mad_nFeature <- mad(cells[, nFeature_attribute])

		  percent_mt_attribute <- find_elements(pattern_vec=c("percent_mito", "percent.mt"), table = colnames(cells))[1]
		  # median_percent_MT <- median(cells[, percent_mt_attribute])
		  # mad_percent_MT <- mad(cells[, percent_mt_attribute])

		  # thresholds_nCount <- c(min_nCount, median_nCount + coef_of_mad*mad_nCount)
		  # thresholds_nFeature <- c(min_nFeature, median_nFeature + coef_of_mad*mad_nFeature)
		  # thresholds_percent_mt <- c(min_percent_mt, median_percent_MT + coef_of_mad*mad_percent_MT)

		  # 按样本分别过滤
		  so_list <- list()
	    sample_vec <- gtools::mixedsort(unique(cells[, sample_attribute]))
	    for (i in 1:length(sample_vec)) {
	    	s <- sample_vec[i]
	    	cells_sample <- cells[cells[[sample_attribute]] == s, ]

	    	print(glue::glue("#Cells of {sample_vec[i]} (before QC): {nrow(cells_sample)}"))

	    	# 动态列名 + 样本内阈值
			  nCount_col <- nCount_attribute
			  nFeature_col <- nFeature_attribute
			  mt_col <- percent_mt_attribute
			  
			  median_nCount <- median(cells_sample[[nCount_col]])
			  mad_nCount <- mad(cells_sample[[nCount_col]])
			  thresholds_nCount <- c(min_nCount, median_nCount + coef_of_mad * mad_nCount)
			  
			  median_nFeature <- median(cells_sample[[nFeature_col]])
			  mad_nFeature <- mad(cells_sample[[nFeature_col]])
			  thresholds_nFeature <- c(min_nFeature, median_nFeature + coef_of_mad * mad_nFeature)

			  median_mt <- median(cells_sample[[mt_col]])
			  mad_mt <- mad(cells_sample[[mt_col]])
			  thresholds_mt <- c(-Inf, median_mt + coef_of_mad * mad_mt)

			  num_expressed_genes <- input[["num_expressed_genes"]] %>% as.numeric()
			  cells_keep <- cells_sample %>% 
		  		dplyr::filter(
		  			.data[[nCount_col]] >= thresholds_nCount[1],
			      .data[[nCount_col]] <= thresholds_nCount[2],
			      .data[[nFeature_col]] >= thresholds_nFeature[1],
			      .data[[nFeature_col]] <= thresholds_nFeature[2],
			      .data[[mt_col]] <= thresholds_mt[2], 
			      multiplet_class == "singlet", 
			      expressed_genes >= num_expressed_genes
		  		) %>% 
		  		rownames()
		  	print(glue::glue("#Cells of {sample_vec[i]} (after QC): {length(cells_keep)}"))
		  	so_list[[s]] <- so_raw[genes_to_keep, cells_keep]

	    } # END sample for loop

      if (length(so_list) == 1) {
        so_filter <- so_list[[1]]
      } else {
        so_filter <- merge(so_list[[1]], so_list[2:length(so_list)])
      }
	    


	    # ###### qc stat table #####
		  stats_table <- get_qc_stats(so_raw, so_filter, group.by = sample_attribute)
		  stats_table <- stats_table %>%
			  tibble::column_to_rownames(var = sample_attribute) %>% 
			  t() %>% 
			  as.data.frame() 
		  obj[["df_qc_stat"]] <- stats_table

	    rm(so_list)
	    rm(count_mat)
	    rm(cells)

	    # obj[["genes"]] <- rownames(so_filter) %>% gtools::mixedsort()
		  obj[["so_qc"]] <- so_filter

	    #############################
		  ####### Normalization #######
		  #############################
		  shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_qc_normalization", 
	    	value = 3, 
	    	total = 4, 
	    	title = glue::glue("Running normalization...")
	    )

		  so_filter <- Seurat::NormalizeData(
		  	so_filter, 
		  	normalization.method = input[["picker_normalization_methods"]], 
		  	scale.factor = input[["scale_factor"]] %>% as.numeric())


		  shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_qc_normalization", 
	    	value = 4, 
	    	total = 4, 
	    	title = "Finished."
	    )

	    obj[["so_filter"]] <- so_filter

      # print(ncol(so_filter))
	    update_cell_metadata_db(so_filter)
      rm(so_filter)

      shiny::removeModal()
		}
	})


  output[["ui_qc"]] <- renderUI({
		shiny::req(obj[["so_qc"]])

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("QC Result"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings", 
				    	width = card_sidebar_width, 
				      tagList(
				      	radioButtons(
			            inputId = "radiobutton_qc", 
			            label = NULL, 
			            choices = c("Plot", "Stat Table"), 
			            inline = FALSE
			          ), 
			          conditionalPanel(
			          	condition = "input.radiobutton_qc == 'Plot'", 
			          	tagList(
			          		selectizeInput(
					            inputId = "picker_sample_for_qc", 
					            label = "Select a sample: ", 
					            choices = NULL,
					            selected = NULL
					          ), 
					          br(), 
					          checkboxInput("checkbox_qc_download_figure", "Download figure", FALSE), 
					          conditionalPanel(
			                condition = "input.checkbox_qc_download_figure == true", 
			                tagList(
			                  sliderInput(
			                    inputId = "qc_plot_width",
			                    label = "width:",
			                    min = 1,
			                    max = 40,
			                    value = 8), 
			                  sliderInput(
			                    inputId = "qc_plot_height",
			                    label = "height:",
			                    min = 1,
			                    max = 40,
			                    value = 6), 
			                  selectizeInput(
			                    inputId = "qc_plot_dpi", 
			                    label = "dpi: ", 
			                    choices = c(150, 300, 600),
			                    selected = 300
			                  ), 
			                  radioButtons(
			                    inputId = "radiobutton_qc_plot_file_format", 
			                    label = "Select the download file format:", 
			                    choices = c(".pdf", ".png", ".svg"), 
			                    inline = TRUE
			                  ), 
			                  bs4Dash::tooltip(
			                    actionButton(
			                      "btn_download_qc_plot", 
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
			          )
							), 
				      position = "right", 
				      open = TRUE, 
				      border = TRUE
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_qc == 'Plot'", 
				    	plotOutput("plot_qc")
				    ), 
				    conditionalPanel(
				    	condition = "input.radiobutton_qc == 'Stat Table'", 
				    	DT::dataTableOutput("dt_qc_result")
				    )
				  )
				)
			)
		)
		return(out)
	})
	# outputOptions(output, "ui_qc", suspendWhenHidden = FALSE)


	# 计算 sample attribute 选项的响应式表达式
	sample_attributes_for_qc_plot <- reactive({
	  if (is.null(obj[["so_qc"]])) {
	    return(character(0))
	  } else {
	  	meta <- obj[["so_qc"]]@meta.data
	    sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(meta), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]
	    sample_vec <- meta[, sample_attribute] %>% unique() %>% as.character() %>% gtools::mixedsort()
	    return(sample_vec)
	  }
	})


	observeEvent(sample_attributes_for_qc_plot(), {
	  choices <- sample_attributes_for_qc_plot()
	  
	  if (length(choices) == 0) {
	    updateSelectInput(
	      session, 
	      "picker_sample_for_qc",
	      choices = character(0), 
	      selected = "")
	    
	    return()
	  }
	  
	  updateSelectInput(
	    session, 
	    "picker_sample_for_qc",
	    choices = choices, 
	    selected = choices[1])
	}, priority = 0)

  
	output[["plot_qc"]] <- renderPlot({
		shiny::req(
			obj[["so_raw"]], 
			obj[["so_qc"]], 
			input[["picker_sample_for_qc"]]
		)

		meta <- obj[["so_qc"]]@meta.data
		sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(meta), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]

		p <- plot_sample_qc(
			obj[["so_raw"]], 
			obj[["so_qc"]], 
			sample_id = input[["picker_sample_for_qc"]], 
			group.by = sample_attribute
		)

		obj[["plot_object_qc_metrics"]] <- p

		return(p)
	})

	
	output[["dt_qc_result"]] <- DT::renderDataTable({
		shiny::req(obj[["df_qc_stat"]])
		df <- obj[["df_qc_stat"]]
	  dbl_cols  <- names(df)[sapply(df, is.double)]    # 浮点列
	  DT::datatable(df, extensions = 'Buttons',
	                options = list(pageLength = 15, dom = 'Bfrtip', buttons = c('csv', 'excel')))
	    # DT::formatSignif(columns = dbl_cols, digits = 3)
	})


	observeEvent(input[["btn_download_qc_plot"]], {
	  p <- obj[["plot_object_qc_metrics"]]
	  file_name <- "qc_plot"
	  file_format <- input[["radiobutton_qc_plot_file_format"]]

	  file_name <- paste0(file_name, file_format)
	  file_path <- file.path(figure_dir, file_name)

	  ggsave(
	    file_path,
	    p,
	    height = input[["qc_plot_height"]],
	    width = input[["qc_plot_width"]], 
	    dpi = input[["qc_plot_dpi"]] %>% as.numeric(), 
	    device = cairo_pdf
	  )
	  # dev.off()
	  
	  # Add a temporary directory as a static resource path
	  resource_path <- "temp_figure"
	  addResourcePath(resource_path, dirname(file_path))
	  
	  # Build an accessible URL
	  pdf_url <- paste0(resource_path, "/", file_name)

	  # Open the file in a new tab using JavaScript.
	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
	})
}


##############################################
#################### PCA #####################
##############################################
{
	observeEvent(input[["btn_check_pca_dimensions"]], {
		if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	if (is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please run QC and Normalization.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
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
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else if (("pca" %in% names(obj[["so_filter"]]@reductions)) == FALSE && ("PCA" %in% names(obj[["so_filter"]]@reductions)) == FALSE) {
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run PCA.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else {
				showModal(
			    modalDialog(
			      title="Check PCA Dimensions", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK"), 
			      tagList(
			      	plotOutput("plot_elbowplot"), 
			      	div(
						    style = "margin-top: 15px; padding: 12px 15px; 
						             background-color: #f8f9fa; 
						             border-left: 4px solid #007bff; 
						             border-radius: 4px;
						             font-size: 14px; 
						             line-height: 1.6; 
						             color: #333;",
						    
						    HTML("
						      <strong>Elbow Plot: Principal Component Selection</strong><br><br>
						      This plot displays the standard deviation captured by each principal component (PC) 
						      following PCA dimensionality reduction. The x-axis represents the ranked PCs, and 
						      the y-axis indicates the amount of variance each component explains. The 
						      <em>elbow</em> (inflection point) marks the threshold beyond which additional PCs 
						      contribute only marginal gains in variance. You should select the number of PCs 
						      <em>up to</em> this elbow (e.g., via the <code>dims</code> parameter in 
						      <code>RunUMAP</code>, <code>RunTSNE</code>, or <code>FindNeighbors</code>) to include 
						      the majority of biological signal while minimizing noise. Including too few PCs risks 
						      losing meaningful structure, whereas retaining too many may introduce technical noise 
						      and obscure true cell-type relationships.
						    ")
						  )
			      )
			    )
			  )
			}
  	}
		
	})


	output[["plot_elbowplot"]] <- renderPlot({
		shiny::req(obj[["so_filter"]])

		p <- Seurat::ElbowPlot(
			obj[["so_filter"]], 
			ndims = 100, 
			reduction = "pca"
		)
    return(p)
	})


	observeEvent(input[["btn_run_pca"]], {
		run_pca_flag <- FALSE
		if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	if (is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please run QC and Normalization.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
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
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else {
  			run_pca_flag <- TRUE
  		}
  	}

  	if (run_pca_flag) {
      total_step <- 4
      current_step <- 0
  		showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_pca", 
		        value = 0, 
		        total = 4, 
		        title = "Starting to perform dimensional reduction...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )

	  	so_filter <- obj[["so_filter"]]

	  	if (is.null(obj[["species"]])) {
	  		species <- determine_species(rownames(so_filter))
	  	} else {
	  		species <- obj[["species"]]
	  	}

	  	# -------------------------------------- Find HVGs ------------------------------- #
      current_step <- current_step + 1
	  	shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_pca", 
	    	value = current_step, 
	    	total = total_step, 
	    	title = glue::glue("Finding variable features...")
	    )

	  	so_filter <- Seurat::FindVariableFeatures(
	  		so_filter, 
	  		selection.method = input[["picker_find_variable_features_method"]], 
	  		nfeatures = input[["num_variable_features"]] %>% as.numeric())

	  	# -------------------------------------- Cell Cycle Scoring ------------------------------- #
      if (input[["checkbox_run_cellcyclescoring"]]) {
        total_step <- total_step + 1
        current_step <- current_step + 1
        shinyWidgets::updateProgressBar(
          session = session, 
          id = "pb_pca", 
          value = current_step, 
          total = total_step, 
          title = glue::glue("Running cell-cycle scoring and regression...")
        )

        if (species %in% c("Mouse", "mouse")) {
          s_genes <- convertHumanSymbol2Mouse(cc.genes$s.genes)
          g2m_genes <- convertHumanSymbol2Mouse(cc.genes$g2m.genes)
        } else if (species %in% c("Human", "human")) {
          s_genes <- cc.genes$s.genes
          g2m_genes <- cc.genes$g2m.genes
        }
        so_filter <- Seurat::CellCycleScoring(so_filter, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
      }
	  	


	    # -------------------------------------- Scaling ------------------------------- #
      current_step <- current_step + 1
	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_pca", 
	    	value = current_step, 
	    	total = total_step, 
	    	title = glue::glue("Scaling data...")
	    )

	    so_filter <- Seurat::ScaleData(so_filter, vars.to.regress = c("S.Score", "G2M.Score"), features = Seurat::VariableFeatures(so_filter))
	    # so_filter <- ScaleData(so_filter, features = VariableFeatures(so_filter))


	    # -------------------------------------- PCA ------------------------------- #
      current_step <- current_step + 1
	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_pca", 
	    	value = current_step, 
	    	total = total_step, 
	    	title = glue::glue("Running PCA...")
	    )

	    so_filter <- Seurat::RunPCA(
	    	so_filter, 
	    	features = Seurat::VariableFeatures(object = so_filter), 
	    	npcs = input[["num_pcs"]] %>% as.numeric())


	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_pca", 
	    	value = 5, 
	    	total = 5, 
	    	title = "Finished."
	    )
	    

	    obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
	    rm(so_filter)

      shiny::removeModal()

  	}
		
	})
}


#####################################################
########### Nonlinear Dimensional Reduction #########
#####################################################
{
	output[["slider_ndr_num_dims"]] <- renderUI({
		shiny::req(input[["num_pcs"]])
		npcs <- as.numeric(input[["num_pcs"]])
		sliderInput(
      inputId = "num_dims_ndr",
      label = "Use top x dimensions as input features:",
      min = 5,
      max = npcs,
      value = min(20, npcs), 
      step = 1
    )
	})
	outputOptions(output, "slider_ndr_num_dims", suspendWhenHidden = FALSE)

  observeEvent(input[["btn_run_nonlinear_dimensional_reduction"]], {
  	run_ndr_flag <- FALSE
  	if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	if (get_seurat_version(obj[["so_filter"]]) == "V5") {
			layer_vec <- names(obj[["so_filter"]][["RNA"]]@layers)
		} else {
			layer_vec <- methods::slotNames(obj[["so_filter"]][["RNA"]])
		}

  	if (!is.null(obj[["so_filter"]])) {
  		if (any(grepl("data", layer_vec)) == FALSE) { # no data layer
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run QC and Normalization.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else if (("pca" %in% names(obj[["so_filter"]]@reductions)) == FALSE && ("PCA" %in% names(obj[["so_filter"]]@reductions)) == FALSE) {
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run PCA.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else {
  			run_ndr_flag <- TRUE
  		}
  	} 

  	if (run_ndr_flag) {
  		showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_nonlinear_dimensional_reduction", 
		        value = 0, 
		        total = 4, 
		        title = "Starting to perform dimensional reduction...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )

	  	so_filter <- obj[["so_filter"]]

	    ndr <- input[["picker_nonlinear_dimensional_reduction"]]
	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_nonlinear_dimensional_reduction", 
	    	value = 4, 
	    	total = 5, 
	    	title = glue::glue("Running {ndr}...")
	    )

	    if (ndr == "tSNE") {
	    	so_filter <- Seurat::RunTSNE(
		      so_filter,
		      reduction.name = "tsne",
		      reduction = "pca",
		      dims = 1:as.numeric(input[["num_dims_ndr"]]),
		      n.components = 2
		    )
    	} else if (ndr == "UMAP") {
    		so_filter <- Seurat::RunUMAP(
		      so_filter,
		      reduction.name = "umap",
		      reduction = "pca",
		      dims = 1:as.numeric(input[["num_dims_ndr"]]),
		      n.components = 2
		    )
    	}
	    
	    obj[["nonlinear_dimensional_reduction_selected"]] <- ndr
	    obj[["num_dims_selected_ndr"]] <- as.numeric(input[["num_dims_ndr"]])

	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_nonlinear_dimensional_reduction", 
	    	value = 5, 
	    	total = 5, 
	    	title = "Finished."
	    )
	    

	    obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
	    rm(so_filter)

      shiny::removeModal()

  	}
  })

	
	
}


















############################
##### Data Integration #####
############################
{
	observeEvent(input[["btn_check_batch_effect"]], {
		if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	if (is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please run QC and Normalization.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	ndr_names <- find_umap_tsne_name(names(obj[["so_filter"]]@reductions))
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
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else if (("pca" %in% names(obj[["so_filter"]]@reductions)) == FALSE && ("PCA" %in% names(obj[["so_filter"]]@reductions)) == FALSE) {
				showModal(
			    modalDialog(
			      title="Error", 
			      "Please run dimensional reduction.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			} else if (length(ndr_names) == 0) {
				showModal(
			    modalDialog(
			      title="Error", 
			      "Please run nonlinear dimensional reduction.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			} else {
				showModal(
			    modalDialog(
			      title="Check Batch Effect", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK"), 
			      plotOutput("plot_cell_dimplot_for_batch_effect")
			    )
			  )
			}
  	}

  	
		
	})

	output[["plot_cell_dimplot_for_batch_effect"]] <- renderPlot({
		shiny::req(obj[["so_filter"]])

		p <- myCellDimPlot(
      so = obj[["so_filter"]], 
      group = find_elements(SAMPLE_KEYWORD, table = colnames(obj[["so_filter"]]@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1], 
      reduction = find_umap_tsne_name(names(obj[["so_filter"]]@reductions)), 
      group_colors = NULL
    )
    return(p)
	})



	observeEvent(input[["btn_run_data_integration"]], {
		run_data_integration_flag <- FALSE
  	if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	# if (!is.null(obj[["so_raw"]])) {
  	# 	if (any(grepl("data", names(obj[["so_raw"]][["RNA"]]@layers))) == FALSE) { # no data layer
  	# 		showModal(
		# 	    modalDialog(
		# 	      title="Error", 
		# 	      "Please run QC and Normalization.", 
		# 	      size = "m", 
		# 	      easyClose = FALSE, 
		# 	      fade = TRUE, 
		# 	      footer = modalButton("OK")
		# 	    )
		# 	  )
  	# 	} else {
  	# 		# obj[["so_filter"]] <- obj[["so_raw"]]
  	# 	}
  	# }

  	if (get_seurat_version(obj[["so_filter"]]) == "V5") {
			layer_vec <- names(obj[["so_filter"]][["RNA"]]@layers)
		} else {
			layer_vec <- methods::slotNames(obj[["so_filter"]][["RNA"]])
		}

  	if (!is.null(obj[["so_filter"]])) {
  		if (any(grepl("data", layer_vec)) == FALSE) { # no data layer
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run QC and Normalization.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else if (all(!(c("pca", "PCA") %in% names(obj[["so_filter"]]@reductions)))) {
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run dimensional reduction.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else {
  			run_data_integration_flag <- TRUE
  		}
  	}


  	if (is.null(obj[["nonlinear_dimensional_reduction_selected"]])) {
  		run_data_integration_flag <- FALSE
			showModal(
		    modalDialog(
		      title="Error", 
		      "Please run nonlinear dimensional reduction.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}

  	if (run_data_integration_flag) {
  		showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_data_integration", 
		        value = 0, 
		        total = 2, 
		        title = "Starting to perform data integration...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )
  		so_filter <- obj[["so_filter"]]
			key_sample <- find_elements(SAMPLE_KEYWORD, table = colnames(so_filter@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]
			so_filter <- harmony:::RunHarmony.Seurat(
		    object = so_filter,
		    group.by.vars = key_sample,
		    reduction.use = "pca", 
		    dims.use = NULL,
		    reduction.save = "harmony",
		    project.dim = TRUE)


			ndr <- obj[["nonlinear_dimensional_reduction_selected"]]
			shinyWidgets::updateProgressBar(
				session = session, 
        id = "pb_data_integration", 
        value = 1, 
        total = 2, 
        title = glue::glue("Running {ndr}...")
      )
      if (tolower(ndr) == "tsne") {
      	so_filter <- Seurat::RunTSNE(
	        so_filter,
	        reduction.name = glue::glue('tsne_harmony'),
	        reduction = glue::glue('harmony'),
	        dims = 1:obj[["num_dims_selected_ndr"]],
	        n.components = 2
	      )
      } else if (tolower(ndr) == "umap") {
      	so_filter <- Seurat::RunUMAP(
	        so_filter,
	        reduction.name = glue::glue('umap_harmony'),
	        reduction = glue::glue('harmony'),
	        dims = 1:obj[["num_dims_selected_ndr"]],
	        n.components = 2
	      )
      }
			

			shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_data_integration", 
	    	value = 2, 
	    	total = 2, 
	    	title = "Finished."
	    )

	    obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
	    rm(so_filter)

      shiny::removeModal()
		}
	})
}
















###########################
##### Cell Clustering #####
###########################
{
	output[["slider_clustering_num_dims"]] <- renderUI({
		shiny::req(input[["num_pcs"]])
		npcs <- as.numeric(input[["num_pcs"]])
		sliderInput(
      inputId = "num_dims_clustering",
      label = "Use top x dimensions as input features:",
      min = 5,
      max = npcs,
      value = min(20, npcs), 
      step = 1
    )
	})
	outputOptions(output, "slider_clustering_num_dims", suspendWhenHidden = FALSE)


	# Calculate the responsive expression of the reduction option.
  reduction_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      setdiff(
        names(obj[["so_filter"]]@reductions),
        find_elements(
          pattern_vec = c("umap", "UMAP", "tsne", "tSNE", "TSNE"),
          table = names(obj[["so_filter"]]@reductions)
        )
      )
    }
  })
  
  # 当 reduction_choices 变化时，更新 selectInput 的选项，但保留用户当前选择
  observeEvent(reduction_choices(), {
    new_choices <- reduction_choices()

    # If no reduction is available, disable or empty the selection box.
	  if (length(new_choices) == 0) {
	    updateSelectInput(session, "picker_reduction_method_for_clustering",
	                      choices = character(0), selected = "")
	    return()
	  }

	  # 获取用户当前选中的值
	  current_selected <- input[["picker_reduction_method_for_clustering"]]

	  # 决定新的选中值
	  if (!is.null(current_selected) && current_selected %in% new_choices) {
	    # 用户上次选中的值仍然有效 → 保留
	    selected_value <- current_selected
	  } else {
	    # 上次选中的值无效（或首次加载） → 默认选第一个
	    selected_value <- new_choices[1]
	  }
	  
	  # Update drop-down box：只改变 choices 和 selected，不重建整个控件
	  updateSelectInput(
	  	session, 
	  	"picker_reduction_method_for_clustering",
	    choices = new_choices, 
	    selected = selected_value)

  }, ignoreNULL = FALSE)  # 即使返回 NULL 也触发


  # Calculate the responsive expression of the attribute option
  cell_attributes_clustering_show_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
    }

  })

  observeEvent(cell_attributes_clustering_show_choices(), {
  	choices <- cell_attributes_clustering_show_choices()

  	# If no attribute is available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectInput(
	    	session, 
	    	"picker_cell_dimplot_attribute_for_clustering",
	      choices = character(0), 
	      selected = "")

	    # updateSelectInput(
	    # 	session, 
	    # 	"picker_gene_expression_attribute_for_clustering",
	    #   choices = character(0), 
	    #   selected = "")

	    return()
	  }

	  reduction <- input[["picker_reduction_method_for_clustering"]]
	  resolution <- input[["resolution"]]
	  a <- glue::glue("{reduction}_res.{resolution}")
	  if (a %in% choices) {
	  	selected_value <- a
	  } else if (any(grepl("celltype", choices))) {
	  	selected_value <- find_elements(pattern_vec = "celltype", choices)[1]
	  } else if (any(grepl("_res\\.", choices))) {
	  	selected_value <- find_elements(pattern_vec = "_res\\.", choices)[1]
	  } else {
	  	selected_value <- choices[1]
	  }

  	# Update drop-down box
	  updateSelectInput(
	  	session, 
	  	"picker_cell_dimplot_attribute_for_clustering",
	    choices = choices, 
	    selected = selected_value)

	  # updateSelectInput(
	  # 	session, 
	  # 	"picker_gene_expression_attribute_for_clustering",
	  #   choices = choices, 
	  #   selected = selected_value)
  })


  # Calculate the responsive expression of the reduction option.
  reduction_clustering_show_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      return(names(obj[["so_filter"]]@reductions))
    }
  })

  observeEvent(reduction_clustering_show_choices(), {
  	choices <- reduction_clustering_show_choices()

  	# If no reduction is available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectInput(
	    	session, 
	    	"picker_reduction_method_for_clustering_show",
	      choices = character(0), 
	      selected = "")
	    return()
	  }

  	# Update drop-down box
  	selected <- find_umap_tsne_name(choices)
  	if (length(selected) == 0) {selected <- choices[1]}
	  updateSelectInput(
	  	session, 
	  	"picker_reduction_method_for_clustering_show",
	    choices = choices, 
	    selected = selected)
  })


	observeEvent(input[["btn_run_clustering"]], {
		run_clustering_flag <- FALSE
  	if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	if (get_seurat_version(obj[["so_filter"]]) == "V5") {
			layer_vec <- names(obj[["so_filter"]][["RNA"]]@layers)
		} else {
			layer_vec <- methods::slotNames(obj[["so_filter"]][["RNA"]])
		}

  	if (!is.null(obj[["so_filter"]])) {
  		if (any(grepl("data", layer_vec)) == FALSE) { # no data layer
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run QC and Normalization.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else if (all(!(c("pca", "PCA") %in% names(obj[["so_filter"]]@reductions)))) {
  			showModal(
			    modalDialog(
			      title="Error", 
			      "Please run dimensional reduction.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
  		} else {
  			run_clustering_flag <- TRUE
  		}
  	}


  	if (run_clustering_flag) {
  		showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_clustering", 
		        value = 0, 
		        total = 3, 
		        title = "Starting to cluster cells...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )
			clustering.method <- input[["picker_clustering_method"]]
			if (clustering.method == "Louvain") {
		    algo <- 1
		  } else if (clustering.method == "Leiden") {
		    reticulate::use_python("/root/miniforge3/bin/python3")
		    algo <- 4
		  }
		  reduction <- input[["picker_reduction_method_for_clustering"]]
		  resolution <- input[["resolution"]] %>% as.numeric()
			cluster_ident <- glue::glue("{reduction}_res.{resolution}")

			shinyWidgets::updateProgressBar(
				session = session, 
        id = "pb_clustering", 
        value = 1, 
        total = 2, 
        title = "Finding clusters..."
      )
      so_filter <- obj[["so_filter"]]
	    so_filter <- FindNeighbors(so_filter, reduction = reduction, dims = 1:as.numeric(input[["num_dims_clustering"]])) 
	    so_filter <- FindClusters(so_filter, resolution = resolution, algorithm = algo, cluster.name = cluster_ident)  # 1=Louvain


	    shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_clustering", 
	    	value = 2, 
	    	total = 2, 
	    	title = "Finished."
	    )
	    

	    obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
	    rm(so_filter)

      shiny::removeModal()
	  }
	})


	output[["ui_clustering_cell_dimplot"]] <- renderUI({
		shiny::req(
			obj[["so_filter"]], 
			!is.null(reduction_clustering_show_choices())
		)

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("Cell DimPlot"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings of Plots", 
				    	width = card_sidebar_width, 
				      tagList(
				      	selectInput(
                  inputId = "picker_cell_dimplot_attribute_for_clustering", 
                  label = "Select an attribute of cells:", 
                  choices = NULL,
                  # selected = picker_attributes[[1]][1], 
                  width = "100%"
                ), 
				      	selectInput(
                  inputId = "picker_reduction_method_for_clustering_show", 
                  label = "Reduction:", 
                  choices = NULL, 
                  # selected = find_umap_tsne_name(names(obj[["so_filter"]]@reductions)), 
                  multiple = FALSE, 
                  width = "100%"
                ), 
			          hr(), 
			          checkboxInput("checkbox_cell_dimplot_download_figure", "Download figure", FALSE), 
	              conditionalPanel(
	                condition = "input.checkbox_cell_dimplot_download_figure == true", 
	                tagList(
					          sliderInput(
					            inputId = "cell_dimplot_clustering_width",
					            label = "width:",
					            min = 1,
					            max = 40,
					            value = 8), 
					          sliderInput(
					            inputId = "cell_dimplot_clustering_height",
					            label = "height:",
					            min = 1,
					            max = 40,
					            value = 6), 
					          selectizeInput(
					            inputId = "cell_dimplot_clustering_dpi", 
					            label = "dpi: ", 
					            choices = c(150, 300, 600),
					            selected = 300
					          ), 
					          radioButtons(
					            inputId = "radiobutton_cell_dimplot_clustering_file_format", 
					            label = "Select the download file format:", 
					            choices = c(".pdf", ".png", ".svg"), 
					            inline = TRUE
					          ), 
					          bs4Dash::tooltip(
					            actionButton(
					            	"btn_download_cell_dimplot_clustering", 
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
				    plotOutput("plot_cell_dimplot_for_clustering")
				  )
				)
			)
		)

		return(out)
	})


	output[["plot_cell_dimplot_for_clustering"]] <- renderPlot({
		shiny::req(obj[["so_filter"]])
		shiny::req(all(!(c("pca", "PCA") %in% names(obj[["so_filter"]]@reductions))) == FALSE)

		if (grepl("_res\\.", input[["picker_cell_dimplot_attribute_for_clustering"]]) & !grepl("celltype", input[["picker_cell_dimplot_attribute_for_clustering"]])) {
			first_idx <- 0
		} else if (input[["picker_cell_dimplot_attribute_for_clustering"]] == "seurat_clusters") {
			first_idx <- 0
		} else {
			first_idx <- 1
		}
		p <- myCellDimPlot(
      so = obj[["so_filter"]], 
      group = input[["picker_cell_dimplot_attribute_for_clustering"]], 
      reduction = input[["picker_reduction_method_for_clustering_show"]], 
      legend_text_size = input[["cell_dimplot_clustering_legend_text_size"]], 
      group_colors = NULL, 
      first_idx = first_idx
    )
    obj[["plot_object_cell_dimplot_clustering"]] <- p
    return(p)
	})


	observeEvent(input[["btn_download_cell_dimplot_clustering"]], {
	  p <- obj[["plot_object_cell_dimplot_clustering"]]
	  file_name <- "cell_dimplot"
	  file_format <- input[["radiobutton_cell_dimplot_clustering_file_format"]]

	  # Create figure file
	  file_name <- paste0(file_name, file_format)
	  file_path <- file.path(figure_dir, file_name)
	  
	  # 生成PDF
	  # pdf(pdf_file)
	  ggsave(
	    file_path,
	    p,
	    height = input[["cell_dimplot_clustering_height"]],
	    width = input[["cell_dimplot_clustering_width"]], 
	    dpi = input[["cell_dimplot_clustering_dpi"]] %>% as.numeric(), 
	    device = cairo_pdf
	  )
	  # dev.off()
	  
	  # Add a temporary directory as a static resource path
	  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
	  resource_path <- "temp_figure"
	  addResourcePath(resource_path, dirname(file_path))
	  
	  # Build an accessible URL
	  pdf_url <- paste0(resource_path, "/", file_name)

	  # Open the file in a new tab using JavaScript.
	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
	})

}



#################################################
################## Find Markers #################
#################################################
{
	# Calculate the responsive expression of the attribute option
  find_markers_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
    }

  })

  observeEvent(find_markers_choices(), {
  	choices <- find_markers_choices()

  	# If no attribute is available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectInput(
	    	session, 
	    	"picker_find_markers_attribute",
	      choices = character(0), 
	      selected = "")

	    return()
	  }

  	# Update drop-down box
	  updateSelectInput(
	  	session, 
	  	"picker_find_markers_attribute",
	    choices = choices, 
	    selected = choices[1])

  })

  
	# Update obj[["df_markers_list"] if seurat object saves marker df.
	observe({
		shiny::req(obj[["so_filter"]])
		if (is.null(obj[["so_filter"]]@misc$marker[[input[["picker_find_markers_method"]]]]) == FALSE) {
			key_vec <- names(obj[["so_filter"]]@misc$marker[[input[["picker_find_markers_method"]]]])

			updateSelectInput(
		  	session, 
		  	"picker_marker_attribute",
		    choices = key_vec, 
		    selected = key_vec[1]
		  )

			for (i in 1:length(key_vec)) {
				k <- key_vec[i]
				if (k %in% names(obj[["df_markers_list"]]) == FALSE) {
					obj[["df_markers_list"]][[k]] <- obj[["so_filter"]]@misc$marker[[input[["picker_find_markers_method"]]]][[k]]
				}
			}
		}
	})

	output[["ui_find_markers"]] <- renderUI({
		shiny::req(
		  obj[["df_markers_list"]], 
		  length(obj[["df_markers_list"]]) > 0
		)

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("Gene Markers"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings of Plots", 
				    	width = card_sidebar_width, 
				      tagList(
				      	selectInput(
                  inputId = "picker_marker_attribute", 
                  label = "Group by:", 
                  choices = NULL,
                  # selected = picker_attributes[[1]][1], 
                  width = "100%"
                ), 
				      	hr(), 
			          checkboxInput("checkbox_markers_download_figure", "Download figure", FALSE), 
	              conditionalPanel(
	                condition = "input.checkbox_markers_download_figure == true", 
	                tagList(
				            sliderInput(
				              inputId = "markers_width",
				              label = "width:",
				              min = 1,
				              max = 40,
				              value = 8), 
				            sliderInput(
				              inputId = "markers_height",
				              label = "height:",
				              min = 1,
				              max = 40,
				              value = 6), 
				            selectizeInput(
				              inputId = "markers_dpi", 
				              label = "dpi: ", 
				              choices = c(150, 300, 600),
				              selected = 300), 
				            radioButtons(
				              inputId = "radiobutton_markers_file_format", 
				              label = "Select the download file format:", 
				              choices = c(".pdf", ".png", ".svg"), 
				              inline = TRUE), 
				            bs4Dash::tooltip(
				              actionButton(
				                "btn_download_markers_plot", 
				                "Download", 
				                icon=icon("download"), 
				                style = "margin-bottom: 10px; width: 100%;"
				              ), 
				              title = "Download figure.", 
				              placement = "right"
				            )
				          )
	              ), 
	              checkboxInput("checkbox_markers_download_table", "Download table", FALSE), 
	              conditionalPanel(
	                condition = "input.checkbox_markers_download_table == true", 
	                tagList(
				            radioButtons(
				              inputId = "radiobutton_markers_table_file_format", 
				              label = "Select the download table format:", 
				              choices = c(".csv", ".xlsx"), 
				              inline = TRUE), 
				            bs4Dash::tooltip(
				              actionButton(
				                "btn_download_markers_table", 
				                "Download", 
				                icon=icon("download"), 
				                style = "margin-bottom: 10px; width: 100%;"
				              ), 
				              title = "Download table.", 
				              placement = "right"
				            )
				          )
	              )
							), 
				      position = "right", 
				      open = TRUE, 
				      border = TRUE
				    ), 
				    fluidRow(
				    	column(12, 
				    		tagList(
					    	  plotOutput("plot_marker_dotplot") %>% shinycssloaders::withSpinner(type = 6), 
					    	  DT::dataTableOutput("dt_find_markers_result")
					    	)
				    	)
				    )
				  )
				)
			)
		)

		return(out)
	})


	observeEvent(input[["btn_run_find_markers"]], {
		run_find_markers_flag <- FALSE
		if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
			showModal(
		    modalDialog(
		      title="Error", 
		      "Please import your single-cell data.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
		}

		if (get_seurat_version(obj[["so_filter"]]) == "V5") {
			layer_vec <- names(obj[["so_filter"]][["RNA"]]@layers)
		} else {
			layer_vec <- methods::slotNames(obj[["so_filter"]][["RNA"]])
		}

		if (!is.null(obj[["so_filter"]])) {
			if (any(grepl("data", layer_vec)) == FALSE) { # no data layer
				showModal(
			    modalDialog(
			      title="Error", 
			      "Please run QC and Normalization.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			} else if (all(!(c("pca", "PCA") %in% names(obj[["so_filter"]]@reductions)))) {
				showModal(
			    modalDialog(
			      title="Error", 
			      "Please run dimensional reduction.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			} else {
				run_find_markers_flag <- TRUE
			}
		}


		if (run_find_markers_flag) {
			showModal(
		    modalDialog(
		      shinyWidgets::progressBar(
		        id = "pb_find_markers", 
		        value = 0, 
		        total = 2, 
		        title = "Starting to finding markers...", 
		        display_pct = TRUE
		      ), 
		      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
		      footer = NULL
		    )
		  )
			shinyWidgets::updateProgressBar(
		  	session = session, 
		  	id = "pb_find_markers", 
		  	value = 1, 
		  	total = 2, 
		  	title = "Finding markers for each cluster..."
		  )

			cluster_ident <- input[["picker_find_markers_attribute"]]
			so_filter <- obj[["so_filter"]]
		  if (cluster_ident %in% names(so_filter@misc$marker[[input[["picker_find_markers_method"]]]])) {
		  	Sys.sleep(1)
		  	final_markers_df <- so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[cluster_ident]]
		  	obj[["df_markers_list"]][[cluster_ident]] <- final_markers_df
		  } else {
		    Seurat::Idents(so_filter) <- cluster_ident

		    ################### Debug #####################
		    tmp <- so_filter
		    tmp@commands[["NormalizeData.RNA"]] <- NULL
		    final_markers_df <- myFindAllMarkers(
		    	so = tmp, 
		    	idents = cluster_ident, 
		    	method = input[["picker_find_markers_method"]], 
		    	n_markers_each_cluster = as.numeric(input[["num_markers_per_cluster"]])
		    )
		    rm(tmp)

			  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
			  so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[cluster_ident]] <- final_markers_df

			  obj[["df_markers_list"]][[cluster_ident]] <- final_markers_df
			  obj[["so_filter"]] <- so_filter
			  
			}

		  df_to_display <- final_markers_df %>% 
			  dplyr::select(c("cluster", "gene")) %>% 
			  dplyr::group_by(cluster) %>% 
			  dplyr::slice_head(n = 10) %>% 
			  dplyr::summarise(`Marker Genes` = paste(gene, collapse = ", ")) %>% 
			  dplyr::ungroup() %>% 
			  as.data.frame()
			col_name <- glue::glue("celltype_manual_{cluster_ident}")
			df_to_display[[col_name]] <- ""
			obj[["df_cluster_markers_celltype"]] <- df_to_display

			shinyWidgets::updateProgressBar(
		  	session = session, 
		  	id = "pb_find_markers", 
		  	value = 2, 
		  	total = 2, 
		  	title = "Finished."
		  )
		  Sys.sleep(1)
		  shiny::removeModal()

		}
		
	})


	output[["plot_marker_dotplot"]] <- renderPlot({
		shiny::req(obj[["df_markers_list"]])
		shiny::req(input[["picker_marker_attribute"]] %in% names(obj[["df_markers_list"]]))
		
		if (input[["picker_marker_attribute"]] %in% names(obj[["plot_object_cluster_markers_list"]])) {
			p <- obj[["plot_object_cluster_markers_list"]][[input[["picker_marker_attribute"]]]]
		} else {
			so_filter <- obj[["so_filter"]]
			final_markers_df <- obj[["df_markers_list"]][[input[["picker_marker_attribute"]]]]
			markers <- final_markers_df %>% dplyr::group_by(cluster) %>% slice_head(n = 3) %>% as.data.frame() %>% pull(gene)

	    p <- Seurat::DotPlot(
	    	so_filter, 
	      features = unique(markers), 
	      group.by = input[["picker_marker_attribute"]]
	    ) + 
	    # scale_colour_gradient2(low="blue", mid="white", high="red") + 
	    scale_color_distiller(palette = "Spectral") + 
	    labs(x = NULL, y = NULL) + 
	    # coord_flip() + 
	    RotatedAxis() + 
	    ggtitle(input[["picker_marker_attribute"]]) + 
	    theme(
	    	text = element_text(family = "Arial"), 
	      legend.position = "right", 
	      plot.title = element_text(hjust = 0.5, face = "bold")
	    )

	    obj[["plot_object_cluster_markers_list"]][[input[["picker_marker_attribute"]]]] <- p

	    rm(so_filter)
      rm(final_markers_df)
		}

		obj[["plot_object_marker_dotplot"]] <- p

		return(p)
	})


	output[["dt_find_markers_result"]] <- DT::renderDataTable({
		cluster_ident <- input[["picker_marker_attribute"]]
	  shiny::req(obj[["df_markers_list"]][[cluster_ident]])
	  df <- obj[["df_markers_list"]][[cluster_ident]]
	  dbl_cols  <- names(df)[sapply(df, is.double)]    # find double column
	  DT::datatable(df, filter = "top", extensions = 'Buttons',
	                options = list(dom = 'Bfrtip')) %>%
	    DT::formatSignif(columns = dbl_cols, digits = 3)
	})


	observeEvent(input[["btn_download_markers_plot"]], {
		p <- obj[["plot_object_marker_dotplot"]]
		file_name <- "marker_dotplot"
    file_format <- input[["radiobutton_markers_file_format"]]

	  # Create figure file
	  file_name <- paste0(file_name, file_format)
	  file_path <- file.path(figure_dir, file_name)

	  ggsave(
	    file_path,
	    p,
	    height = input[["markers_height"]],
	    width = input[["markers_width"]], 
	    dpi = input[["markers_dpi"]] %>% as.numeric(), 
	    device = cairo_pdf
	  )
	  # dev.off()
	  
	  # Add a temporary directory as a static resource path
	  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
	  resource_path <- "temp_figure"
	  addResourcePath(resource_path, figure_dir)
	  
	  # Build an accessible URL
	  pdf_url <- file.path(resource_path, file_name)

	  # Open the file in a new tab using JavaScript.
	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
	})


	observeEvent(input[["btn_download_markers_table"]], {
		cluster_ident <- input[["picker_marker_attribute"]]
	  shiny::req(obj[["df_markers_list"]][[cluster_ident]])
	  df <- obj[["df_markers_list"]][[cluster_ident]]

	  file_format <- input[["radiobutton_markers_table_file_format"]]

	  resource_path <- "temp_download"
	  output_dir <- file.path(app_dir, resource_path); dir.create(output_dir, showWarnings = FALSE)
	  addResourcePath(resource_path, output_dir)

	  if (file_format == ".csv") {
	  	output_file <- file.path(output_dir, "markers.csv")
	  	write.csv(df, file = output_file)
	  } else if (file_format == ".xlsx") {
	  	df$cluster <- factor(as.character(df$cluster), levels = gtools::mixedsort(as.character(df$cluster) %>% unique()))
			df_list <- split(df, f = df$cluster)
			output_file <- file.path(output_dir, "markers.xlsx")

			# export as Excel file
			openxlsx::write.xlsx(
			  x = df_list, 
			  file = output_file, 
			  keepNA = TRUE
			)
	  }

	  
	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", file.path(resource_path, basename(output_file))))
	})

}











###############################################
################## Annotation #################
###############################################
{
	# Calculate the responsive expression of the attribute option
  cell_attribute_annotation_choices <- reactive({
    if (is.null(obj[["so_filter"]])) {
      return(character(0))
    } else {
      choices <- colnames(obj[["so_filter"]]@meta.data) %>% gtools::mixedsort()
      # choices <- choices[grepl("_res\\.", choices) & !grepl("celltype", choices)]
      choices <- choices[grepl("_res\\.", choices) | grepl("celltype", choices)]
      return(choices)
    }
  })
  
  # When cell_attribute_annotation_choices changes, the option of selectInput is updated, but the current selection of the user is kept.
  observeEvent(cell_attribute_annotation_choices(), {
  	choices <- cell_attribute_annotation_choices()

  	# If there is no cell_attribute_for_annotation available, disable or empty the selection box.
	  if (length(choices) == 0) {
	    updateSelectInput(
	    	session, 
	    	"picker_cell_attribute_for_annotation",
	      choices = character(0), 
	      selected = "")
	    return()
	  }

	  reduction <- input[["picker_reduction_method_for_clustering"]]
	  resolution <- input[["resolution"]]
	  a <- glue::glue("{reduction}_res.{resolution}")
	  if (a %in% choices) {
	  	selected_value <- a
	  } else if (any(grepl("celltype", choices))) {
	  	selected_value <- find_elements(pattern_vec = "celltype", choices)[1]
	  } else if (any(grepl("_res\\.", choices))) {
	  	selected_value <- find_elements(pattern_vec = "_res\\.", choices)[1]
	  } else {
	  	selected_value <- choices[1]
	  }

	  
  	# Update drop-down box
	  updateSelectInput(
	  	session, 
	  	"picker_cell_attribute_for_annotation",
	    choices = choices, 
	    selected = selected_value)
  }, ignoreNULL = FALSE)


  rv_text_input_2 <- reactiveVal("")
  observe({
  	if (is.null(input[["text_new_column_manual_annotation"]])) {
  		rv_text_input_2(glue::glue("celltype_manual_{input[['picker_cell_attribute_for_annotation']]}"))
  	} else {
  		rv_text_input_2(input[["text_new_column_manual_annotation"]])
  	}
  	
  })


  observeEvent(input[["btn_run_manual_annotation"]], {
  	shiny::req(
  		input[["picker_cell_attribute_for_annotation"]]
  	)

    # col_name initialization
  	col_name <- rv_text_input_2()

  	attribute_annotated <- input[["picker_cell_attribute_for_annotation"]]


  	if (attribute_annotated %in% names(obj[["df_markers_list"]]) == FALSE) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please run finding markers first.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	} 

  	# # 初始化obj[["df_cluster_markers_celltype"]]
  	# if (is.null(obj[["df_cluster_markers_celltype"]])) {
  	# 	print("debug 2")

  	# 	final_markers_df <- obj[["df_markers_list"]][[attribute_annotated]]
		# 	df_to_display <- final_markers_df %>% 
	  # 	  dplyr::select(c("cluster", "gene")) %>% 
	  # 	  dplyr::group_by(cluster) %>% 
	  # 	  dplyr::slice_head(n = 10) %>% 
	  # 	  dplyr::summarise(`Marker Genes` = paste(gene, collapse = ", ")) %>% 
	  # 	  dplyr::ungroup() %>% 
	  # 	  as.data.frame()
	  # 	# col_name <- input[["text_new_column_manual_annotation"]]
	  # 	df_to_display[[col_name]] <- ""
	  # 	obj[["df_cluster_markers_celltype"]] <- df_to_display
	  # 	print(df_to_display)
  	# }
  	
  	final_markers_df <- obj[["df_markers_list"]][[attribute_annotated]]
		df_to_display <- final_markers_df %>% 
  	  dplyr::select(c("cluster", "gene")) %>% 
  	  dplyr::group_by(cluster) %>% 
  	  dplyr::slice_head(n = 10) %>% 
  	  dplyr::summarise(`Marker Genes` = paste(gene, collapse = ", ")) %>% 
  	  dplyr::ungroup() %>% 
  	  as.data.frame()
  	# col_name <- input[["text_new_column_manual_annotation"]]
  	df_to_display[[col_name]] <- ""
  	obj[["df_cluster_markers_celltype"]] <- df_to_display

  	showModal(
	    modalDialog(
	    	tagList(
	    		textInput(
	          inputId = "text_new_column_manual_annotation", 
	          label = "Please fill in the name of the new column:", 
	          value = rv_text_input_2()
	        ), 
	    		rhandsontable::rHandsontableOutput("hot")
	    	), 
	      # size = "l", 
	      # title = tags$p("Please enter cell type in ", tags$code(glue::glue("celltype_manual_{input[['picker_cell_attribute_for_annotation']]}")), " column."), 
	      title = tags$p("Please enter cell types."), 
	      easyClose = FALSE, 
	      fade = TRUE, 
	      footer = tagList(
	      	modalButton("Cancel"), 
	      	actionButton("btn_manual_annotation_reset", "Reset", class = "btn-warning"), 
				  actionButton("btn_manual_annotation_ok", "OK", class = "btn-success")
				)
	    )
	  )
	  
  })


  output[["hot"]] <- rhandsontable::renderRHandsontable({
  	shiny::req(
  		obj[["df_cluster_markers_celltype"]], 
  		nchar(input[["text_new_column_manual_annotation"]]) > 0
  	)

  	df_to_display <- obj[["df_cluster_markers_celltype"]]

  	# print("debug 2")
  	# cat("\n")
  	# print(obj[["df_cluster_markers_celltype"]])

  	col_name <- input[["text_new_column_manual_annotation"]]
  	colnames(df_to_display)[ncol(df_to_display)] <- col_name

  	# 创建rhandsontable对象，允许cell_type列编辑
    rhandsontable::rhandsontable(
    	df_to_display, 
    	width = "100%", 
      # height = 800,
      stretchH = "all",
      rowHeaderWidth = 50, 
      licenseKey = "non-commercial-and-evaluation") %>%
      rhandsontable::hot_col(col_name, 
              type = "text",
              allowInvalid = FALSE,
              placeholder = "") %>%
      rhandsontable::hot_col("cluster", readOnly = TRUE) %>%
      rhandsontable::hot_col("Marker Genes", readOnly = TRUE) %>%
      rhandsontable::hot_context_menu(allowRowEdit = FALSE, allowColEdit = FALSE) %>%
      rhandsontable::hot_table(highlightCol = TRUE, highlightRow = TRUE) %>% 
      htmlwidgets::onRender(
	      "function(el){
	        var hot = this.hot;
	        setTimeout(function(){ hot.render(); }, 500);
	      }"
	    )
  })


  # 监听表格编辑事件，同步到obj[["df_cluster_markers_celltype"]]
  observeEvent(input[["hot"]], {
    shiny::req(
    	obj[["df_cluster_markers_celltype"]], 
    	input[["hot"]], 
    	input[["text_new_column_manual_annotation"]]
    )

    # 获取编辑后的表格数据
    edited_data <- rhandsontable::hot_to_r(input[["hot"]])

    df_to_display <- obj[["df_cluster_markers_celltype"]]

    col_name <- input[["text_new_column_manual_annotation"]]

    colnames(edited_data)[ncol(edited_data)] <- col_name
    colnames(df_to_display)[ncol(df_to_display)] <- col_name

    # 按cluster匹配更新cell_type（假设cluster唯一）
    if (!is.null(edited_data) && nrow(edited_data) == nrow(df_to_display)) {
      if (col_name %in% colnames(edited_data)) {
        for (i in 1:nrow(df_to_display)) {
          cluster_val <- as.character(df_to_display$cluster[i])
          matched_row <- which(as.character(edited_data$cluster) == cluster_val)
          if (length(matched_row) == 1) {
            df_to_display[, col_name][i] <- edited_data[, col_name][matched_row]
          }
        }
      }
    }

    obj[["df_cluster_markers_celltype"]] <- df_to_display

  })


  observeEvent(input[["btn_manual_annotation_reset"]], {
  	shiny::req(obj[["df_cluster_markers_celltype"]])

  	# col_name <- glue::glue("celltype_manual_{input[['picker_cell_attribute_for_annotation']]}")
  	df_to_display <- obj[["df_cluster_markers_celltype"]]
  	# colnames(df_to_display)[ncol(df_to_display)] <- col_name
  	df_to_display[, ncol(df_to_display)] <- rep("", nrow(df_to_display))
  	obj[["df_cluster_markers_celltype"]] <- df_to_display

  })


  # Monitor whether it is complete, and if it is complete, update the celltype information into seurat object.
  observeEvent(input[["btn_manual_annotation_ok"]], {
  	shiny::removeModal()
  	shiny::req(obj[["df_cluster_markers_celltype"]], input[["text_new_column_manual_annotation"]])

  	col_name <- input[["text_new_column_manual_annotation"]]

  	if (col_name %in% colnames(obj[["so_filter"]]@meta.data)) {
  		showNotification(
      	"The new column name cannot be duplicate with the column name of meta.data of Seurat object.", 
      	type = "error", 
      	duration = 5)
  		return()
  	}


  	total_clusters <- nrow(obj[["df_cluster_markers_celltype"]])
  	celltype_vec <- obj[["df_cluster_markers_celltype"]][, col_name]
  	annotated <- sum(nchar(celltype_vec) > 0)
  	if (annotated == total_clusters && total_clusters > 0) {

  		showModal(
		    modalDialog(
		  		shinyWidgets::progressBar(
		        id = "pb_celltype_manual_annotation", 
		        value = 1, 
		        total = 3, 
		        title = "Annotating celltype for each cluster...", 
		        display_pct = TRUE
		      ), 
		      footer = NULL
		    )
		  )

      so_filter <- obj[["so_filter"]]
      meta <- so_filter@meta.data
      key_cluster <- input[['picker_cell_attribute_for_annotation']]
      cluster_vec <- meta[, key_cluster] %>% as.character()
      idx <- match(cluster_vec, obj[["df_cluster_markers_celltype"]][, "cluster"])
      meta[, col_name] <- celltype_vec[idx]
      so_filter@meta.data <- meta

      # find markers for each celltype
      shinyWidgets::updateProgressBar(
				session = session, 
        id = "pb_celltype_manual_annotation", 
        value = 2, 
        total = 3, 
        title = "Finding markers for each celltype..."
      )

      Seurat::Idents(so_filter) <- col_name
      tmp <- so_filter
      tmp@commands[["NormalizeData.RNA"]] <- NULL
      final_markers_df <- myFindAllMarkers(
	    	so = tmp, 
	    	idents = col_name, 
	    	method = input[["picker_find_markers_method"]], 
	    	n_markers_each_cluster = as.numeric(input[["num_markers_per_cluster"]])
	    )
	    rm(tmp)
			
		  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
		  so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[col_name]] <- final_markers_df
		  obj[["df_markers_list"]][[col_name]] <- final_markers_df

		  shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_celltype_manual_annotation", 
	    	value = 3, 
	    	total = 3, 
	    	title = "Finished."
	    )
	    

      obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
      rm(so_filter)
      rm(meta)
      # obj[["df_cluster_markers_celltype"]] <- NULL

      shiny::removeModal()
    } else if (annotated > 0) {
      showNotification(
      	"There are some clusters that have not been annotated. Please continue to complete.", 
      	type = "warning", 
      	duration = 3)
    } else {
      showNotification(
      	"There are some clusters that have not been annotated. Please continue to complete.", 
      	type = "warning", 
      	duration = 3)
    }
  })



  observeEvent(input[["btn_run_automatic_annotation"]], {
  	shiny::req(input[["picker_cell_attribute_for_annotation"]])

  	so_filter <- obj[["so_filter"]]

  	# reduction <- input[["picker_reduction_method_for_clustering"]]
	  # resolution <- input[["resolution"]] %>% as.numeric()
		# cluster_ident <- glue::glue("{reduction}_res.{resolution}")

		attribute_annotated <- input[["picker_cell_attribute_for_annotation"]]

  	if (length(obj[["df_markers_list"]]) == 0) {
  		if (attribute_annotated %in% names(so_filter@misc$marker[[input[["picker_find_markers_method"]]]])) {
	    	final_markers_df <- so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[attribute_annotated]]
	    	obj[["df_markers_list"]][[attribute_annotated]] <- final_markers_df
	    } else {
	    	showModal(
			    modalDialog(
			      title="Error", 
			      "Please run Find Markers.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
	    }
  	}

  	if (attribute_annotated %in% names(obj[["df_markers_list"]]) == FALSE) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please run Find Markers.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	} 

  	llm <- input[["picker_automatic_annotation_llm"]]
  	annotation_type <- input[["radiobtn_auto_annotation_type"]]
  	tissue_name <- input[["text_tissue_name"]]
  	parent_celltype_name <- input[["text_parent_cell_type"]]
  	if (is.null(obj[["species"]])) {
  		species <- determine_species(rownames(so_filter))
  	} else (
  		species <- obj[["species"]]
  	)

  	if (nchar(tissue_name) == 0) {
  		showModal(
		    modalDialog(
		      title="Error", 
		      "Please enter tissue name.", 
		      size = "m", 
		      easyClose = FALSE, 
		      fade = TRUE, 
		      footer = modalButton("OK")
		    )
		  )
		  return()
  	}

  	
	  
	  showModal(
	    modalDialog(
	      shinyWidgets::progressBar(
	        id = "pb_auto_annotation", 
	        value = 0, 
	        total = 3, 
	        title = "Starting to use LLM to annotate cell type...", 
	        display_pct = TRUE
	      ), 
	      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
	      footer = NULL
	    )
	  )

	  final_markers_df <- obj[["df_markers_list"]][[attribute_annotated]]
	  if (annotation_type == "Cell Type") {

	  	shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_auto_annotation", 
	    	value = 1, 
	    	total = 3, 
	    	title = glue::glue("Running LLM ({llm}) for cell type annotation...")
	    )


	  	# ======================== Run LLM ===================== #
	  	if (llm %in% c("gemini-2.5-flash", "doubao-seed-1-6-250615")) {
	  		annotations <- try(my_deepcellseek_celltype(
				  marker_df = final_markers_df,
				  tissuename = tissue_name,  # Providing tissue context is important
				  species = species, 
				  topgenenumber = 10, 
				  model = llm  # Choose any supported model
				))
	  	} else {
	  		if (nchar(input[["text_api_key"]]) == 0) {
		  		showModal(
				    modalDialog(
				      title="Error", 
				      "Please enter API key.", 
				      size = "m", 
				      easyClose = FALSE, 
				      fade = TRUE, 
				      footer = modalButton("OK")
				    )
				  )
				  return()
		  	}

		  	if (LLM_info_list[[llm]][["Provider"]] == "DeepSeek") {
		  		Sys.setenv(DEEPSEEK_API_KEY = input[["text_api_key"]])
		  	} else if (LLM_info_list[[llm]][["Provider"]] == "Kimi") {
		  		Sys.setenv(KIMI_API_KEY = input[["text_api_key"]])
		  	} else if (LLM_info_list[[llm]][["Provider"]] == "Doubao") {
		  		Sys.setenv(DOUBAO_API_KEY = input[["text_api_key"]])
		  	}
	  		
				annotations <- try(my_deepcellseek_llm_celltype(
				  marker_df = final_markers_df,
				  tissuename = tissue_name, 
				  species = species, 
				  topgenenumber = 10, 
				  model = llm
				))
	  	}
	  	
			# ====================== END Run LLM ===================== #

			if (class(annotations) == "try-error") {
				Sys.sleep(0.5)
				shiny::removeModal()
				showModal(
			    modalDialog(
			      title="Error", 
			      "DeepCellSeek API call failed.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			}

	  	col_name <- glue::glue("celltype_{LLM_info_list[[llm]][['label']]}_{input[['picker_cell_attribute_for_annotation']]}")
			df_cluster_markers_celltype <- data.frame(cluster=names(annotations), y=annotations)
			colnames(df_cluster_markers_celltype)[2] <- col_name
			
			
			meta <- so_filter@meta.data
			cluster_ident <- input[['picker_cell_attribute_for_annotation']]
			cluster_vec <- meta[, cluster_ident] %>% as.character()
			idx <- match(cluster_vec, df_cluster_markers_celltype[, "cluster"])
			meta[, col_name] <- df_cluster_markers_celltype[, col_name][idx]
			so_filter@meta.data <- meta


			# Find markers for each celltype
      shinyWidgets::updateProgressBar(
				session = session, 
        id = "pb_auto_annotation", 
        value = 2, 
        total = 3, 
        title = "Finding markers for each celltype..."
      )

      Seurat::Idents(so_filter) <- col_name
      tmp <- so_filter
      tmp@commands[["NormalizeData.RNA"]] <- NULL
      final_markers_df <- myFindAllMarkers(
	    	so = tmp, 
	    	idents = col_name, 
	    	method = input[["picker_find_markers_method"]], 
	    	n_markers_each_cluster = as.numeric(input[["num_markers_per_cluster"]])
	    )
	    rm(tmp)
			# cosg_res <- my_cosg(
		  #   so_filter, 
		  #   groups="all", 
		  #   assay="RNA", 
		  #   layer="data", 
		  #   mu=1, 
		  #   n_genes_user=10)

		  # final_markers_df <- data.frame()
		  # for (ct in colnames(cosg_res$scores)) {
		  #   cosg_ct_scores_df <- data.frame(
		  #     gene = cosg_res$names[, ct], 
		  #     cosgScore = round(cosg_res$scores[, ct], 3), 
		  #     cluster = ct
		  #   )
		  #   rownames(cosg_ct_scores_df) <- NULL
		  #   cosg_ct_scores_df <- cosg_ct_scores_df %>%
		  #     dplyr::mutate(rank_in_cluster = 1:nrow(cosg_ct_scores_df))
		  #   final_markers_df <- rbind(final_markers_df, cosg_ct_scores_df)
		  # }
		  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
		  so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[col_name]] <- final_markers_df
		  obj[["df_markers_list"]][[col_name]] <- final_markers_df

			shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_auto_annotation", 
	    	value = 3, 
	    	total = 3, 
	    	title = "Finished."
	    )
			obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
			rm(so_filter)
	    shiny::removeModal()
	  } else if (annotation_type == "Cell Subtype") {
	  	if (nchar(parent_celltype_name) == 0) {
	  		showModal(
			    modalDialog(
			      title="Error", 
			      "Please enter parent celltype name.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
	  	}

	  	shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_auto_annotation", 
	    	value = 1, 
	    	total = 3, 
	    	title = glue::glue("Running LLM ({llm}) for cell subtype annotation...")
	    )

      # ======================== Run LLM ===================== #
      if (llm %in% c("gemini-2.5-flash", "doubao-seed-1-6-250615")) {
		  	annotations <- try(my_deepcellseek_subcelltype(
				  marker_df = final_markers_df,
				  tissuename = tissue_name,  # Providing tissue context is important
				  celltypename = parent_celltype_name, 
				  species = species, 
				  topgenenumber = 10, 
				  model = llm  # Choose any supported model
				))
		  } else {
		  	if (nchar(input[["text_api_key"]]) == 0) {
		  		showModal(
				    modalDialog(
				      title="Error", 
				      "Please enter API key.", 
				      size = "m", 
				      easyClose = FALSE, 
				      fade = TRUE, 
				      footer = modalButton("OK")
				    )
				  )
				  return()
		  	}

		  	if (LLM_info_list[[llm]][["Provider"]] == "DeepSeek") {
		  		Sys.setenv(DEEPSEEK_API_KEY = input[["text_api_key"]])
		  	} else if (LLM_info_list[[llm]][["Provider"]] == "Kimi") {
		  		Sys.setenv(KIMI_API_KEY = input[["text_api_key"]])
		  	} else if (LLM_info_list[[llm]][["Provider"]] == "Doubao") {
		  		Sys.setenv(DOUBAO_API_KEY = input[["text_api_key"]])
		  	}
	  		
				annotations <- try(my_deepcellseek_llm_subcelltype(
				  marker_df = final_markers_df,
				  tissuename = tissue_name, 
				  celltypename = parent_celltype_name, 
				  species = species, 
				  topgenenumber = 10, 
				  model = llm
				))
		  }

			if (class(annotations) == "try-error") {
				Sys.sleep(0.5)
				shiny::removeModal()
				showModal(
			    modalDialog(
			      title="Error", 
			      "DeepCellSeek API call failed.", 
			      size = "m", 
			      easyClose = FALSE, 
			      fade = TRUE, 
			      footer = modalButton("OK")
			    )
			  )
			  return()
			}

	  	col_name <- glue::glue("celltype_{LLM_info_list[[llm]][['label']]}_{input[['picker_cell_attribute_for_annotation']]}")
			df_cluster_markers_celltype <- data.frame(cluster=names(annotations), y=annotations)
			colnames(df_cluster_markers_celltype)[2] <- col_name
			
			
			meta <- so_filter@meta.data
			cluster_ident <- input[['picker_cell_attribute_for_annotation']]
			cluster_vec <- meta[, cluster_ident] %>% as.character()
			idx <- match(cluster_vec, df_cluster_markers_celltype[, "cluster"])
			meta[, col_name] <- df_cluster_markers_celltype[, col_name][idx]
			so_filter@meta.data <- meta


			# Find markers for each celltype
      shinyWidgets::updateProgressBar(
				session = session, 
        id = "pb_auto_annotation", 
        value = 2, 
        total = 3, 
        title = "Finding markers for each celltype..."
      )

      Seurat::Idents(so_filter) <- col_name
      tmp <- so_filter
      tmp@commands[["NormalizeData.RNA"]] <- NULL
      final_markers_df <- myFindAllMarkers(
	    	so = tmp, 
	    	idents = col_name, 
	    	method = input[["picker_find_markers_method"]], 
	    	n_markers_each_cluster = as.numeric(input[["num_markers_per_cluster"]])
	    )
	    rm(tmp)

		  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
		  so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[col_name]] <- final_markers_df
		  obj[["df_markers_list"]][[col_name]] <- final_markers_df

			shinyWidgets::updateProgressBar(
	    	session = session, 
	    	id = "pb_auto_annotation", 
	    	value = 3, 
	    	total = 3, 
	    	title = "Finished."
	    )
			obj[["so_filter"]] <- so_filter
      update_cell_metadata_db(so_filter)
			rm(so_filter)
	    shiny::removeModal()
	  }

	  obj[["df_cluster_markers_celltype"]] <- df_cluster_markers_celltype
  })


	output[["ui_celltype_annotation"]] <- renderUI({
		shiny::req(
			obj[["df_cluster_markers_celltype"]]
		)

		out <- fluidRow(
			column(12, 
				bslib::card(
				  height = card_height,
				  full_screen = TRUE,
				  bslib::card_header("Celltype Annotation"),
				  bslib::layout_sidebar(
				    fillable = TRUE, 
				    border_radius = TRUE, 
				    sidebar = bslib::sidebar(
				    	title = "Settings", 
				    	width = card_sidebar_width, 
				      tagList(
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
							), 
				      position = "right", 
				      open = TRUE, 
				      border = TRUE
				    ), 
				    DT::dataTableOutput("dt_celltype_annotation_result")
				  )
				)
			)
		)

		return(out)
	})


	output[["dt_celltype_annotation_result"]] <- DT::renderDataTable({
		shiny::req(obj[["df_cluster_markers_celltype"]])
		df <- obj[["df_cluster_markers_celltype"]]
	  DT::datatable(df, 
	  	extensions = 'Buttons',
	    options = list(pageLength = 15, dom = 'Bfrtip', buttons = c('csv', 'excel')))
	})
}





























# output[["ui_data_preprocessing"]] <- renderUI({
# 	out <- fluidPage(
#     titlePanel(
# 	    title = div(
# 	    	"Data Preprocessing", style = "color: #2c3e50; font-weight: bold;"
# 	    )
# 	  ),
#     sidebarLayout(
# 	    sidebarPanel(
# 	    	width = 3, 
# 	    	h4("1.Import single-cell data.", style = "margin-top: 0;"), 
# 	      shinyFiles::shinyDirButton(
# 	      	"btn_directory", 
# 	      	"Folder select", 
# 	      	"Please select a folder"
# 	      ),
# 	      tags$p(),
# 	      shinyFiles::shinyFilesButton(
# 	      	"btn_file", 
# 	      	"File select", 
# 	      	"Please select an R object file", 
# 	      	multiple = FALSE, 
# 	      	viewtype = "detail"
# 	      ), 
# 	      shinyFiles::shinySaveButton(
# 	      	"btn_save", 
# 	      	"Save Seurat Object", 
# 	      	"Save seurat object as...", 
# 	      	filetype = list(qs2="qs2", qs="qs", `Hierarchical Data Format version 5` = "h5ad", `R object` = "RData"), 
# 	      	viewtype = "icon", 
# 	      	disabled = TRUE
# 	      ), 
# 	      hr(), 
# 	      h4("2.QC and normalization.", style = "margin-top: 0;"), 
# 	      actionButton(
# 	      	"btn_qc_settings", 
# 	      	"QC settings", 
# 	      	icon=icon("gear"), 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      ), 
# 	      conditionalPanel(
# 	      	condition = "input.btn_qc_settings%2", 
# 	      	tagList(
# 	      		sliderInput(
# 	            inputId = "min_nCount",
# 	            label = "min_nCount:",
# 	            min = 0,
# 	            max = 100,
# 	            value = 0), 
# 	          sliderInput(
# 	            inputId = "min_nFeature",
# 	            label = "min_nFeature:",
# 	            min = 0,
# 	            max = 100,
# 	            value = 0), 
# 	          sliderInput(
# 	            inputId = "min_percent_mt",
# 	            label = "min_percent_mt:",
# 	            min = 0,
# 	            max = 100,
# 	            value = 0), 
# 	          sliderInput(
# 	            inputId = "coef_of_mad",
# 	            label = "Coefficient of Median Absolute Deviation:",
# 	            min = 0,
# 	            max = 10,
# 	            value = 5), 
# 	          sliderInput(
# 	            inputId = "num_expressed_genes",
# 	            label = "# expressed genes:",
# 	            min = 0,
# 	            max = 100,
# 	            value = 0), 
# 	          sliderInput(
# 	            inputId = "num_expressed_cells",
# 	            label = "# expressed cells:",
# 	            min = 0,
# 	            max = 100,
# 	            value = 0)
# 	      	)
# 	      ), 
# 	      actionButton(
# 	      	"btn_normalization_settings", 
# 	      	"Normalization settings", 
# 	      	icon=icon("gear"), 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      ), 
# 	      conditionalPanel(
# 	      	condition = "input.btn_normalization_settings%2", 
# 	      	tagList(
# 	      		selectizeInput(
# 	            inputId = "picker_normalization_methods", 
# 	            label = "Select a normalization method: ", 
# 	            choices = c("LogNormalize (Seurat)" = "LogNormalize"),
# 	            selected = "LogNormalize (Seurat)"
# 	          ), 
# 	          conditionalPanel(
# 	          	condition = "input.picker_normalization_methods == 'LogNormalize (Seurat)'", 
# 	          	sliderInput(
# 		            inputId = "scale_factor",
# 		            label = "Scale factor:",
# 		            min = 1000,
# 		            max = 20000,
# 		            value = 10000, 
# 		            step = 1000
# 		          )
# 	          )
# 	      	)
# 	      ), 
# 	      actionButton(
# 	      	"btn_run_qc_normalization", 
# 	      	"Run QC and Normalization", 
# 	      	icon=icon("paper-plane"), 
# 	      	class = "btn-success", 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      ), 
# 	      hr(), 
# 	      h4("3.Dimensional reduction.", style = "margin-top: 0;"), 
# 	      actionButton(
# 	      	"btn_dimensional_reduction_settings", 
# 	      	"Settings", 
# 	      	icon=icon("gear"), 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      ), 
# 	      conditionalPanel(
# 	      	condition = "input.btn_dimensional_reduction_settings%2", 
# 	      	tagList(
# 	      		selectizeInput(
# 	            inputId = "picker_find_variable_features_method", 
# 	            label = "Select a method to find variable features:", 
# 	            choices = c("vst"),
# 	            selected = "vst"
# 	          ), 
# 	          sliderInput(
# 	            inputId = "num_variable_features",
# 	            label = "Number of variable features:",
# 	            min = 1000,
# 	            max = 10000,
# 	            value = 3000, 
# 	            step = 1000
# 	          ), 
# 	          sliderInput(
# 	            inputId = "num_pcs",
# 	            label = "Number of PCs:",
# 	            min = 5,
# 	            max = 100,
# 	            value = 50, 
# 	            step = 1
# 	          )
# 	      	)
# 	      ), 
# 	      actionButton(
# 	      	"btn_run_dimensional_reduction", 
# 	      	"Run Dimensional Reduction", 
# 	      	icon=icon("paper-plane"), 
# 	      	class = "btn-success", 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      ), 
# 	      hr(), 
# 	      h4("4.Data integration.", style = "margin-top: 0;"), 
# 	      actionButton(
# 	      	"btn_run_data_integration", 
# 	      	"Run Data Integration", 
# 	      	icon=icon("paper-plane"), 
# 	      	class = "btn-success", 
# 	      	style = "margin-bottom: 10px; width: 100%;"
# 	      )
# 	    ),
# 	    mainPanel(
# 	    	tabsetPanel(
# 	    		id = "tabs_data_preprocessing", 
# 	    		tabPanel(
# 	    			"QC metrics (before QC)", 
# 	    			value = "tab_qc_metrics_before_qc", 
# 	    			uiOutput("ui_tabPanel_qc_metrics_before_qc")
# 	    		), 
# 	    		tabPanel(
# 		  			"Dimensional Reduction", 
# 		  			value = "tab_dimensional_reduction", 
# 		  			uiOutput("ui_tabPanel_dimensional_reduction")
# 		  		)
# 	    	)
# 	    )
# 	  )
#   )

# 	return(out)
# })





# output[["ui_main_cell_clustering_dimplot"]] <- renderUI({
# 	shiny::req(obj[["so_filter"]])
# 	picker_attributes <- get_attributes_picker_content(obj[["so_filter"]], CANDIDATE_GROUP_NAME)
# 	out <- fluidRow(
# 		column(12, 
# 			h2("Cell DimPlot"), 
# 		), 
# 		column(12, 
# 			br(), 
# 			column(6, 
# 				selectInput(
#           inputId = "picker_cell_dimplot_attribute_for_clustering", 
#           label = "Select an attribute of cells:", 
#           choices = picker_attributes,
#           selected = picker_attributes[[1]][1], 
#           width = "100%"
#         )
# 			), 
# 			column(6, 
# 				selectInput(
#           inputId = "picker_reduction_method_for_clustering_show", 
#           label = "Reduction:", 
#           choices = obj[["so_filter"]]@reductions %>% names(), 
#           selected = find_umap_tsne_name(names(obj[["so_filter"]]@reductions)), 
#           multiple=FALSE, 
#           width = "100%"
#         )
# 			)
# 		), 
# 		column(12, 
# 			column(2), 
# 			column(8, 
# 				plotOutput("plot_cell_dimplot_for_clustering")
# 			), 
# 			column(2)
# 		)
# 	)

# 	return(out)
# })



# observeEvent(input[["btn_run_finding_markers"]], {
# 	run_finding_markers_flag <- FALSE
# 	if (is.null(obj[["so_raw"]]) && is.null(obj[["so_filter"]])) {
# 		showModal(
# 	    modalDialog(
# 	      title="Error", 
# 	      "Please import your single-cell data.", 
# 	      size = "m", 
# 	      easyClose = FALSE, 
# 	      fade = TRUE, 
# 	      footer = modalButton("OK")
# 	    )
# 	  )
# 	}

# 	if (!is.null(obj[["so_raw"]])) {
# 		if (any(grepl("data", names(obj[["so_raw"]][["RNA"]]@layers))) == FALSE) { # no data layer
# 			showModal(
# 		    modalDialog(
# 		      title="Error", 
# 		      "Please run QC and Normalization.", 
# 		      size = "m", 
# 		      easyClose = FALSE, 
# 		      fade = TRUE, 
# 		      footer = modalButton("OK")
# 		    )
# 		  )
# 		} else {
# 			# obj[["so_filter"]] <- obj[["so_raw"]]
# 		}
# 	}

# 	if (!is.null(obj[["so_filter"]])) {
# 		if (any(grepl("data", names(obj[["so_filter"]][["RNA"]]@layers))) == FALSE) { # no data layer
# 			showModal(
# 		    modalDialog(
# 		      title="Error", 
# 		      "Please run QC and Normalization.", 
# 		      size = "m", 
# 		      easyClose = FALSE, 
# 		      fade = TRUE, 
# 		      footer = modalButton("OK")
# 		    )
# 		  )
# 		} else if (all(!(c("pca", "PCA") %in% names(obj[["so_filter"]]@reductions)))) {
# 			showModal(
# 		    modalDialog(
# 		      title="Error", 
# 		      "Please run dimensional reduction.", 
# 		      size = "m", 
# 		      easyClose = FALSE, 
# 		      fade = TRUE, 
# 		      footer = modalButton("OK")
# 		    )
# 		  )
# 		} else {
# 			run_finding_markers_flag <- TRUE
# 		}
# 	}


# 	if (run_finding_markers_flag) {
# 		showModal(
# 	    modalDialog(
# 	      shinyWidgets::progressBar(
# 	        id = "pb_finding_markers", 
# 	        value = 0, 
# 	        total = 2, 
# 	        title = "Starting to find markers for each cluster...", 
# 	        display_pct = TRUE
# 	      ), 
# 	      # footer = actionButton("btn_load_data_comfirm", "OK", class = "btn-sm", disabled = TRUE)
# 	      footer = NULL
# 	    )
# 	  )

# 		so_filter <- obj[["so_filter"]]
# 		reduction <- input[["picker_reduction_method_for_clustering"]]
# 	  resolution <- input[["resolution"]] %>% as.numeric()
# 		cluster_ident <- glue::glue("{reduction}_res.{resolution}") %>% as.character()


#     Seurat::Idents(so_filter) <- cluster_ident

#     print(cluster_ident)
#     print(head(so_filter@meta.data))


#     shinyWidgets::updateProgressBar(
#     	session = session, 
#     	id = "pb_finding_markers", 
#     	value = 1, 
#     	total = 2, 
#     	title = "Finding markers..."
#     )
#     cosg_res <- my_cosg(
# 	    so_filter, 
# 	    groups="all", 
# 	    assay="RNA", 
# 	    layer="data", 
# 	    mu=1, 
# 	    n_genes_user=input[["num_markers_per_cluster"]] %>% as.numeric())

# 	  final_markers_df <- data.frame()
# 	  for (cluster in colnames(cosg_res$scores)) {
# 	    cosg_cluster_scores_df <- data.frame(
# 	      gene = cosg_res$names[, cluster], 
# 	      cosgScore = round(cosg_res$scores[, cluster], 3), 
# 	      cluster = cluster
# 	    ) %>% 
# 	    dplyr::mutate(resolution = resolution)

# 	    rownames(cosg_cluster_scores_df) <- NULL

# 	    cosg_cluster_scores_df <- cosg_cluster_scores_df %>%
# 	      dplyr::mutate(rank_in_cluster = 1:nrow(cosg_cluster_scores_df))

# 	    final_markers_df <- rbind(final_markers_df, cosg_cluster_scores_df)
# 	  }
# 	  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)) %>% as.numeric())
# 	  so_filter@misc$marker[[input[["picker_find_markers_method"]]]][[reduction]] <- final_markers_df

# 	  obj[["df_cluster_markers"]] <- final_markers_df

#     markers <- final_markers_df %>% dplyr::group_by(cluster) %>% slice_head(n = 3) %>% as.data.frame() %>% pull(gene)
#     p <- Seurat::DotPlot(so_filter, 
#       features = markers, 
#     ) + 
#     # scale_colour_gradient2(low="blue", mid="white", high="red") + 
#     scale_color_distiller(palette = "Spectral") + 
#     labs(x = NULL, y = NULL) + 
#     # coord_flip() + 
#     RotatedAxis() + 
#     theme(
#       legend.position = "right", 
#       plot.title = element_text(hjust = 0.5, face = "bold")
#     )

#     obj[["plot_object_cluster_markers"]] <- p


#     shinyWidgets::updateProgressBar(
#     	session = session, 
#     	id = "pb_finding_markers", 
#     	value = 2, 
#     	total = 2, 
#     	title = "Finished."
#     )

#     Sys.sleep(1)
#     shiny::removeModal()

#     obj[["so_filter"]] <- so_filter
#     rm(so_filter)
#   }
# })



# output[["plot_qc"]] <- renderPlot({
# 	shiny::req(
# 		obj[["so_raw"]], 
# 		obj[["so_qc"]], 
# 		input[["picker_sample_for_qc"]]
# 	)

# 	meta <- obj[["so_qc"]]@meta.data
# 	sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(meta), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]

#   df_pre <- meta %>%
#     dplyr::select(!!sym(sample_attribute), 
#            nCount = orig_nCount_RNA, 
#            nFeature = orig_nFeature_RNA, 
#            percent_mito = orig_percent_mito) %>%
#     dplyr::mutate(Status = "Pre-QC")
  
#   # 整理过滤后数据
#   df_post <- meta %>%
#     dplyr::select(!!sym(sample_attribute), 
#            nCount = nCount_RNA, 
#            nFeature = nFeature_RNA, 
#            percent_mito = percent.mt) %>%
#     dplyr::mutate(Status = "Post-QC")
  
#   df_plot <- dplyr::bind_rows(df_pre, df_post)

#   plot_metric <- function(data, sample, metric_name, y_label) {
#   	plotData <- data[data[, sample_attribute] == sample, ]
#     ggplot(plotData, aes(x = !!sym(sample_attribute), y = !!sym(metric_name), fill = Status)) +
#       geom_violin(scale = "width", trim = FALSE, 
#                   position = position_dodge(0.9), alpha = 0.7) +
#       geom_boxplot(width = 0.1, position = position_dodge(0.9), 
#                    outlier.shape = NA, outlier.size = 0.3) +
#       scale_fill_manual(values = c("Pre-QC" = "#4dafc4", "Post-QC" = "#e41a1c")) +
#       theme_classic(base_size = 12) +
#       labs(title = metric_name, x = "Sample", y = y_label) +
#       theme(axis.text.x = element_text(angle = 45, hjust = 1),
#             legend.position = "bottom",
#             plot.title = element_text(hjust = 0.5, face = "bold"))
#   }
  
#   p1 <- plot_metric(df_plot, sample = input[["picker_sample_for_qc"]], metric_name = "nCount", "nCount")
#   p2 <- plot_metric(df_plot, sample = input[["picker_sample_for_qc"]], metric_name = "nFeature", "nFeature")
#   p3 <- plot_metric(df_plot, sample = input[["picker_sample_for_qc"]], metric_name = "percent_mito", "Percent Mitochondrial")
  
#   # 将三个指标并排组合 (使用patchwork)
#   combined_plot <- (p1 | p2 | p3) + 
#     plot_annotation(
#       title = "QC Metrics: Pre vs Post Filtering",
#       theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
#     )

#   return(combined_plot)
# })



# #########################
# ### QC plot before qc ###
# #########################
# {

# 	output[["ui_qc_metrics_before_qc"]] <- renderUI({
# 		shiny::req(obj[["so_raw"]])
# 		choices <- find_elements(SAMPLE_KEYWORD, table = colnames(obj[["so_raw"]]@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))
# 		out <- h2("QC metrics per sample (before QC)")
# 		out <- list(out, fluidRow(
# 			column(12, 
# 				plotOutput("plot_qc_metrics_before_qc")
# 			), 
# 			column(1, 
# 				shinyWidgets::dropdown(
# 					tagList(
# 						selectizeInput(
# 	            inputId = "picker_qc_metrics_sample_variable", 
# 	            label = "Select an attribute referenced to samples: ", 
# 	            choices = choices,
# 	            selected = choices[1]), 
# 	          selectizeInput(
# 	            inputId = "picker_qc_metrics_sample_value", 
# 	            label = "Select sample values to display:", 
# 	            choices = NULL, 
# 	            selected = NULL)
# 					), 
# 					size = "xs", 
# 	        width = "300px", 
# 	        icon = shiny::icon("gear", class = "opt"), 
# 	        up = FALSE
# 				)
				
# 			), 
# 			column(1, 
# 				shinyWidgets::dropdown(
# 	        tagList(
# 	          sliderInput(
# 	            inputId = "qc_metrics_before_qc_width",
# 	            label = "width:",
# 	            min = 1,
# 	            max = 40,
# 	            value = 8), 
# 	          sliderInput(
# 	            inputId = "qc_metrics_before_qc_height",
# 	            label = "height:",
# 	            min = 1,
# 	            max = 40,
# 	            value = 6), 
# 	          selectizeInput(
# 	            inputId = "qc_metrics_before_qc_dpi", 
# 	            label = "dpi: ", 
# 	            choices = c(150, 300, 600),
# 	            selected = 300), 
# 	          radioButtons(
# 	            inputId = "radiobutton_qc_metrics_before_qc_file_format", 
# 	            label = "Select the download file format:", 
# 	            choices = c(".pdf", ".png", ".svg"), 
# 	            inline = TRUE), 
# 	          bs4Dash::tooltip(
# 	            actionButton(
# 	            	"btn_download_qc_metrics_before_qc", 
# 	            	"Download", 
# 	            	icon=icon("download"), 
# 	            	style = "margin-bottom: 10px; width: 100%;"
# 	            ), 
# 	            title = "Download figure.", 
# 	            placement = "right"
# 	          )
# 	        ), 
# 	        size = "xs", 
# 	        width = "300px", 
# 	        icon = shiny::icon("download", class = "opt"), 
# 	        up = FALSE
# 	      )
# 	    )
# 		))
# 		return(out)
# 	})


# 	# observeEvent(input[["picker_qc_metrics_sample_variable"]], {
# 	#   shiny::req(obj[["so_raw"]])
# 	#   group_name <- input[["picker_qc_metrics_sample_variable"]]
# 	#   choices <- unique(obj[["so_raw"]]@meta.data[, group_name])
# 	#   print(choices)
# 	#   updateSelectizeInput(
# 	#     session = session, 
# 	#     inputId = "picker_qc_metrics_sample_value",
# 	#     # choices = NULL, 
# 	#     choices = choices, 
# 	#     selected = choices[1]
# 	#   )
# 	# })

# 	observe({
# 		shiny::req(obj[["so_raw"]])
# 		shiny::req(input[["picker_qc_metrics_sample_variable"]])
# 		group_name <- input[["picker_qc_metrics_sample_variable"]]
# 	  choices <- unique(obj[["so_raw"]]@meta.data[, group_name])
# 	  updateSelectizeInput(
# 	    session = session, 
# 	    inputId = "picker_qc_metrics_sample_value",
# 	    # choices = NULL, 
# 	    choices = choices, 
# 	    selected = choices[1]
# 	  )
# 	})


# 	output[["plot_qc_metrics_before_qc"]] <- renderPlot({
# 	  shiny::req(
# 	    obj[["so_raw"]], 
# 	    input[["picker_qc_metrics_sample_variable"]], 
# 	    input[["picker_qc_metrics_sample_value"]]
# 	  )

# 	  sample_variable <- input[["picker_qc_metrics_sample_variable"]]
# 	  sample_value <- input[["picker_qc_metrics_sample_value"]]

# 	  so_raw <- obj[["so_raw"]]
# 	  cells <- so_raw@meta.data

# 	  coef_of_mad <- input[["coef_of_mad"]]
# 	  min_nCount <- input[["min_nCount"]]
# 	  min_nFeature <- input[["min_nFeature"]]
	  
# 	  plotData <- cells[cells[, sample_variable] == sample_value, ]
# 	  flag <- FALSE

# 	  nCount_attribute <- find_elements(pattern_vec=c("nCounts_RNA", "nCount_RNA"), table = colnames(cells))[1]
# 	  nFeature_attribute <- find_elements(pattern_vec=c("nFeaturess_RNA", "nFeatures_RNA", "nFeature_RNA"), table = colnames(cells))[1]
# 	  percent_mt_attribute <- find_elements(pattern_vec=c("percent_mito", "percent.mt"), table = colnames(cells))[1]

# 	  if (!is.na(nCount_attribute) && length(nCount_attribute) > 0) {
# 	  	median_nCount <- median(plotData[, nCount_attribute])
# 	    mad_nCount <- mad(plotData[, nCount_attribute])
# 	    thresholds_nCount <- c(min_nCount, median_nCount + coef_of_mad*mad_nCount)

# 	    if (class(cells[, nCount_attribute]) == "character") {
# 		  	cells[, nCount_attribute] <- as.numeric(cells[, nCount_attribute])
# 		  	flag <- TRUE
# 		  }
# 	  }
	  
#     if (!is.na(nFeature_attribute) && length(nFeature_attribute) > 0) {
# 		  median_nFeature <- median(plotData[, nFeature_attribute])
# 		  mad_nFeature <- mad(plotData[, nFeature_attribute])
# 		  thresholds_nFeature <- c(min_nFeature, median_nFeature + coef_of_mad*mad_nFeature)

# 		  if (class(cells[, nFeature_attribute]) == "character") {
# 		  	cells[, nFeature_attribute] <- as.numeric(cells[, nFeature_attribute])
# 		  	flag <- TRUE
# 		  }
# 		}

# 		if (!is.na(percent_mt_attribute) && length(percent_mt_attribute) > 0) {
# 		  median_percent_MT <- median(plotData[, percent_mt_attribute])
# 		  mad_percent_MT <- mad(plotData[, percent_mt_attribute])
# 		  thresholds_percent_mt <- c(median_percent_MT + coef_of_mad*mad_percent_MT)

# 		  if (class(cells[, percent_mt_attribute]) == "character") {
# 		  	cells[, percent_mt_attribute] <- as.numeric(cells[, percent_mt_attribute])
# 		  	flag <- TRUE
# 		  }
# 		}


# 	  if (flag) {
# 	  	so_raw@meta.data <- cells
# 	    obj[["so_raw"]] <- so_raw
# 	  }
	  
	  
	  
	  

# 	  plot_violin_nCount_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = nCount_attribute, fill = sample_variable)) + 
# 	    geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
# 	    # geom_hline(yintercept = median_nCount, color = 'blue') +
# 	    geom_hline(yintercept = thresholds_nCount, color = 'red') + 
# 	    theme_bw() +
# 	    scale_fill_manual(values = custom_colors_list$discrete) +
# 	    scale_y_log10(labels = scales::comma) +
# 	    labs(
# 	      x = "Number of reads (log10-scale)", 
# 	      y = NULL
# 	      # title = 'Number of reads (before qc)', 
# 	      # subtitle = 'log10-scale'
# 	    ) +
# 	    theme(
# 	      # axis.title.x = element_blank(), 
# 	      # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
# 	      axis.text.x = element_blank(), 
# 	      panel.grid.major.x = element_blank(),
# 	      panel.grid.minor.x = element_blank(),
# 	      legend.position = 'none'
# 	    )


# 	  plot_violin_nFeature_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = nFeature_attribute, fill = sample_variable)) + 
# 	    geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
# 	    # geom_hline(yintercept = median_nFeature, color = 'blue') +
# 	    geom_hline(yintercept = thresholds_nFeature, color = 'red') + 
# 	    theme_bw() +
# 	    scale_fill_manual(values = custom_colors_list$discrete) +
# 	    scale_y_continuous(labels = scales::comma) +
# 	    labs(
# 	      x = "Number of expressed genes", 
# 	      y = NULL
# 	      # title = 'Number of expressed genes (before qc)', 
# 	      # subtitle = 'log10-scale'
# 	    ) + 
# 	    theme(
# 	      # axis.title.x = element_blank(), 
# 	      # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
# 	      axis.text.x = element_blank(), 
# 	      panel.grid.major.x = element_blank(),
# 	      panel.grid.minor.x = element_blank(),
# 	      legend.position = 'none'
# 	    )

# 	  if (!is.na(percent_mt_attribute) && length(percent_mt_attribute) > 0) {
# 	    plot_violin_percent_mt_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = percent_mt_attribute, fill = sample_variable)) + 
# 	      geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
# 	      # geom_hline(yintercept = median_percent_MT, color = 'blue') +
# 	      geom_hline(yintercept = thresholds_percent_mt, color = 'red') + 
# 	      theme_bw() +
# 	      scale_fill_manual(values = custom_colors_list$discrete) +
# 	      scale_y_continuous(labels = scales::comma) +
# 	      labs(
# 	        x = "Percent MT transcripts", 
# 	        y = NULL
# 	        # title = 'Number of expressed genes (before qc)', 
# 	        # subtitle = 'log10-scale'
# 	      ) + 
# 	      theme(
# 	        # axis.title.x = element_blank(), 
# 	        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
# 	        axis.text.x = element_blank(), 
# 	        panel.grid.major.x = element_blank(),
# 	        panel.grid.minor.x = element_blank(),
# 	        legend.position = 'none'
# 	      )
# 	      p <- plot_violin_nCount_before_qc + 
# 	        plot_violin_nFeature_before_qc + 
# 	        plot_violin_percent_mt_before_qc +
# 	        plot_layout(ncol = 3)
# 	      p <- p + patchwork::plot_annotation(
# 	      	title = sample_value, 
# 	      	theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))
# 	  } else {
# 	    p <- plot_violin_nCount_before_qc + 
# 	      plot_violin_nFeature_before_qc + 
# 	      plot_layout(ncol = 2)
# 	    p <- p + patchwork::plot_annotation(
# 	    	title = sample_value, 
# 	    	theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))
# 	  } 
	  
# 	  obj[["plot_object_qc_metrics_before_qc"]] <- p
# 	  return(p)
# 	})


# 	observeEvent(input[["btn_download_qc_metrics_before_qc"]], {
# 	  p <- obj[["plot_object_qc_metrics_before_qc"]]
# 	  file_name <- "qc_metrics_before_qc"
# 	  file_format <- input[["radiobutton_qc_metrics_before_qc_file_format"]]

# 	  # Create figure file
# 	  file_name <- paste0(file_name, file_format)
# 	  file_path <- file.path(figure_dir, file_name)
	  
# 	  # 生成PDF
# 	  # pdf(pdf_file)
# 	  ggsave(
# 	    file_path,
# 	    p,
# 	    height = input[["qc_metrics_before_qc_height"]],
# 	    width = input[["qc_metrics_before_qc_width"]], 
# 	    dpi = input[["qc_metrics_before_qc_dpi"]] %>% as.numeric()
# 	  )
# 	  # dev.off()
	  
# 	  # Add a temporary directory as a static resource path
# 	  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
# 	  resource_path <- "temp_figure"
# 	  addResourcePath(resource_path, dirname(file_path))
	  
# 	  # Build an accessible URL
# 	  pdf_url <- paste0(resource_path, "/", file_name)

# 	  # Open the file in a new tab using JavaScript.
# 	  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
# 	})

# }