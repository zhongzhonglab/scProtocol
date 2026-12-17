# Calculate the responsive expression of the sample attribute option.
sample_attributes_for_infercnv <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
  	meta <- obj[["so_filter"]]@meta.data
    sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(meta), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]
    sample_vec <- meta[, sample_attribute] %>% unique() %>% as.character() %>% gtools::mixedsort()
    return(sample_vec)
  }
})


observeEvent(sample_attributes_for_infercnv(), {
  choices <- sample_attributes_for_infercnv()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_infercnv_attribute_sample",
      choices = character(0), 
      selected = "")
    
    return()
  }
  
  updateSelectInput(
    session, 
    "picker_infercnv_attribute_sample",
    choices = choices, 
    selected = choices[1])
}, priority = 0)


# Evaluates a reactive expression for attribute (reference groups)
cell_attributes_infercnv_for_reference_groups <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
    # print(colnames(obj[["so_filter"]]@meta.data))
    return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
  }

})


observeEvent(cell_attributes_infercnv_for_reference_groups(), {
  choices <- cell_attributes_infercnv_for_reference_groups()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_infercnv_attribute_reference_group",
      choices = character(0), 
      selected = "")
    
    updateSelectizeInput(
      session = session,
      inputId = "picker_infercnv_attribute_reference_group_values",
      choices = character(0),
      selected = "")
    
    return()
  }
  
  selected_attr <- choices[1]
  
  # 1. Update attribute drop-down box
  updateSelectInput(
    session, 
    "picker_infercnv_attribute_reference_group",
    choices = choices, 
    selected = selected_attr)
  
  # 2. Update values directly with selected_attr (instead of reading input)
  attr_values <- unique(obj[["so_filter"]]@meta.data[, selected_attr]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_infercnv_attribute_reference_group_values",
    choices = attr_values, 
    selected = attr_values[1]
  )  
}, priority = 0)


# Separately listen to events where the user manually switches attributes
observeEvent(input[["picker_infercnv_attribute_reference_group"]], {
  shiny::req(obj[["so_filter"]])
  group_name <- input[["picker_infercnv_attribute_reference_group"]]
  
  choices <- unique(obj[["so_filter"]]@meta.data[, group_name]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_infercnv_attribute_reference_group_values",
    choices = choices, 
    selected = choices[1]
  )
}, priority = 0)



output[["text_observation_cell_num_infercnv"]] <- renderText({
  shiny::req(input[["picker_virtual_ko_gene_name"]])
  gene <- input[["picker_virtual_ko_gene_name"]]
  if (is.null(obj[["so_virtual_ko"]])) {
    txt <- "Not available"
    expr <- "Not available"
  } else {
    expr <- Seurat::FetchData(obj[["so_virtual_ko"]], vars = gene) %>% colMeans() %>% unname() %>% round(digits = 3)
    txt <- ncol(obj[["so_virtual_ko"]])
  }
  paste0("Number of cells: ", txt, "\nAverage expression of ", gene, ": ", expr)
})


observeEvent(input[["btn_run_infercnv"]], {
  shiny::req(obj[["so_filter"]])
  
  run_infercnv_flag <- TRUE
  warning_msgs <- c()


  if (run_infercnv_flag) {
    so_filter <- obj[["so_filter"]]
    sample_selected <- input[["picker_infercnv_attribute_sample"]]
    ref_group_name <- input[["picker_infercnv_attribute_reference_group"]]
    ref_group_values <- input[["picker_infercnv_attribute_reference_group_values"]]

    showModal(
      modalDialog(
        shinyWidgets::progressBar(
          id = "pb_infercnv_submit", 
          value = 1, 
          total = 2, 
          title = glue::glue("Running inferCNV for sample {sample_selected}..."), 
          display_pct = TRUE
        ), 
        footer = NULL
      )
    )

    # Get sample subset
    sample_attribute <- find_elements(SAMPLE_KEYWORD, 
      table = colnames(so_filter@meta.data), 
      exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))[1]
    Seurat::Idents(so_filter) <- sample_attribute
    so_sample <- subset(so_filter, idents = sample_selected, invert = FALSE)

    meta_data <- so_sample@meta.data %>%
      dplyr::mutate(type_cnv = dplyr::case_when(
        !!sym(ref_group_name) %in% ref_group_values ~ "References",  # References cells
        TRUE ~ "Observations"  # Observations cells
      ))

    
    # Get cell names
    observations_cells <- meta_data %>% dplyr::filter(type_cnv == "Observations") %>% rownames()
    references_cells <- meta_data %>% dplyr::filter(type_cnv == "References") %>% rownames()


    # downsampling observations cells
    pct <- as.numeric(input[["slider_downsample_pct_infercnv"]]) / 100
    observations_sample <- sample(observations_cells, length(observations_cells) * pct, replace = FALSE)


    # combind
    selected_cells <- c(observations_sample, references_cells)

    # Create new seurat object (so_infercnv)
    so_infercnv <- subset(so_sample, cells = selected_cells)
    # saveRDS(so_infercnv, file = "./test.rds")
    # so_infercnv <- SeuratObject::JoinLayers(so_infercnv)
    
    cellAnnota <- subset(so_infercnv@meta.data, select = ref_group_name)
    

    #### Debug ###
    cellAnnota <- cellAnnota %>% dplyr::filter(!!sym(ref_group_name) %in% names(table(cellAnnota[, ref_group_name])[table(cellAnnota[, ref_group_name]) > 1]))
    exprMatrix <- as.matrix(Seurat::GetAssayData(so_infercnv[, rownames(cellAnnota)], layer = 'counts'))

    ref_group_values <- ref_group_values[ref_group_values %in% unique(cellAnnota[[1]])]

    # gene order file
    if (is.null(obj[["species"]])) {
      species <- determine_species(rownames(so_infercnv))
    } else {
      species <- obj[["species"]]
    }
    if (species %in% c("Mouse", "mouse")) {
      gene_order_file <- file.path("extdata", "gene_order_mouse.txt")
    } else if (species %in% c("Human", "human")) {
      gene_order_file <- file.path("extdata", "gene_order_human.txt")
    }
    gene_order_df <- read.table(gene_order_file, header = FALSE, row.names = 1)


    infercnv_obj <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = exprMatrix,
      annotations_file = cellAnnota,
      delim = "\t",
      gene_order_file= gene_order_df,
      ref_group_names = ref_group_values)

    # saveRDS(infercnv_obj, file = file.path(infercnv_output_dir, paste0("infercnv_obj", "_", sample_selected)))

    output_format <- input[["radiobutton_output_format_infercnv"]]

    # infercnv_obj <- infercnv::run(
    #   infercnv_obj,
    #   cutoff = as.numeric(input[["slider_cutoff_infercnv"]]),  # 10X data recommended 0.1, Smart-seq recommended 1.
    #   out_dir = infercnv_output_dir,
    #   cluster_by_groups = TRUE,   # 是否按照组分类再聚类
    #   hclust_method = "ward.D2", 
    #   analysis_mode = "subclusters", 
    #   plot_steps = FALSE, 
    #   HMM = as.logical(input[["radiobutton_hmm_infercnv"]]), 
    #   denoise = TRUE, 
    #   write_expr_matrix = FALSE, 
    #   output_format = output_format, # or "pdf"
    #   png_res = as.numeric(input[["png_dpi_infercnv"]]), 
    #   num_threads = floor(as.numeric(parallel::detectCores() / 4))
    # )


    infercnv_obj <- tryCatch({infercnv::run(
      infercnv_obj,
      cutoff = as.numeric(input[["slider_cutoff_infercnv"]]),  # 10X data recommended 0.1, Smart-seq recommended 1.
      out_dir = infercnv_output_dir,
      cluster_by_groups = TRUE,   # 是否按照组分类再聚类
      hclust_method = "ward.D2", 
      analysis_mode = "subclusters", 
      plot_steps = FALSE, 
      HMM = as.logical(input[["radiobutton_hmm_infercnv"]]), 
      denoise = TRUE, 
      write_expr_matrix = FALSE, 
      output_format = output_format, # or "pdf"
      png_res = as.numeric(input[["png_dpi_infercnv"]]), 
      resume_mode = FALSE, 
      save_rds = FALSE, 
      save_final_rds = FALSE, 
      num_threads = floor(as.numeric(parallel::detectCores() / 4))
    )}, error = function(e) {
      return(e$message)
    })

    if (class(infercnv_obj) == "character" && length(infercnv_obj) == 1) {
      Sys.sleep(0.5)
      shiny::removeModal()
      showModal(
        modalDialog(
          title="Error", 
          infercnv_obj, 
          size = "m", 
          easyClose = FALSE, 
          fade = TRUE, 
          footer = modalButton("OK")
        )
      )
      return()
    }

    saveRDS(infercnv_obj, file = file.path(infercnv_output_dir, paste0("infercnv_obj", "_", sample_selected)))

    infercnv::plot_cnv(
      infercnv_obj,
      out_dir = infercnv_output_dir,
      title = glue::glue("{sample_selected}"), 
      cluster_by_groups = TRUE,
      output_format = output_format,
      png_res = as.numeric(input[["png_dpi_infercnv"]])
    )

    fs::file_move(
      file.path(infercnv_output_dir, glue::glue("infercnv.{output_format}")), 
      file.path(infercnv_output_dir, paste0("infercnv", "_", sample_selected, ".", output_format))
    )

    if (file.exists(file.path(infercnv_output_dir, glue::glue("infercnv_subclusters.{output_format}")))) {
      fs::file_move(
        file.path(infercnv_output_dir, glue::glue("infercnv_subclusters.{output_format}")), 
        file.path(infercnv_output_dir, paste0("infercnv_subclusters", "_", sample_selected, ".", output_format))
      )
    }
    if (file.exists(file.path(infercnv_output_dir, glue::glue("infercnv.preliminary.{output_format}")))) {
      fs::file_move(
        file.path(infercnv_output_dir, glue::glue("infercnv.preliminary.{output_format}")), 
        file.path(infercnv_output_dir, paste0("infercnv.preliminary", "_", sample_selected, ".", output_format))
      )
    }

    obj[["infercnv_output_file"]] <- file.path(infercnv_output_dir, paste0("infercnv", "_", sample_selected, ".", output_format))

    if (length(warning_msgs) > 0) {
      shiny::removeModal()
      showModal(
        modalDialog(
          title = "Warning",
          paste(warning_msgs, collapse = "\n"),
          size = "m",
          easyClose = FALSE,
          fade = TRUE,
          footer = modalButton("OK")
        )
      )
    } else {
      shinyWidgets::updateProgressBar(
        session = session,
        id = "pb_infercnv_submit",
        value = 2,
        total = 2,
        title = "Finished."
      )

      Sys.sleep(1)
      shiny::removeModal()
    }

  }

})



addResourcePath("intercnvpdf", infercnv_output_dir)
output[["ui_plot_infercnv"]] <- renderUI({
  shiny::req(obj[["infercnv_output_file"]])

  file_extension <- tools::file_ext(obj[["infercnv_output_file"]])

  if (file_extension == "png") {
    out <- imageOutput("png_infercnv_output_file")
  } else if (file_extension == "pdf") {
    out <- tags$iframe(
      src = file.path("intercnvpdf", basename(obj[["infercnv_output_file"]])), 
      style = "width:100%; height:800px; border:none:"
    )
  }

  return(out)
})


output[["png_infercnv_output_file"]] <- renderImage({
  list(src = obj[["infercnv_output_file"]], contentType = "image/png", width = "100%")
}, deleteFile = FALSE)


output[["ui_download_png_infercnv"]] <- renderUI({
  shiny::req(obj[["infercnv_output_file"]])
  file_extension <- tools::file_ext(obj[["infercnv_output_file"]])

  if (file_extension == "png") {
    out <- bs4Dash::tooltip(
      actionButton(
        "btn_download_infercnv_plot", 
        "Download", 
        icon=icon("download"), 
        style = "margin-bottom: 10px; width: 100%;"
      ), 
      title = "", 
      placement = "right"
    )
  } else {
    out <- NULL
  }
  return(out)
})


observeEvent(input[["btn_download_infercnv_plot"]], {
  shiny::req(obj[["infercnv_output_file"]])

  output_file <- obj[["infercnv_output_file"]]
  resource_path <- "temp_figure"
  addResourcePath(resource_path, infercnv_output_dir)
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", file.path(resource_path, basename(output_file))))
})