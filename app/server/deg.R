


# Evaluates a reactive expression for attribute (cell subset) options
cell_attributes_deg_show_choices_for_cell_subset <- reactive({
  if (is.null(obj[["so_filter"]])) {
    return(character(0))
  } else {
    # print(colnames(obj[["so_filter"]]@meta.data))
    return(getCellGroupNames(obj[["so_filter"]]) %>% sort())
  }

})


observeEvent(cell_attributes_deg_show_choices_for_cell_subset(), {
  choices <- cell_attributes_deg_show_choices_for_cell_subset()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_deg_attribute_cell_subset",
      choices = character(0), 
      selected = "")
    
    updateSelectizeInput(
      session = session,
      inputId = "picker_deg_attribute_cell_subset_values",
      choices = character(0),
      selected = "")
    
    return()
  }
  
  selected_attr <- choices[1]
  
  # 1. Update attribute drop-down box
  updateSelectInput(
    session, 
    "picker_deg_attribute_cell_subset",
    choices = choices, 
    selected = selected_attr)
  
  # 2. Update values directly with selected_attr (instead of reading input)
  attr_values <- unique(obj[["so_filter"]]@meta.data[, selected_attr]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_deg_attribute_cell_subset_values",
    choices = attr_values, 
    selected = attr_values[1]
  )  
}, priority = 0)


# Separately listen to events where the user manually switches attributes
observeEvent(input[["picker_deg_attribute_cell_subset"]], {
  shiny::req(obj[["so_filter"]])
  group_name <- input[["picker_deg_attribute_cell_subset"]]
  
  choices <- unique(obj[["so_filter"]]@meta.data[, group_name]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_deg_attribute_cell_subset_values",
    choices = choices, 
    selected = choices[1]
  )
}, priority = 0)


observeEvent(input[["btn_deg_select_subset"]], {
  shiny::req(
    obj[["so_filter"]], 
    length(input[["picker_deg_attribute_cell_subset_values"]]) > 0
  )
  so <- obj[["so_filter"]]

  if (get_seurat_version(so) == "V5") {
    so <- SeuratObject::JoinLayers(so)
  }

  Seurat::Idents(so) <- input[["picker_deg_attribute_cell_subset"]]
  so_deg <- subset(so, idents = input[["picker_deg_attribute_cell_subset_values"]], invert = FALSE)
  obj[["so_deg"]] <- so_deg

  showNotification(
    "Subset was selected.",
    type = "message",
    duration = 3
  )
})





# Evaluates a reactive expression for attribute (two groups) options
cell_attributes_deg_show_choices_for_two_groups <- reactive({
  if (is.null(obj[["so_deg"]])) {
    return(character(0))
  } else {
    return(getCellGroupNames(obj[["so_deg"]]) %>% sort())
  }

})


observeEvent(cell_attributes_deg_show_choices_for_two_groups(), {
  choices <- cell_attributes_deg_show_choices_for_two_groups()
  
  if (length(choices) == 0) {
    updateSelectInput(
      session, 
      "picker_deg_attribute_two_groups",
      choices = character(0), 
      selected = "")
    
    updateSelectizeInput(
      session = session,
      inputId = "picker_deg_attribute_two_groups_values",
      choices = character(0),
      selected = "")
    
    return()
  }
  
  selected_attr <- choices[1]
  
  # 1. 更新 attribute 下拉框
  updateSelectInput(
    session, 
    "picker_deg_attribute_two_groups",
    choices = choices, 
    selected = selected_attr)
  
  # 2. 直接用 selected_attr（而不是读 input）更新 values
  attr_values <- unique(obj[["so_deg"]]@meta.data[, selected_attr]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_deg_attribute_two_groups_values",
    choices = attr_values, 
    selected = attr_values[1]
  )  
}, priority = 0)


# 单独监听用户手动切换 attribute 的事件
observeEvent(input[["picker_deg_attribute_two_groups"]], {
  shiny::req(obj[["so_deg"]])
  group_name <- input[["picker_deg_attribute_two_groups"]]
  
  choices <- unique(obj[["so_deg"]]@meta.data[, group_name]) %>% sort()
  
  updateSelectizeInput(
    session = session, 
    inputId = "picker_deg_attribute_two_groups_values",
    choices = choices, 
    selected = choices[1]
  )
}, priority = 0)



observeEvent(input[["btn_run_deg"]], {
  shiny::req(obj[["so_deg"]])

  warning_msgs <- c()
  so_deg <- obj[["so_deg"]]
  group_by <- input[["picker_deg_attribute_two_groups"]]
  group_values <- input[["picker_deg_attribute_two_groups_values"]]
  method <- input[["picker_find_deg_method"]]
  
  run_deg_flag <- FALSE
  run_Enrichment_flag <- FALSE

  if (length(group_values) == 0) {
    showModal(
      modalDialog(
        title="Error", 
        "Please select two groups.", 
        size = "m", 
        easyClose = FALSE, 
        fade = TRUE, 
        footer = modalButton("OK")
      )
    )
    return()
  } else if (length(group_values) > 0 && length(group_values) != 2) {
    showModal(
      modalDialog(
        title="Error", 
        "The number of selected groups must be 2.", 
        size = "m", 
        easyClose = FALSE, 
        fade = TRUE, 
        footer = modalButton("OK")
      )
    )
    return()
  } else {
    run_deg_flag <- TRUE
  }

  if (run_deg_flag) {
    showModal(
      modalDialog(
        shinyWidgets::progressBar(
          id = "pb_deg_submit", 
          value = 1, 
          total = 2, 
          title = "Finding DEGs...", 
          display_pct = TRUE
        ), 
        footer = NULL
      )
    )


    Seurat::Idents(so_deg) <- group_by
    if (method == "Seurat") {
      tmp <- so_deg
      tmp@commands[["NormalizeData.RNA"]] <- NULL
      de_genes <- Seurat::FindMarkers(
        tmp, 
        ident.1 = group_values[1], 
        ident.2 = group_values[2],
        assay = Seurat::DefaultAssay(so_deg), 
        logfc.threshold = 0.25)

      colnames(de_genes)[match("pct.1", colnames(de_genes))] <- group_values[1]
      colnames(de_genes)[match("pct.2", colnames(de_genes))] <- group_values[2]

      p <- plot_DEG_1(
        de_genes, 
        logFC_threshold = 0.5, 
        n_up_label = 10, 
        n_down_label = 10, 
        title = glue::glue("{group_values[1]} vs. {group_values[2]}"))
      rm(tmp)
    } else if (method == "Pseudobulk") {
      sample_attribute <- find_elements(SAMPLE_KEYWORD, table = colnames(so_deg@meta.data), exclude_pattern_vec = c("Type", toupper("Type"), tolower("Type")))

      if (length(sample_attribute) == 0) {
        showModal(
          modalDialog(
            title="Error", 
            "There are no sample attribution in data. Please check your data.", 
            size = "m", 
            easyClose = FALSE, 
            fade = TRUE, 
            footer = modalButton("OK")
          )
        )
        return()
      }

      so_pseudobulk <- Seurat::AggregateExpression(
        so_deg, 
        assays = Seurat::DefaultAssay(so_deg), 
        return.seurat = T, 
        group.by = c(group_by, sample_attribute))

      if (sum(so_pseudobulk@meta.data[, group_by] == group_values[1]) < 2) {
        showModal(
          modalDialog(
            title="Error", 
            glue::glue("Group {group_values[1]} has fewer than 2 samples."), 
            size = "m", 
            easyClose = FALSE, 
            fade = TRUE, 
            footer = modalButton("OK")
          )
        )
        return()
      }

      if (sum(so_pseudobulk@meta.data[, group_by] == group_values[2]) < 2) {
        showModal(
          modalDialog(
            title="Error", 
            glue::glue("Group {group_values[2]} has fewer than 2 samples."), 
            size = "m", 
            easyClose = FALSE, 
            fade = TRUE, 
            footer = modalButton("OK")
          )
        )
        return()
      }

      Seurat::Idents(so_pseudobulk) <- group_by
      de_genes <- Seurat::FindMarkers(
        object = so_pseudobulk, 
        ident.1 = group_values[1], 
        ident.2 = group_values[2],
        test.use = "DESeq2", 
        min.cells.group = 2)

      colnames(de_genes)[match("pct.1", colnames(de_genes))] <- group_values[1]
      colnames(de_genes)[match("pct.2", colnames(de_genes))] <- group_values[2]

      p <- plot_DEG_1_pseudobulk(
        de_genes, 
        logFC_threshold = 0.5, 
        n_up_label = 10, 
        n_down_label = 10, 
        title = glue::glue("{group_values[1]} vs. {group_values[2]}"))

      obj[["so_pseudobulk"]] <- so_pseudobulk
    }

    
    obj[["deg_df"]] <- de_genes
    obj[["plot_object_deg_scatter_plot"]] <- p


    # ------------------------------------ Enrichment Analysis --------------------------------- #
    if (input[["checkbox_deg_run_enrichment_or_not"]]) {
      run_Enrichment_flag <- TRUE
    }

    if (run_Enrichment_flag) {

      p_val_threshold <- 0.05
      top_k_degs <- 100
      abs_log2FC_threshold <- 0.5
      group1_degs <- de_genes %>% 
        dplyr::filter(avg_log2FC > abs_log2FC_threshold) %>% 
        dplyr::filter(p_val < p_val_threshold) %>% 
        head(top_k_degs) %>% 
        rownames() # up regulate
      group2_degs <- de_genes %>% 
        dplyr::filter(avg_log2FC < -abs_log2FC_threshold) %>% 
        dplyr::filter(p_val < p_val_threshold) %>% 
        head(top_k_degs) %>% 
        rownames() # down regulate

      species <- obj[["species"]]
      pAdjustMethod <- "BH"

      # if (species %in% c("human", "Human")) {
      #   OrgDb <- "org.Hs.eg.db"
      # } else if (species %in% c("mouse", "Mouse")) {
      #   OrgDb <- "org.Mm.eg.db"
      # }
      
      
      ###########################
      ############ GO ###########
      ###########################
      {
        enrich.go.group1 <- run_GO_1_offline(
          group1_degs, 
          species = species, 
          ont = "ALL", 
          pAdjustMethod = pAdjustMethod, 
          pvalueCutoff = 1, 
          qvalueCutoff = 1
        )

        enrich.go.group2 <- run_GO_1_offline(
          group2_degs, 
          species = species, 
          ont = "ALL", 
          pAdjustMethod = pAdjustMethod, 
          pvalueCutoff = 1, 
          qvalueCutoff = 1
        )

        if (is.null(enrich.go.group1) || is.null(enrich.go.group2)) {
          idx <- which(lapply(list(enrich.go.group1, enrich.go.group2), is.null) %>% unlist())
          group_null <- group_values[idx]
          warning_msgs <- c(
            warning_msgs,
            glue::glue("GO results of DEGs in Group {paste0(group_null, collapse=', ')} are not available.")
          )
          obj[["df_deg_go_enrichment"]] <- NULL
        } else {
          obj[["deg_go_res_list"]] <- list(enrich.go.group1, enrich.go.group2)
          g1_name <- colnames(obj[["deg_df"]])[3]
          g2_name <- colnames(obj[["deg_df"]])[4]

          group1_go_res <- enrich.go.group1@compareClusterResult
          group2_go_res <- enrich.go.group2@compareClusterResult

          group1_go_res <- group1_go_res[order(group1_go_res$pvalue),]
          group2_go_res <- group2_go_res[order(group2_go_res$pvalue),]

          group1_go_res$group <- g1_name
          group2_go_res$group <- g2_name

          dat <- rbind(group1_go_res, group2_go_res)
          dat$group <- factor(dat$group, levels = c(g1_name, g2_name))
          dat$pvalue10 <- -log10(dat$pvalue)
          dat <- dat[order(dat$pvalue10, decreasing = TRUE),]

          dat$Description <- stringr::str_wrap(dat$Description, width = 40)
          dat$Description <- factor(dat$Description, levels = unique(dat$Description))

          obj[["df_deg_go_enrichment"]] <- dat
        }
      }


      ##############################
      ############ KEGG ############
      ##############################
      {
        enrich.kegg.group1 <- run_KEGG_1_offline(
          group1_degs, 
          species = species, 
          pAdjustMethod = pAdjustMethod, 
          pvalueCutoff = 1, 
          qvalueCutoff = 1
        )

        enrich.kegg.group2 <- run_KEGG_1_offline(
          group2_degs, 
          species = species, 
          pAdjustMethod = pAdjustMethod, 
          pvalueCutoff = 1, 
          qvalueCutoff = 1
        )

        if (is.null(enrich.kegg.group1) || is.null(enrich.kegg.group2)) {
          idx <- which(lapply(list(enrich.kegg.group1, enrich.kegg.group2), is.null) %>% unlist())
          group_null <- group_values[idx]
          warning_msgs <- c(
            warning_msgs,
            glue::glue("KEGG results of DEGs in Group {paste0(group_null, collapse=', ')} are not available.")
          )
          obj[["df_deg_kegg_enrichment"]] <- NULL
        } else {
          obj[["deg_kegg_res_list"]] <- list(enrich.kegg.group1, enrich.kegg.group2)

          g1_name <- colnames(obj[["deg_df"]])[3]
          g2_name <- colnames(obj[["deg_df"]])[4]

          group1_kegg_res <- enrich.kegg.group1@result
          group2_kegg_res <- enrich.kegg.group2@result

          group1_kegg_res <- group1_kegg_res[order(group1_kegg_res$pvalue),]
          group2_kegg_res <- group2_kegg_res[order(group2_kegg_res$pvalue),]

          group1_kegg_res$group <- g1_name
          group2_kegg_res$group <- g2_name

          dat <- rbind(group1_kegg_res, group2_kegg_res)
          dat$group <- factor(dat$group, levels = c(g1_name, g2_name))
          dat$pvalue10 <- -log10(dat$pvalue)
          dat <- dat[order(dat$pvalue10, decreasing = TRUE),]

          dat$Description <- stringr::str_wrap(dat$Description, width = 40)
          dat$Description <- factor(dat$Description, levels = unique(dat$Description))

          obj[["df_deg_kegg_enrichment"]] <- dat
        }
      }
    }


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
        id = "pb_deg_submit",
        value = 2,
        total = 2,
        title = "Finished."
      )

      Sys.sleep(1)
      shiny::removeModal()
    }

    obj[["deg_method_selected"]] <- method
    obj[["run_deg_flag"]] <- run_deg_flag
    obj[["run_Enrichment_flag"]] <- run_Enrichment_flag

  }

})


################################
############ Plot ##############
################################
output[["ui_deg_result"]] <- renderUI({
  shiny::req(obj[["deg_df"]])

  choices <- c("Scatter Plot", "Violin Plot")

  if (obj[["deg_method_selected"]] == "Pseudobulk") {
    choices <- c(choices, "Bar Plot")
  }

  if (obj[["run_Enrichment_flag"]]) {
    choices <- c(choices, "Enrichment Plot")
  }

  out <- fluidRow(
    column(12, 
      bslib::card(
        height = "800px", 
        full_screen = TRUE,
        bslib::card_header("Result"),
        bslib::layout_sidebar(
          fillable = TRUE, 
          border_radius = TRUE, 
          sidebar = bslib::sidebar(
            title = "Settings of Plots", 
            width = card_sidebar_width, 
            tagList(
              radioButtons(
                inputId = "radiobutton_type_of_deg_plot", 
                label = NULL, 
                choices = choices, 
                inline = FALSE
              ), 
              conditionalPanel(
                condition = "input.radiobutton_type_of_deg_plot == 'Violin Plot' || input.radiobutton_type_of_deg_plot == 'Bar Plot'", 
                tagList(
                  selectInput(
                    inputId = "picker_deg_violin_plot_gene_name", 
                    label = "Select gene(s):", 
                    choices = NULL, 
                    multiple = TRUE
                  ), 
                  selectizeInput(
                    inputId = "picker_deg_violin_plot_ncol", 
                    label = "Number of columns in the plot grid", 
                    choices = 1:5, 
                    selected = 2, 
                    multiple = FALSE
                  )
                )
              ), 
              conditionalPanel(
                condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot'", 
                tagList(
                  selectInput(
                    inputId = "picker_deg_enrichment_plot_database", 
                    label = "Database:", 
                    choices = c("GO", "KEGG"), 
                    multiple = FALSE
                  )
                )
              ), 
              conditionalPanel(
                condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot' && input.picker_deg_enrichment_plot_database == 'GO'", 
                tagList(
                  selectInput(
                    inputId = "picker_deg_enrichment_plot_go_ontology", 
                    label = "Ontology:", 
                    choices = c("BP", "MF", "CC"), 
                    multiple = FALSE
                  )
                )
              ), 
              hr(), 
              checkboxInput("checkbox_deg_download_figure", "Download figure", FALSE), 
              conditionalPanel(
                condition = "input.checkbox_deg_download_figure == true", 
                tagList(
                  sliderInput(
                    inputId = "deg_plot_width",
                    label = "width:",
                    min = 1,
                    max = 40,
                    value = 8), 
                  sliderInput(
                    inputId = "deg_plot_height",
                    label = "height:",
                    min = 1,
                    max = 40,
                    value = 6), 
                  selectizeInput(
                    inputId = "deg_plot_dpi", 
                    label = "dpi: ", 
                    choices = c(150, 300, 600),
                    selected = 300
                  ), 
                  radioButtons(
                    inputId = "radiobutton_deg_plot_file_format", 
                    label = "Select the download file format:", 
                    choices = c(".pdf", ".png", ".svg"), 
                    inline = TRUE
                  ), 
                  bs4Dash::tooltip(
                    actionButton(
                      "btn_download_deg_plot", 
                      "Download", 
                      icon=icon("download"), 
                      style = "margin-bottom: 10px; width: 100%;"
                    ), 
                    title = "Download figure.", 
                    placement = "right"
                  )
                )
              ), 
              checkboxInput("checkbox_deg_download_table", "Download table", FALSE), 
                conditionalPanel(
                  condition = "input.checkbox_deg_download_table == true", 
                  tagList(
                    radioButtons(
                      inputId = "radiobutton_deg_table_file_format", 
                      label = "Select the download table format:", 
                      choices = c(".csv", ".xlsx"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton(
                        "btn_download_deg_table", 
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
          tagList(
            fluidRow(
              column(12, 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Scatter Plot'", 
                  plotOutput("plot_deg_scatter_plot") %>% shinycssloaders::withSpinner(type = 6)
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Violin Plot'", 
                  plotOutput("plot_deg_violin_plot") %>% shinycssloaders::withSpinner(type = 6)
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Bar Plot'", 
                  plotOutput("plot_deg_bar_plot") %>% shinycssloaders::withSpinner(type = 6)
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot' && input.picker_deg_enrichment_plot_database == 'GO'", 
                  plotOutput("plot_deg_enrichment_plot_go") %>% shinycssloaders::withSpinner(type = 6)
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot' && input.picker_deg_enrichment_plot_database == 'KEGG'", 
                  plotOutput("plot_deg_enrichment_plot_kegg") %>% shinycssloaders::withSpinner(type = 6)
                )
              )
            ), 
            fluidRow(
              column(12, 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot != 'Enrichment Plot'", 
                  DT::dataTableOutput("dt_deg_result")
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot' && input.picker_deg_enrichment_plot_database == 'GO'", 
                  DT::dataTableOutput("dt_deg_go_enrichment")
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_type_of_deg_plot == 'Enrichment Plot' && input.picker_deg_enrichment_plot_database == 'KEGG'", 
                  DT::dataTableOutput("dt_deg_kegg_enrichment")
                )
              )
            )
          )
        )
      )
    )
  )

  return(out)
})
outputOptions(output, "ui_deg_result", suspendWhenHidden = FALSE)


output[["dt_deg_result"]] <- DT::renderDataTable({
  shiny::req(obj[["deg_df"]])
  df <- obj[["deg_df"]]
  dbl_cols <- names(df)[sapply(df, is.double)]
  DT::datatable(df, 
                options = list(dom = 'Bfrtip')) %>%
    DT::formatSignif(columns = dbl_cols, digits = 3)
})


output[["dt_deg_go_enrichment"]] <- DT::renderDataTable({
  shiny::req(obj[["df_deg_go_enrichment"]])

  dat <- obj[["df_deg_go_enrichment"]]
  dbl_cols <- names(dat)[sapply(dat, is.double)]

  DT::datatable(dat, 
                options = list(dom = 'Bfrtip')) %>%
    DT::formatSignif(columns = dbl_cols, digits = 3)
})


output[["dt_deg_kegg_enrichment"]] <- DT::renderDataTable({
  shiny::req(obj[["df_deg_kegg_enrichment"]])

  dat <- obj[["df_deg_kegg_enrichment"]]
  dbl_cols <- names(dat)[sapply(dat, is.double)]

  DT::datatable(
    dat, 
    options = list(dom = 'Bfrtip')) %>%
  DT::formatSignif(columns = dbl_cols, digits = 3)
})


output[["plot_deg_scatter_plot"]] <- renderPlot({
  shiny::req(obj[["deg_df"]])
  
  p <- obj[["plot_object_deg_scatter_plot"]]
  p
})


output[["plot_deg_violin_plot"]] <- renderPlot({
  shiny::req(obj[["so_deg"]], input[["picker_deg_violin_plot_gene_name"]])

  gene_vec <- input[["picker_deg_violin_plot_gene_name"]]
  groupby <- input[["picker_deg_attribute_two_groups"]]
  groupby_values <- input[["picker_deg_attribute_two_groups_values"]]
  expr_df <- Seurat::FetchData(obj[["so_deg"]], vars = gene_vec)

  plotlist <- list()
  for (i in 1:length(gene_vec)) {
    g <- gene_vec[i]
    plotData <- expr_df %>% dplyr::select(g)
    colnames(plotData) <- "expression"
    plotData <- cbind(plotData, obj[["so_deg"]]@meta.data %>% dplyr::select(!!sym(groupby))) %>% 
      dplyr::filter(!!sym(groupby) %in% groupby_values)
    plotData[, groupby] <- factor(plotData[, groupby], levels = groupby_values)

    old_groupby <- groupby
    groupby <- stringr::str_replace_all(groupby, pattern = "\\(", replacement = "_")
    groupby <- stringr::str_replace_all(groupby, pattern = "\\)", replacement = "_")
    plotData <- modify_column_name(plotData, old_name = old_groupby, new_name = groupby)
    palette <- "npg"
    p_i <- ggpubr::ggviolin(
      plotData, 
      groupby, 
      "expression", 
      fill = groupby, 
      palette = palette, 
      size = 0.5, 
      title = g
    ) + 
    theme(
      text = element_text(family = "sans", size = 14)
    )

    stat.test <- ggpubr::compare_means(
      as.formula(glue::glue("expression ~ `{groupby}`")), 
      data = plotData, 
      method = "wilcox.test"
    )
    stat.test <- stat.test %>% mutate(y.position = 1.3*max(plotData$expression))
    # 自定义p value格式
    stat.test$label <- ifelse(
      stat.test$p < 0.0001, 
      paste0("Wilcoxon test, p = ", format(stat.test$p, scientific = TRUE, digits = 2)), 
      paste0("Wilcoxon test, p = ", format(stat.test$p, digits = 3))
    )

    p_i <- p_i + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE) + ylab("Expression")

    plotlist[[i]] <- p_i
  }
  
  ncol <- length(gene_vec)
  if (ncol > as.numeric(input[["picker_deg_violin_plot_ncol"]])) {ncol <- as.numeric(input[["picker_deg_violin_plot_ncol"]])}
  p <- cowplot::plot_grid(plotlist=plotlist, ncol = ncol)
  obj[["plot_object_deg_violin_plot"]] <- p
  p
})


output[["plot_deg_bar_plot"]] <- renderPlot({
  shiny::req(
    obj[["so_pseudobulk"]], 
    obj[["deg_df"]], 
    input[["picker_deg_violin_plot_gene_name"]])

  so_pseudobulk <- obj[["so_pseudobulk"]]
  de_genes <- obj[["deg_df"]]
  gene_vec <- input[["picker_deg_violin_plot_gene_name"]]
  groupby <- input[["picker_deg_attribute_two_groups"]]
  groupby_values <- input[["picker_deg_attribute_two_groups_values"]]

  tmp_df <- so_pseudobulk@meta.data %>% dplyr::filter(!!sym(groupby) %in% groupby_values)
  so_pseudobulk <- so_pseudobulk[, rownames(tmp_df)]
  counts <- as.matrix(SeuratObject::GetAssayData(so_pseudobulk, assay = "RNA", layer = "counts"))
  group_vec <- tmp_df %>% pull(!!sym(groupby))
  lib_size <- colSums(counts)
  cpm <- t(t(counts) / lib_size) * 1e6
  rm(tmp_df)
  
  plotlist <- list()
  for (i in 1:length(gene_vec)) {
    gene <- gene_vec[i]
    pb <- cpm[gene, ]
    df <- data.frame(
      Sample = names(pb),
      Group = factor(group_vec, levels = groupby_values),
      Expression = as.numeric(pb))
    pval <- de_genes[gene, "p_val"]
    lfc <- de_genes[gene, "avg_log2FC"]

    # Mean +/- SD per group
    df_sum <- do.call(rbind, lapply(levels(df$Group), function(cond) {
      vals <- df$Expression[df$Group == cond]
      data.frame(Group = factor(cond, levels = levels(df$Group)),
                 mean = mean(vals), sd = sd(vals))
    }))
    
    y_top_err <- max(df_sum$mean + df_sum$sd)
    y_brk <- y_top_err * 1.10
    y_top <- y_top_err * 1.20

    if ("Case" %in% groupby_values) {
      val <- "Case"
      other_vals <- groupby_values[groupby_values != "Case"]
      all_vals_ordered <- c(val, other_vals)
      all_colors_ordered <- c("darkgreen", rep("gray70", length(other_vals)))
      color_setting <- setNames(all_colors_ordered, all_vals_ordered)
    } else if ("case" %in% groupby_values) {
      val <- "case"
      other_vals <- groupby_values[groupby_values != "case"]
      all_vals_ordered <- c(val, other_vals)
      all_colors_ordered <- c("darkgreen", rep("gray70", length(other_vals)))
      color_setting <- setNames(all_colors_ordered, all_vals_ordered)
    } else {
      color_setting <- setNames(c("darkgreen", "gray70"), groupby_values)
    }
    
    p_i <- ggplot() +
      geom_col(data = df_sum,
               aes(x = Group, y = mean, fill = Group),
               width = 0.6, color = "black", linewidth = 0.4) +
      geom_errorbar(data = df_sum,
                    aes(x = Group, ymin = mean - sd, ymax = mean + sd),
                    width = 0.15, linewidth = 0.4) +
      geom_point(data = df, aes(x = Group, y = Expression),
                 position = position_jitter(width = 0.12, seed = 1),
                 size = 2.8, shape = 21, fill = "white",
                 color = "black", stroke = 0.4) +
      scale_fill_manual(values = color_setting) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
      annotate("segment", x = 1, xend = 2, y = y_brk, yend = y_brk, linewidth = 0.4) +
      annotate("segment", x = 1, xend = 1, y = y_brk, yend = y_brk - y_top_err * 0.04, linewidth = 0.4) +
      annotate("segment", x = 2, xend = 2, y = y_brk, yend = y_brk - y_top_err * 0.04, linewidth = 0.4) +
      annotate("text", x = 1.5, y = y_top, label = if (pval < 1e-4) sprintf("p = %.2e", pval) else sprintf("p = %.4f", pval), size = 5) +
      labs(x = NULL, y = "Expression (CPM)", title = gene) +
      theme_classic(base_size = 14) +
      theme(
        legend.position = "none", 
        text = element_text(family = "sans", size = 14),
        plot.title = element_text(hjust = 0.5, face = "italic"),
        axis.line = element_line(linewidth = 0.5, color = "black"),
        axis.ticks = element_line(linewidth = 0.5, color = "black"), 
        axis.title.y = element_text(margin = margin(r = 10))
      )

    plotlist[[i]] <- p_i
  }
  
  ncol <- length(gene_vec)
  if (ncol > as.numeric(input[["picker_deg_violin_plot_ncol"]])) {ncol <- as.numeric(input[["picker_deg_violin_plot_ncol"]])}
  p <- cowplot::plot_grid(plotlist=plotlist, ncol = ncol)
  obj[["plot_object_deg_bar_plot"]] <- p
  p
})


output[["plot_deg_enrichment_plot_go"]] <- renderPlot({
  shiny::req(obj[["df_deg_go_enrichment"]])

  ontology <- input[["picker_deg_enrichment_plot_go_ontology"]]

  # enrich.go.group1 <- obj[["deg_go_res_list"]][[1]]
  # enrich.go.group2 <- obj[["deg_go_res_list"]][[2]]

  # g1_name <- colnames(obj[["deg_df"]])[3]
  # g2_name <- colnames(obj[["deg_df"]])[4]
  # g1_name <- stringr::str_replace_all(g1_name, pattern = "_pct.1", replacement = "")
  # g2_name <- stringr::str_replace_all(g2_name, pattern = "_pct.2", replacement = "")

  # group1_go_res <- enrich.go.group1@compareClusterResult %>% dplyr::filter(ONTOLOGY %in% ontology)
  # group2_go_res <- enrich.go.group2@compareClusterResult %>% dplyr::filter(ONTOLOGY %in% ontology)

  # group1_go_res <- group1_go_res[order(group1_go_res$pvalue),]
  # group2_go_res <- group2_go_res[order(group2_go_res$pvalue),]

  # group1_go_res <- head(group1_go_res, 8)
  # group1_go_res$group = g1_name

  # group2_go_res <- head(group2_go_res, 8)
  # group2_go_res$group = g2_name

  # dat <- rbind(group1_go_res, group2_go_res)
  # dat$group <- factor(dat$group, levels = c(g1_name, g2_name))
  # dat$pvalue10 <- -log10(dat$pvalue)
  # dat <- dat[order(dat$pvalue10, decreasing = TRUE),]

  # dat$Description <- stringr::str_wrap(dat$Description, width = 40)
  # dat$Description <- factor(dat$Description, levels = unique(dat$Description))

  # dat[, "ID"] <- 1:nrow(dat) %>% as.character()
  # dat$ID <- factor(dat$ID, levels = dat$ID)   # 按新行序设置水平

  # print(dat)

  dat <- obj[["df_deg_go_enrichment"]]
  dat <- dat %>% dplyr::filter(ONTOLOGY %in% ontology)
  g1_name <- levels(dat$group)[1]
  g2_name <- levels(dat$group)[2]

  p <- plot_GO_2(
    go_res = dat, 
    go_type = ontology, 
    n_term_to_show = 5, 
    axis_text_size = 16, 
    group1_name = g1_name, 
    group2_name = g2_name, 
    group1_color = "#EB4232", 
    group2_color = "#2DB2EB"
  )
  obj[["plot_object_deg_enrichment_plot_go"]] <- p
  p

})


output[["plot_deg_enrichment_plot_kegg"]] <- renderPlot({
  shiny::req(obj[["df_deg_kegg_enrichment"]])

  # enrich.kegg.group1 <- obj[["deg_kegg_res_list"]][[1]]
  # enrich.kegg.group2 <- obj[["deg_kegg_res_list"]][[2]]

  # g1_name <- colnames(obj[["deg_df"]])[3]
  # g2_name <- colnames(obj[["deg_df"]])[4]
  # g1_name <- stringr::str_replace_all(g1_name, pattern = "_pct.1", replacement = "")
  # g2_name <- stringr::str_replace_all(g2_name, pattern = "_pct.2", replacement = "")

  # group1_kegg_res <- enrich.kegg.group1@result
  # group2_kegg_res <- enrich.kegg.group2@result

  # group1_kegg_res <- group1_kegg_res[order(group1_kegg_res$pvalue),]
  # group2_kegg_res <- group2_kegg_res[order(group2_kegg_res$pvalue),]

  # group1_kegg_res <- head(group1_kegg_res, 8)
  # group1_kegg_res$group = g1_name

  # group2_kegg_res <- head(group2_kegg_res, 8)
  # group2_kegg_res$group = g2_name

  # dat <- rbind(group1_kegg_res, group2_kegg_res)
  # dat$group <- factor(dat$group, levels = c(g1_name, g2_name))
  # dat$pvalue10 <- -log10(dat$pvalue)
  # dat <- dat[order(dat$pvalue10, decreasing = TRUE),]

  # dat$Description <- stringr::str_wrap(dat$Description, width = 40)
  # dat$Description <- factor(dat$Description, levels = unique(dat$Description))

  # dat[, "ID"] <- 1:nrow(dat) %>% as.character()
  # dat$ID <- factor(dat$ID, levels = dat$ID)   # 按新行序设置水平

  # print(dat)

  dat <- obj[["df_deg_kegg_enrichment"]]
  g1_name <- levels(dat$group)[1]
  g2_name <- levels(dat$group)[2]

  p <- plot_KEGG_2(
    kegg_res = dat, 
    n_term_to_show = 5, 
    axis_text_size = 16, 
    group1_name = g1_name, 
    group2_name = g2_name, 
    group1_color = "#EB4232", 
    group2_color = "#2DB2EB"
  )
  obj[["plot_object_deg_enrichment_plot_kegg"]] <- p
  p

})


observe({
  shiny::req(obj[["so_deg"]], obj[["deg_df"]])

  choices <- rownames(obj[["so_deg"]]) %>% sort()

  updateSelectizeInput(
    session,
    inputId = "picker_deg_violin_plot_gene_name",
    choices = choices,
    server = TRUE
  )
  
})


observeEvent(input[["btn_download_deg_plot"]], {
  if (input[["radiobutton_type_of_deg_plot"]] == "Scatter Plot") {
    p <- obj[["plot_object_deg_scatter_plot"]]
    file_name <- "deg_scatterplot"
  } else if (input[["radiobutton_type_of_deg_plot"]] == "Violin Plot") {
    p <- obj[["plot_object_deg_violin_plot"]]
    file_name <- "deg_violinplot"
  } else if (input[["radiobutton_type_of_deg_plot"]] == "Bar Plot") {
    p <- obj[["plot_object_deg_bar_plot"]]
    file_name <- "deg_barplot"
  } else if (input[["radiobutton_type_of_deg_plot"]] == "Enrichment Plot") {
    if (input[["picker_deg_enrichment_plot_database"]] == "GO") {
      p <- obj[["plot_object_deg_enrichment_plot_go"]]
      if (input[["picker_deg_enrichment_plot_go_ontology"]] == "BP") {
        file_name <- "deg_enrichment_plot_go_bp"
      } else if (input[["picker_deg_enrichment_plot_go_ontology"]] == "MF") {
        file_name <- "deg_enrichment_plot_go_mf"
      } else if (input[["picker_deg_enrichment_plot_go_ontology"]] == "CC") {
        file_name <- "deg_enrichment_plot_go_cc"
      }
    } else if (input[["picker_deg_enrichment_plot_database"]] == "KEGG") {
      p <- obj[["plot_object_deg_enrichment_plot_kegg"]]
      file_name <- "deg_enrichment_plot_kegg"
    }
    
  }
  
  file_format <- input[["radiobutton_deg_plot_file_format"]]

  if (file_format == ".pdf") {
    device <- cairo_pdf
  } else {
    device <- NULL
  }

  file_name <- paste0(file_name, file_format)
  file_path <- file.path(figure_dir, file_name)
  
  ggsave(
    file_path,
    p,
    height = input[["deg_plot_height"]],
    width = input[["deg_plot_width"]], 
    dpi = input[["deg_plot_dpi"]] %>% as.numeric(), 
    device = device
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







observeEvent(input[["btn_download_deg_table"]], {
  if (input[["radiobutton_type_of_deg_plot"]] == "Enrichment Plot") {
    if (input[["picker_deg_enrichment_plot_database"]] == "GO") {
      file_name <- "deg_enrichment_go_table"
      df <- obj[["df_deg_go_enrichment"]]
    } else if (input[["picker_deg_enrichment_plot_database"]] == "KEGG") {
      file_name <- "deg_enrichment_kegg_table"
      df <- obj[["df_deg_kegg_enrichment"]]
    }
  } else {
    df <- obj[["deg_df"]]
    df <- df %>% tibble::rownames_to_column(var = "gene") %>% as.data.frame()
    file_name <- "deg_table"
  }
  
  file_format <- input[["radiobutton_deg_table_file_format"]]

  resource_path <- "temp_download"
  output_dir <- file.path(app_dir, resource_path)
  if (dir.exists(output_dir) == FALSE) {dir.create(output_dir, showWarnings = FALSE)}
  addResourcePath(resource_path, output_dir)

  if (file_format == ".csv") {
    output_file <- file.path(output_dir, paste0(file_name, file_format))
    write.csv(df, file = output_file)
  } else if (file_format == ".xlsx") {
    output_file <- file.path(output_dir, paste0(file_name, file_format))

    # export as Excel file
    openxlsx::write.xlsx(
      x = df, 
      file = output_file, 
      keepNA = TRUE
    )
  }

  shinyjs::runjs(sprintf("window.open('%s', '_blank');", file.path(resource_path, basename(output_file))))
})













