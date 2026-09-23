
output[["ui_exploration"]] <- renderUI({

  if (is.null(obj[["so"]])) {
    out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
  } else {
    out <- fluidRow(
      column(12, uiOutput("ui_exploration_main_title")),
      hr(), hr(), 
      column(12, uiOutput("ui_exploration_input")),
      hr(), 
      column(12, uiOutput("ui_exploration_gene_information_box")), 
      hr(), 
      column(12, uiOutput("ui_exploration_cell_subset_box")), 
      hr(), 
      column(12, uiOutput("ui_exploration_gene_expression_in_cell_subset_box")), 
      hr(), 
      column(12, uiOutput("ui_exploration_geneset_score")), 
      hr(), 
      column(12, uiOutput("ui_exploration_gene_expression_time_series_box")), 
      hr(), 
      column(12, uiOutput("ui_exploration_gene_expression_corplot_box"))
    )
  }

  return(out)
})




output[["ui_exploration_main_title"]] <- renderUI({
  fluidRow(column(12, div(strongTitleHTML("Exploration")), align = "center"))
})


output[["ui_exploration_input"]] <- renderUI({
  fluidRow(
    column(6, 
      myBox(
        title = "Select a subset of cells", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = FALSE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = tagList(
          uiOutput("ui_filter_container"), 
          hr(), 
          fluidRow(
            column(4, actionButton("btn_add_filter", "Add filter", icon=icon("plus-circle"))), 
            column(4, actionButton("btn_clear_filter", "Clear all", icon=icon("minus-circle"))), 
            column(4, actionButton("btn_confirm_filter", "Confirm", icon=icon("check-circle")))
          )
        )
      )
    ), 
    column(6, 
      myBox(
        title = "Input a gene list", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = FALSE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = tagList(
          shinyAce::aceEditor(
            "genes_user_input", 
            value = "", 
            mode = "text", 
            debounce = 0, 
            height = "200px"
          ), 
          fluidRow(
            column(4, actionButton("btn_demo_gene_human", "Demo genes (human)")), 
            column(4, actionButton("btn_demo_gene_mouse", "Demo genes (mouse)")), 
            column(4, actionButton("btn_confirm_input_gene", "Confirm", icon=icon("check-circle")))
          )
        )
      )
    )
  )
})


output[["ui_exploration_gene_information_box"]] <- renderUI({
  shiny::req(
    obj[["so"]], 
    obj[["genes_user_input"]], 
    obj[["genes_symbol_user_input"]]
  )

  fluidRow(
    column(12, 
      myBox(
        title = "Gene Information", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = TRUE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
          ####################### gene info table ######################
          column(6, 
            column(12, h3("Gene Information"), align = "center"), 
            column(12, 
              # shiny::tableOutput("table_input_gene_info")
              DT::dataTableOutput("table_input_gene_info")
            )
          ), 
          ####################### gene enrichment ######################
          column(6, 
            uiOutput("ui_input_genes_enrichment")
          )
        )
      )
    )
  )
})



output[["ui_input_genes_enrichment"]] <- renderUI({
  if (obj[["run_input_genes_enrichment_flag"]] == FALSE) {
    out <- div(
      style = "display: flex; justify-content: center; align-items: center; height: 500px;",
      actionButton("btn_exploration_run_input_genes_enrichment", "Run enrichment analysis for input genes", disabled = FALSE)
    )
  } else {
    out <- fluidRow(
      column(12, h3("Gene Enrichment"), align = "center"), 
      column(12, 
        conditionalPanel(
          condition = "input.radiobutton_enrichment == 'GO'", 
          uiOutput("ui_figure_exploration_input_genes_go_enrichment")
        ), 
        conditionalPanel(
          condition = "input.radiobutton_enrichment == 'KEGG'", 
          uiOutput("ui_figure_exploration_input_genes_kegg_enrichment")
          
        )
      ), 
      column(12, 
        radioButtons(
          "radiobutton_enrichment", 
          label = NULL, 
          choices = c("GO", "KEGG"), 
          inline = TRUE), 
        align = "center"
      ), 
      column(12, 
        column(1, 
          shinyWidgets::dropdown(
            tagList(
              sliderInput(
                inputId = "enrichment_plot_width",
                label = "width:",
                min = 1,
                max = 40,
                value = 6), 
              sliderInput(
                inputId = "enrichment_plot_height",
                label = "height:",
                min = 1,
                max = 40,
                value = 8), 
              radioButtons(
                inputId = "radiobutton_enrichment_plot_file_format", 
                label = "Select the download file format:", 
                choices = c(".pdf", ".png", ".svg"), 
                inline = TRUE), 
              bs4Dash::tooltip(
                actionButton("btn_download_enrichment_plot", "Download", icon=icon("download")), 
                title = "Download enrichment plot.", 
                placement = "right"
              )
            ), 
            size = "xs", 
            width = "300px", 
            icon = shiny::icon("download", class = "opt"), 
            up = TRUE
          )
        ), 
        column(3, 
          actionButton(
            inputId = "btn_exploration_show_enrichment_sourcedata", 
            label = "Show SourceData", 
            class = "btn-sm"), 
          # 可拖动的模态框结构
          div(
            id = "enrichment_result_table_modal",
            class = "draggable-modal",
            div(
              class = "modal-header",
              "Source Data",
              span(class = "close-btn", HTML("&times;"))
            ),
            div(
              class = "modal-content",
              DT::dataTableOutput("enrichment_result_modal_datatable")
            )
          )
        )
        
      )
    )
  }

  return(out)
  
})


output[["ui_figure_exploration_input_genes_go_enrichment"]] <- renderUI({
  shiny::req(
    obj[["go_enrichment_df"]]
  )

  df <- obj[["go_enrichment_df"]]
  nr <- df %>% 
    dplyr::filter(p.adjust < 0.05) %>% 
    dplyr::group_by(ONTOLOGY) %>% 
    slice_head(n = 5) %>% 
    as.data.frame() %>% 
    nrow()
  w_px <- 0
  ifelse(nr < 10, h_px <- 0, h_px <- (nr - 10) * 60)
  out <- div(style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;",
    # plotly::plotlyOutput("figure_overview_gene_expression_all_cells_dotplot", height = "600px")
    plotOutput("figure_exploration_input_genes_go_enrichment", height = glue::glue("calc(100% + {h_px}px)"), width = glue::glue("calc(100% + {w_px}px)"))
  ) %>% shinycssloaders::withSpinner(type = 6)

  return(out)
})



output[["ui_figure_exploration_input_genes_kegg_enrichment"]] <- renderUI({
  shiny::req(
    obj[["kegg_enrichment_df"]]
  )

  df <- obj[["kegg_enrichment_df"]]
  nr <- df %>% 
    dplyr::filter(p.adjust < 0.05) %>% 
    head(10) %>% 
    as.data.frame() %>% 
    nrow()
  w_px <- 0
  ifelse(nr < 10, h_px <- 0, h_px <- (nr - 10) * 60)
  out <- div(style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;",
    # plotly::plotlyOutput("figure_overview_gene_expression_all_cells_dotplot", height = "600px")
    plotOutput("figure_exploration_input_genes_kegg_enrichment", height = glue::glue("calc(100% + {h_px}px)"), width = glue::glue("calc(100% + {w_px}px)"))
  ) %>% shinycssloaders::withSpinner(type = 6)

  return(out)
})


output[["ui_exploration_cell_subset_box"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]]
  )

  picker_attributes <- get_attributes_picker_content(obj[["so_subset"]], CANDIDATE_GROUP_NAME)

  fluidRow(
    column(12, 
      myBox(
        title = "Cell Subset", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = TRUE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
          column(6, 
            fluidRow(
              column(12, 
                selectInput(
                  inputId = "picker_exploration_cell_subset_dimensional_reduction_projection",
                  label = "Projection:", 
                  choices = obj[["so_subset"]]@reductions %>% names(), 
                  selected = find_umap_tsne_name(names(obj[["so_subset"]]@reductions)),
                  multiple = FALSE)
              )
            ), 
            fluidRow(
            	column(12, 
            		plotOutput("plotOutput_cell_subset_dimplot")
            	)
            ), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "cell_subset_celldimplot_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    sliderInput(
                      inputId = "cell_subset_celldimplot_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    radioButtons(
                      inputId = "radiobutton_cell_subset_celldimplot_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_cell_subset_celldimplot_plot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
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
          column(6, 
            fluidRow(
              column(6, 
                selectInput(
                  inputId = "picker_exploration_composition_plot_attribute1", 
                  label = "Select the first attribute name (x axis):", 
                  choices = picker_attributes,
                  selected = picker_attributes[[1]][1]
                )
              ), 
              column(6, 
                selectInput(
                  inputId = "picker_exploration_composition_plot_attribute2", 
                  label = "Select the second attribute name:", 
                  choices = picker_attributes,
                  selected = tail(picker_attributes[[1]], 1)
                )
              )
            ), 
            fluidRow(
              column(12, 
                plotOutput("plotOutput_cell_composition_plot") %>% shinycssloaders::withSpinner(type = 6)
              )
            ), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "cell_composition_plot_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    sliderInput(
                      inputId = "cell_composition_plot_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    radioButtons(
                      inputId = "radiobutton_cell_composition_plot_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_cell_composition_plot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
                      placement = "right"
                    )
                  ), 
                  size = "xs", 
                  width = "300px", 
                  icon = shiny::icon("download", class = "opt"), 
                  up = TRUE
                )
              ), 
              column(3, 
                actionButton(
                  inputId = "btn_exploration_show_composition_test_result", 
                  label = "Show Significance", 
                  class = "btn-sm"), 
                # 可拖动的模态框结构
                div(
                  id = "composition_test_table_modal",
                  class = "draggable-modal",
                  div(
                    class = "modal-header",
                    "Composition Test Result",
                    span(class = "close-btn", HTML("&times;"))
                  ),
                  div(
                    class = "modal-content", 
                    uiOutput("ui_composition_test_result_content")
                    
                  )
                )
              )
            )
          )
        )
      )
    )
  )
})


observeEvent(input[["btn_download_cell_composition_plot"]], {
  p <- obj[["plot_object_exploration_composition"]]
  file_name <- "cell_composition_plot"
  file_format <- input[["radiobutton_cell_composition_plot_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["cell_composition_plot_height"]],
    width = input[["cell_composition_plot_width"]], 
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


# 显示模态框
observeEvent(input[["btn_exploration_show_composition_test_result"]], {
  shinyjs::show("composition_test_table_modal")

  # 仅初始化一次拖拽
  shinyjs::runjs('
    if (!$("#composition_test_table_modal").data("draggable-initialized")) {
      $("#composition_test_table_modal").draggable({
        handle: ".modal-header",
        containment: "document"  // 改为document约束
      }).data("draggable-initialized", true);
    }
  ')

})


# 点击关闭按钮关闭模态框
observeEvent(input[["composition_test_table_modal_close"]], {
  shinyjs::hide("composition_test_table_modal")
})

# 使用shinyjs添加点击事件到关闭按钮
shinyjs::runjs('
  $(document).on("click", ".close-btn", function() {
    Shiny.setInputValue("composition_test_table_modal_close", Math.random());
  });
')


output[["plotOutput_cell_subset_dimplot"]] <- renderPlot({
  shiny::req(
    obj[["so"]], 
    obj[["so_subset"]], 
    input[["picker_exploration_cell_subset_dimensional_reduction_projection"]]
  )

  p <- SeuratExtend::DimPlot2(
  	obj[["so"]], 
  	cells.highlight = colnames(obj[["so_subset"]]), 
  	slot = "data", 
  	reduction = input[["picker_exploration_cell_subset_dimensional_reduction_projection"]]
  )

  obj[["plot_object_cell_subset_celldimplot"]] <- p

  return(p)
})


observeEvent(input[["btn_download_cell_subset_celldimplot_plot"]], {
  p <- obj[["plot_object_cell_subset_celldimplot"]]
  file_name <- "cell_subset_CellDimPlot"
  file_format <- input[["radiobutton_cell_subset_celldimplot_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["cell_subset_celldimplot_height"]],
    width = input[["cell_subset_celldimplot_width"]], 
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




output[["plotOutput_cell_composition_plot"]] <- renderPlot({
  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_composition_plot_attribute1"]], 
    input[["picker_exploration_composition_plot_attribute2"]]
  )

  so <- obj[["so_subset"]]
  g1 <- input[["picker_exploration_composition_plot_attribute1"]]
  g2 <- input[["picker_exploration_composition_plot_attribute2"]]

  if (identical(g1, g2)) {
    removeModal()
    showModal(
      modalDialog(
        title="Error", 
        "The two attributes cannot be the same.", 
        size="m", 
        easyClose=FALSE, 
        fade=TRUE, 
        footer=modalButton("OK")
      )
    )
    return(ggplot())
  }
  g2_colors <- custom_colors_list$discrete[1:length(unique(so@meta.data[, g2]))]
  # par(mar = c(1, 1, 1, 1))
  p <- plot.stack.bar(
    so = so, 
    x = g1, 
    group_name = g2, 
    new_group_name_in_legend = g2, 
    group_colors = g2_colors, 
    y_numeric_type = "percentage", # "percentage" or "number"
    y_axis_label_name = "Percentage [%]", 
    legend.position = "right", 
    x_axis_angle = 45, 
    x_axis_hjust = 1, 
    x_axis_vjust = 1
  )

  ################# Composition Test #################
  if (length(unique(so@meta.data[, g1])) == 2) {
    withProgress(
      message = "Running composition test...", 
      detail = "", value = 0, {

        incProgress(1/2, 
          message = "Running composition test...", 
          detail = "")

        sample_1 <- unique(so@meta.data[, g1])[1] %>% as.character()
        sample_2 <- unique(so@meta.data[, g1])[2] %>% as.character()
        FDR_threshold <- obj[["composition_test_FDR_threshold"]]
        log2FD_threshold <- obj[["composition_test_log2FD_threshold"]]

        prop_test <- scProportionTest::sc_utils(so)
        prop_test <- my_permutation_test(
          prop_test, cluster_identity = g2,
          sample_1 = sample_1, sample_2 = sample_2,
          sample_identity = g1
        )
        df <- as.data.frame(prop_test@results$permutation)
        df[, "Significance"] <- as.character((df$FDR < FDR_threshold) & (abs(df$obs_log2FD) > log2FD_threshold))
        df[, "Significance"][is.infinite(df$obs_log2FD)] <- NA
        obj[["composition_test_result_df"]] <- df

        incProgress(2/2, 
          message = "Success.", 
          detail = "")
        Sys.sleep(0.5)

      }
    )
  } else {
    obj[["composition_test_result_df"]] <- NULL
  }

  obj[["plot_object_exploration_composition"]] <- p
  return(p)
})


output[["ui_composition_test_result_content"]] <- renderUI({

  if (is.null(obj[["composition_test_result_df"]])) {
    out <- div(
      style = "display: flex; justify-content: center; align-items: center; height: 400px;",
      p("The significance test of difference between the proportion of cells in clusters can only be performed between two groups!")
    )
  } else {
    out <- fluidRow(
      column(9, 
      	div(style = "overflow: auto;", 
      		DT::dataTableOutput("composition_test_modal_datatable")
      	)
      ), 
      column(3, 
        div(
          style = "display: flex; justify-content: center; align-items: center; height: 400px;",
          p(HTML(glue::glue("Note: We used <b>scProportionTest</b> R package to facilitate the analysis of the difference between the proportion of cells in clusters between two 
            groups. A permutation test is used to calculate a p-value for each cluster, and a confidence interval for the magnitude difference is returned via bootstrapping.
            If FDR < {obj[['composition_test_FDR_threshold']]} and abs(log2FD) > log2(1.5), the difference between the proportion is significant."))
          )
        )
      )
    )
  }

  return(out)
  
})


output[["composition_test_modal_datatable"]] <- DT::renderDataTable({
  shiny::req(
    obj[["composition_test_result_df"]]
  )

  df <- obj[["composition_test_result_df"]]
  # print(df)
  # df <- apply(df, 2, function(l) {round(l, 4)})
  # df[, "pval"] <- round(df[, "pval"], 4)
  # df[, "FDR"] <- round(df[, "FDR"], 4)
  # df[, "boot_mean_log2FD"] <- round(df[, "boot_mean_log2FD"], 4)
  # df[, "boot_CI_2.5"] <- round(df[, "boot_CI_2.5"], 4)
  # df[, "boot_CI_97.5"] <- round(df[, "boot_CI_97.5"], 4)
  df[, 2:(ncol(df)-1)] <- round(df[, 2:(ncol(df)-1)], 4)

  df[is.na(df)] <- "NA"
  is_nan <- lapply(df, is.nan)
  df[is_nan %>% as.data.frame() %>% as.matrix()] <- "NaN"

  DT::datatable(
    df, 
    rownames = FALSE,
    options = list(
      pageLength = 20,
      scrollX = FALSE,
      autoWidth = TRUE, 
      dom = 'lftip'
      # list(targets = "_all", 
      #   render = DT::JS(
      #     "function(data, type, row, meta) {",
      #     "  return data === null || isNaN(data) ? 'NA' : data;",
      #     "}"
      #   )
      # )
    )
  ) %>% 
  formatStyle(
  	"Significance", 
  	color = styleEqual(c("TRUE", "FALSE"), c("green", "red")), 
  	fontWeight = styleEqual(c("TRUE", "FALSE"), c("bold", "bold"))
  )
})









########################################### Gene Expression in Cell Subset ######################################
output[["ui_exploration_gene_expression_in_cell_subset_box"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    obj[["genes_user_input"]]
  )

  picker_attributes <- get_attributes_picker_content(obj[["so_subset"]], CANDIDATE_GROUP_NAME)

  fluidRow(
    column(12, 
      myBox(
        title = "Gene Expression in Cell Subset", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = TRUE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
          column(12, 
            # cell attribute selector
            column(6, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_in_cell_subset_attribute", 
                label = "Select an attribute of cells:", 
                choices = picker_attributes, 
                selected = picker_attributes[[1]][1], 
                width = "100%", 
                multiple = FALSE, 
                options = list(`non-selected-text` = "Choose one attribute...")
              )
            ), 
            # gene selector
            column(6, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_dimensional_reduction_gene_name", 
                label = "Select a gene:", 
                choices = obj[["genes_symbol_user_input"]] %>% gtools::mixedsort(), 
                selected = gtools::mixedsort(obj[["genes_user_input"]])[1], 
                multiple = FALSE, 
                width = "100%"
              )
            )
          ), 
          # # Dimensional Reduction Plot
          # column(8, 
          #   uiOutput("ui_figure_exploration_gene_expression_dimensional_reduction"), 
          #   br(), 
          #   fluidRow(
          #     column(1, 
          #       shinyWidgets::dropdown(
          #         pickerInput(
          #           inputId = "picker_exploration_gene_expression_in_cell_subset_dimensional_reduction_projection",
          #           label = "Projection:", 
          #           choices = obj[["so_subset"]]@reductions %>% names(), 
          #           multiple = FALSE), 
          #         size = "xs", 
          #         width = "300px",
          #         icon = shiny::icon("cog", class = "opt"), 
          #         up = TRUE
          #       )
          #     ), 
          #     column(1, 
          #       shinyWidgets::dropdown(
          #         tagList(
          #           sliderInput(
          #             inputId = "gene_expression_subset_dimenional_reduction_width",
          #             label = "width:",
          #             min = 1,
          #             max = 40,
          #             value = 6), 
          #           sliderInput(
          #             inputId = "gene_expression_subset_dimenional_reduction_height",
          #             label = "height:",
          #             min = 1,
          #             max = 40,
          #             value = 8), 
          #           bs4Dash::tooltip(
          #             actionButton("btn_download_gene_expression_subset_dimenional_reduction_plot", "Download", icon=icon("download")), 
          #             title = "Download figure.", 
          #             placement = "right"
          #           )
          #         ), 
          #         size = "xs", 
          #         width = "300px", 
          #         icon = shiny::icon("download", class = "opt"), 
          #         up = TRUE
          #       )
          #     )
          #   )
          # ), 
          # Heatmap
          column(8, 
            fluidRow(
              column(12, 
                uiOutput("ui_figure_exploration_gene_expression_heatmap")
              )
            ), 
            br(), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "gene_expression_subset_heatmap_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    sliderInput(
                      inputId = "gene_expression_subset_heatmap_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    radioButtons(
                      inputId = "radiobutton_gene_expression_subset_heatmap_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_gene_expression_subset_heatmap_plot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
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
          # Compared Violinplot + Boxplot
          column(4, 
            conditionalPanel(
              condition = "input.radiobutton_exploration_gene_expression_plot == 'ViolinPlot'", 
              div(style = "height: 400px; overflow: auto",
                plotOutput("plot_violinplot_input_genes", width = "100%", height = "400px")
              ) %>% shinycssloaders::withSpinner(type = 6)
            ), 
            conditionalPanel(
              condition = "input.radiobutton_exploration_gene_expression_plot == 'BoxPlot'", 
              div(style = "height: 400px; overflow: auto",
                plotOutput("plot_boxplot_input_genes", width = "100%", height = "400px")
              ) %>% shinycssloaders::withSpinner(type = 6)
            ), 
            column(12, 
              radioButtons(
                "radiobutton_exploration_gene_expression_plot", 
                label = NULL, 
                choices = c("ViolinPlot", "BoxPlot"), 
                inline = TRUE), 
              align = "center"
            ), 
            column(1, 
              shinyWidgets::dropdown(
                tagList(
                  sliderInput(
                    inputId = "gene_expression_subset_plot_width",
                    label = "width:",
                    min = 1,
                    max = 40,
                    value = 6), 
                  sliderInput(
                    inputId = "gene_expression_subset_plot_height",
                    label = "height:",
                    min = 1,
                    max = 40,
                    value = 8), 
                  radioButtons(
                    inputId = "radiobutton_gene_expression_subset_file_format", 
                    label = "Select the download file format:", 
                    choices = c(".pdf", ".png", ".svg"), 
                    inline = TRUE), 
                  bs4Dash::tooltip(
                    actionButton("btn_download_gene_expression_subset_plot", "Download", icon=icon("download")), 
                    title = "Download figure.", 
                    placement = "right"
                  )
                ), 
                size = "xs", 
                width = "300px", 
                icon = shiny::icon("download", class = "opt"), 
                up = TRUE
              )
            )
          ), 
          # Up-down regulated genes (only in two groups)
          # column(12, uiOutput("ui_exploration_gene_expression_up_down_regulated"))
          
        )
      )
    )
  )
})


################################### Gene input ###############################
{
  observeEvent(input[["btn_demo_gene_mouse"]], {
    shinyAce::updateAceEditor(
      session, 
      editorId = "genes_user_input", 
      # "Ar\nSox9\nCry11a1\nDlx5\nKrt14\nCtsk\nDnah9", 
      # "ENSMUSG00000046532\nSox9\nCry11a1\nDlx5\nKrt14\nCtsk\nDnah9", 
      "Crebbp\nEp300\nGja1\nMap3k7\nNf1\nRab23\nRere\nPtpn11\nSmarca4\nSall4\nMed12\nZic3\nCited2\nGli3\nPitx2\nSall1\nArnt\nDlx5\nMsx1\nPax2\nPax3\nGata4\nFoxh1\nRara\nSki\nZeb2\nZeb1\nZfpm2\nTgif1\nZic2\nAr\nSrd5a1\nNr5a1\nSox9", 
      mode = "text"
    )
  })


  observeEvent(input[["btn_demo_gene_human"]], {
    shinyAce::updateAceEditor(
      session, 
      "genes_user_input", 
      "CREBBP\nEP300\nGJA1\nMAP3K7\nNF1\nRAB23\nRERE\nPTPN11\nSMARCA4\nSALL4\nMED12\nZIC3\nCITED2\nGLI3\nPITX2\nSALL1\nARNT\nDLX5\nMSX1\nPAX2\nPAX3\nGATA4\nFOXH1\nRARA\nSKI\nZEB2\nZEB1\nZFPM2\nTGIF1\nZIC2\nAR\nSRD5A1\nNR5A1\nSOX9",
      mode = "text"
    )
  })


  observeEvent(input[["btn_confirm_input_gene"]], {
    # shiny::req(nchar(input[["genes_user_input"]]) > 0)
    
    obj[["go_enrichment_df"]] <- NULL
    obj[["kegg_enrichment_df"]] <- NULL

    if (!is.null(obj[["so_subset"]]) && "AUCell_genes_user_input" %in% colnames(obj[["so_subset"]]@meta.data)) {
      obj[["so_subset"]]@meta.data[, "AUCell_genes_user_input"] <- NULL
    }

    withProgress(
      message = 'Calculation in progress',
      detail = 'This may take a while...', value = 0, {
      
      incProgress(1/7, 
        message = "Checking the input...", 
        detail = "")

      if (nchar(input[["genes_user_input"]]) == 0) {
        obj[["genes_user_input"]] <- NULL

        incProgress(1/7, 
          message = "No genes input."
        )
        Sys.sleep(0.5)
        showNotification("No Genes were imported.", duration = 5)

      } else {
        string <- input[["genes_user_input"]]
        if (grepl(",", string))
        {
          string <- strsplit(string, split = ",")[[1]]
        } else if (grepl("\n", string))
        {
          string <- strsplit(string, split = "\n")[[1]]
        }

        obj[["genes_user_input"]] <- NULL
        for (i in 1:length(string))
        {
          tmp_string <- remove_punct(string[i])
          if (nchar(tmp_string) > 0) {
            obj[["genes_user_input"]] <- c(obj[["genes_user_input"]], tmp_string)
          }
        }

        input_raw <- obj[["genes_user_input"]]

        incProgress(1/7, 
          message = "Gene list has been imported."
        )
        Sys.sleep(0.5)
        

        incProgress(1/7, 
          message = "Searching gene information..."
        )
        Sys.sleep(0.5)

        # Check whether ENS format is existed.
        ENS_pattern <- "^ENS[A-Z]{0,4}[A-Z]{1}\\d{11}(\\.\\d+)?$"
        is_ens <- grepl(ENS_pattern, obj[["genes_user_input"]])
        input_ENS <- input_raw[is_ens]
        input_symbol <- setdiff(input_raw, input_ENS)

        inputGeneInfoData <- reactive({
          species <- obj[["species"]]
          df <- read.csv(glue::glue("extdata/{tolower(species)}_genes_info.csv"), header=TRUE, check.names=FALSE)
          return(df)
        })
        df <- inputGeneInfoData()

        # 如果存在ENS号，转为Symbol
        ens_symbol_vec <- c()
        if (length(input_ENS) > 0) {
          if (input_ENS %in% df[, "Gene stable ID"]) {
            df_ens <- df %>% dplyr::filter(`Gene stable ID` %in% input_ENS)
            ens_symbol_vec <- c(ens_symbol_vec, df_ens[, "Gene name"])
          } else if (input_ENS %in% df[, "Gene stable ID version"]) {
            df_ens <- df %>% dplyr::filter(`Gene stable ID version` %in% input_ENS)
            ens_symbol_vec <- c(ens_symbol_vec, df_ens[, "Gene name"])
          } else if (input_ENS %in% df[, "Transcript stable ID"]) {
            df_ens <- df %>% dplyr::filter(`Transcript stable ID` %in% input_ENS)
            ens_symbol_vec <- c(ens_symbol_vec, df_ens[, "Gene name"])
          } else if (input_ENS %in% df[, "Transcript stable ID version"]) {
            df_ens <- df %>% dplyr::filter(`Transcript stable ID version` %in% input_ENS)
            ens_symbol_vec <- c(ens_symbol_vec, df_ens[, "Gene name"])
          }
          obj[["genes_symbol_user_input"]] <- c(input_symbol, ens_symbol_vec)
        } else {
          obj[["genes_symbol_user_input"]] <- input_symbol
        }

 
        obj[["genes_user_input_info_df"]] <- df %>% dplyr::filter(`Gene name` %in% obj[["genes_symbol_user_input"]])


        gene_not_in <- setdiff(input_symbol, rownames(obj[["so"]]))
        Sys.sleep(0.5)

        gene_not_in <- c(gene_not_in, setdiff(input_ENS, df[, "Gene stable ID"]))

        obj[["genes_symbol_user_input"]] <- setdiff(obj[["genes_symbol_user_input"]], gene_not_in)


        if (length(intersect(obj[["genes_symbol_user_input"]], rownames(obj[["so"]]))) == 0)
        {
          txt <- glue::glue("Input genes were not found in data.")
          showModal(
            modalDialog(
              title="Error", 
              txt, 
              size="m", 
              easyClose=FALSE, 
              fade=TRUE, 
              footer=modalButton("OK")
            )
          )
          obj[["genes_symbol_user_input"]] <- NULL
          return()
        }


        ##################################### Enrichment Analysis ####################################
        {
          species <- tolower(obj[["species"]])

          incProgress(1/7, 
            message = "Running GO enrichment..."
          )

          ### GO ###
          go_res <- run_GO_1_offline(
            obj[["genes_symbol_user_input"]], 
            species = species, 
            ont = "ALL", 
            pAdjustMethod = "BH", 
            pvalueCutoff = 1, 
            qvalueCutoff = 1
          )
          plotData <- go_res@compareClusterResult %>% dplyr::filter(p.adjust < 0.05)
          if (nrow(plotData) == 0) {
            enrich.go.dotplot <- ggplot() +
              geom_blank() +
              theme_void() +
              annotate("text", x = 0.5, y = 0.7, label = "No significant results.", size = 10)
          } else {
            enrich.go.dotplot <- plot_GO_1(go_res, n_term_to_show = 5)
          }
          obj[["plot_object_go_enrichment_dotplot"]] <- enrich.go.dotplot
          obj[["go_enrichment_df"]] <- go_res@compareClusterResult


          incProgress(1/7, 
            message = "Running KEGG enrichment..."
          )
          ### KEGG ###
          kegg_res <- run_KEGG_1_offline(
            obj[["genes_user_input"]], 
            species = species, 
            pAdjustMethod = "BH"
          )
          plotData <- kegg_res@result %>% dplyr::filter(p.adjust < 0.05)
          if (nrow(plotData) == 0) {
            enrich.kegg.dotplot <- ggplot() +
              geom_blank() +
              theme_void() +
              annotate("text", x = 0.5, y = 0.7, label = "No significant results.", size = 10)
          } else {
            enrich.kegg.dotplot <- plot_KEGG_1(kegg_res, n_term_to_show = 10, plottype = "dotplot")
          }
          obj[["plot_object_kegg_enrichment_dotplot"]] <- enrich.kegg.dotplot
          obj[["kegg_enrichment_df"]] <- kegg_res@result

        }

        if (length(gene_not_in) == 0) {
          txt <- ""
        } else {
          txt <- glue::glue("{paste0(gene_not_in, collapse=', ')} were not found in data.")
          showModal(
            modalDialog(
              title="Error", 
              txt, 
              size="m", 
              easyClose=FALSE, 
              fade=TRUE, 
              footer=modalButton("OK")
            )
          )
        }

        incProgress(1/7, 
          message = "Finish.", 
          detail = txt
        )
        showNotification("Finish.", duration = 5)

      }
    })

    
  })
}


# output[["table_input_gene_info"]] <- shiny::renderTable({
#   shiny::req(
#     obj[["genes_user_input_info_df"]]
#   )

#   df <- obj[["genes_user_input_info_df"]]
#   df <- df %>% 
#     dplyr::filter(`Gene name` %in% obj[["genes_user_input"]]) %>%
#     dplyr::select(c("Gene stable ID", "Gene name", "Chromosome/scaffold name", "Gene type", "Gene description"))
#   df <- df[duplicated(df[, "Gene stable ID"]) == FALSE, ]
#   df[, "Gene description"] <- stringr::str_extract(df[, "Gene description"], pattern="(.*)\\s\\[.*\\]", group=1)
#   df <- modify_column_name(df, old_name = "Chromosome/scaffold name", new_name = "Chr")
#   df
# }, 
#   digits = 4,
#   spacing = "s",
#   striped = TRUE,
#   bordered = TRUE,
#   width = "auto",
#   hover = T,
#   sanitize.text.function = function(x) x
# )


output[["table_input_gene_info"]] <- DT::renderDataTable({
  shiny::req(
    obj[["genes_user_input_info_df"]]
  )

  df <- obj[["genes_user_input_info_df"]]
  df <- df %>% 
    dplyr::select(c("Gene stable ID", "Gene name", "Chromosome/scaffold name", "Gene type", "Gene description"))
  df <- df[duplicated(df[, "Gene stable ID"]) == FALSE, ]
  df[, "Gene description"] <- stringr::str_extract(df[, "Gene description"], pattern="(.*)\\s\\[.*\\]", group=1)
  df <- modify_column_name(df, old_name = "Chromosome/scaffold name", new_name = "Chr")
  
  DT::datatable(
    df, 
    rownames = FALSE,
    options = list(
      pageLength = 10,
      scrollX = TRUE,
      autoWidth = TRUE, 
      dom = 'lftip'
    )
  )
})





######################################### Heatmap of Gene Expression in Cell Subset ###########################################
output[["ui_figure_exploration_gene_expression_heatmap"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    obj[["genes_user_input"]], 
    input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
  )

  w_px <- 800

  ifelse(length(obj[["genes_user_input"]]) < 20, h_px <- 400, h_px <- 400 + (length(obj[["genes_user_input"]]) - 20) * 20)

  out <- div(style = "height: 400px; overflow: auto",
    plotOutput("figure_exploration_gene_expression_heatmap", width = "100%", height = glue::glue("{h_px}px"))
  ) %>% shinycssloaders::withSpinner(type = 6)

  return(out)
})


output[["figure_exploration_gene_expression_heatmap"]] <- renderPlot({
  shiny::req(
    obj[["so_subset"]], 
    obj[["genes_user_input"]], 
    input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
  )

  so_subset <- obj[["so_subset"]]
  gene_vec <- obj[["genes_user_input"]]
  attribute_selected <- input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
  attribute_key_vec <- so_subset@meta.data[, attribute_selected] %>% unique() %>% gtools::mixedsort()
  color_vec <- custom_colors_list$discrete[1:length(attribute_key_vec)]

  mat <- Seurat::FetchData(so_subset, vars = gene_vec, slot = "data")

  # plotData <- t(scale(t(so_subset@assays$RNA@data)))
  # plotData <- scale(mat)
  # plotData <- mat

  # set annotation
  ann_df <- so_subset@meta.data %>% 
    dplyr::select(c(attribute_selected)) %>% 
    dplyr::arrange(!!sym(attribute_selected))

  # set annotation color
  ann_colors <- list(setNames(color_vec, attribute_key_vec))
  names(ann_colors) <- attribute_selected

  
  mat <- mat[rownames(ann_df), ]
  plotData <- as.data.frame(t(mat)) # gene is row, cell is column
  p <- pheatmap::pheatmap(
    plotData, 
    main = "Input Genes Heatmap",
    # color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(100), 

    cluster_rows = TRUE, cluster_cols = FALSE, # set to FALSE if you want to remove the dendograms
    clustering_distance_cols = 'euclidean',
    clustering_distance_rows = 'euclidean',
    clustering_method = 'ward.D', 
    
    show_colnames = FALSE, show_rownames = TRUE,
    cutree_rows = 4, cutree_cols = NA, 
    angle_row = 45, 
    annotation_col = ann_df, 
    annotation_row = NULL, 
    annotation_colors = ann_colors
  )
  obj[["plot_object_gene_expression_heatmap"]] <- p
  return(p)
})

observeEvent(input[["btn_download_gene_expression_subset_heatmap_plot"]], {
  p <- obj[["plot_object_gene_expression_heatmap"]]
  file_name <- "gene_expression_subset_heatmap"
  file_format <- input[["radiobutton_gene_expression_subset_heatmap_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["gene_expression_subset_heatmap_height"]],
    width = input[["gene_expression_subset_heatmap_width"]], 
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


############################################# ViolinPlot + BoxPlot ###########################################
output[["plot_violinplot_input_genes"]] <- renderPlot({

  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]], 
    nchar(input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]) > 0
  )

  g <- input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]]
  groupby <- input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
  plotData <- Seurat::FetchData(obj[["so_subset"]], vars=g); colnames(plotData) <- "expression"
  plotData <- plotData %>% dplyr::mutate(gene = g)
  plotData <- cbind(plotData, obj[["so_subset"]]@meta.data %>% dplyr::select(!!sym(groupby)))
  plotData[, groupby] <- factor(plotData[, groupby], levels = gtools::mixedsort(unique(plotData[, groupby])))
  num_of_attribute_value <- obj[["so_subset"]]@meta.data[, groupby] %>% unique() %>% length()

  old_groupby <- groupby
  groupby <- stringr::str_replace_all(groupby, pattern = "\\(", replacement = "_")
  groupby <- stringr::str_replace_all(groupby, pattern = "\\)", replacement = "_")
  plotData <- modify_column_name(plotData, old_name = old_groupby, new_name = groupby)

  if (num_of_attribute_value == 2) {
    # palette <- c("#FC4E07", "#00AFBB")
    palette <- "npg"
    p <- ggpubr::ggviolin(
      plotData, 
      groupby, 
      "expression", 
      fill = groupby, 
      palette = palette, 
      size = 0.5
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

    p <- p + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE) + ylab("Expression")
  } else {
    palette <- custom_colors_list$discrete[1:num_of_attribute_value]
    p <- ggpubr::ggviolin(
      plotData, 
      groupby, 
      "expression", 
      fill = groupby, 
      palette = palette, 
      size = 0.5
    ) + ylab("Expression")
  }

  p <- p + 
  ggtitle(g) + 
  theme(
    # axis.title.x = element_blank(), 
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 14), 
    axis.text.y = element_text(size = 14), 
    axis.title.x = element_blank(), 
    axis.title.y = element_text(size = 14), 
    # axis.text.x = element_blank(), 
    # panel.grid.major.x = element_blank(),
    # panel.grid.minor.x = element_blank(),
    legend.position = 'none', 
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )
  # facet_wrap("gene", ncol = 2)

  obj[["plot_object_gene_expression_violinplot"]] <- p
  return(p)
})


output[["plot_boxplot_input_genes"]] <- renderPlot({

  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]], 
    nchar(input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]) > 0
  )

  g <- input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]]
  groupby <- input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
  plotData <- Seurat::FetchData(obj[["so_subset"]], vars=g); colnames(plotData) <- "expression"
  plotData <- plotData %>% dplyr::mutate(gene = g)
  plotData <- cbind(plotData, obj[["so_subset"]]@meta.data %>% dplyr::select(!!sym(groupby)))
  plotData[, groupby] <- factor(plotData[, groupby], levels = gtools::mixedsort(unique(plotData[, groupby])))
  num_of_attribute_value <- obj[["so_subset"]]@meta.data[, groupby] %>% unique() %>% length()

  old_groupby <- groupby
  groupby <- stringr::str_replace_all(groupby, pattern = "\\(", replacement = "_")
  groupby <- stringr::str_replace_all(groupby, pattern = "\\)", replacement = "_")
  plotData <- modify_column_name(plotData, old_name = old_groupby, new_name = groupby)
  
  if (num_of_attribute_value == 2) {
    # palette <- c("#FC4E07", "#00AFBB")
    palette <- "npg"
    p <- ggpubr::ggboxplot(
      plotData, 
      groupby, 
      "expression", 
      fill = groupby, 
      palette = palette, 
      size = 0.5
    )

    stat.test <- compare_means(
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

    p <- p + stat_pvalue_manual(stat.test, label = "label", parse = TRUE) + ylab("Expression")
  } else {
    palette <- custom_colors_list$discrete[1:num_of_attribute_value]
    p <- ggpubr::ggboxplot(
      plotData, 
      groupby, 
      "expression", 
      fill = groupby, 
      palette = palette, 
      size = 0.5
    ) + ylab("Expression")
  }

  p <- p + 
  ggtitle(g) + 
  theme(
    # axis.title.x = element_blank(), 
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 14), 
    axis.text.y = element_text(size = 14), 
    axis.title.x = element_blank(), 
    axis.title.y = element_text(size = 14), 
    # axis.text.x = element_blank(), 
    # panel.grid.major.x = element_blank(),
    # panel.grid.minor.x = element_blank(),
    legend.position = 'none', 
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )
  # facet_wrap("gene", ncol = 2)

  obj[["plot_object_gene_expression_boxplot"]] <- p
  return(p)
})


observeEvent(input[["btn_download_gene_expression_subset_plot"]], {
  file_format <- input[["radiobutton_gene_expression_subset_file_format"]]

  if (input[["radiobutton_exploration_gene_expression_plot"]] == "ViolinPlot") {
    p <- obj[["plot_object_gene_expression_violinplot"]]
    pdf_name <- paste0("GeneExpression_ViolinPlot", file_format)
  } else if (input[["radiobutton_exploration_gene_expression_plot"]] == "BoxPlot") {
    p <- obj[["plot_object_gene_expression_boxplot"]]
    pdf_name <- paste0("GeneExpression_BoxPlot", file_format)
  }
  
  pdf_path <- file.path(pdf_dir, pdf_name)

  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["gene_expression_subset_plot_height"]],
    width = input[["gene_expression_subset_plot_width"]], 
    dpi = 600
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(pdf_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", pdf_name)
  
  # pdf_url <- paste0(
  #   session$clientData$url_protocol, "//",
  #   session$clientData$url_hostname, ":",
  #   session$clientData$url_port, "/",
  #   pdf_path)
  # print(pdf_url)

  # 使用JavaScript在新标签页打开
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})




######################################### Geneset Score ##############################################

output[["ui_exploration_geneset_score"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    obj[["genes_user_input"]]
  )

  picker_attributes <- get_attributes_picker_content(obj[["so_subset"]], CANDIDATE_GROUP_NAME)

  fluidRow(
    column(12, 
      myBox(
        title = "Input Geneset Score", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = TRUE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
          column(12, 
            column(6, 
              selectizeInput(
                inputId = "picker_exploration_geneset_score_attribute", 
                label = "Select an attribute of cells:", 
                choices = picker_attributes, 
                selected = picker_attributes[[1]][1], 
                width = "100%", 
                multiple = FALSE, 
                options = list(`non-selected-text` = "Choose one attribute...")
              )
            ), 
            column(6, 
              selectInput(
                inputId = "picker_exploration_geneset_score_projection",
                label = "Projection:", 
                choices = obj[["so_subset"]]@reductions %>% names(), 
                selected = find_umap_tsne_name(names(obj[["so_subset"]]@reductions)),
                multiple = FALSE
              )
            )
          ), 
          # CellDimPlot
          column(4, 
            fluidRow(
              column(12, 
                plotOutput("plot_celldimplot_geneset_score")
              )
            ), 
            br(), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "geneset_score_celldimplot_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    sliderInput(
                      inputId = "geneset_score_celldimplot_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    radioButtons(
                      inputId = "radiobutton_geneset_score_celldimplot_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_geneset_score_celldimplot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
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
          # FeaturePlot
          column(4, 
            fluidRow(
              column(12, 
                plotOutput("plot_featureplot_geneset_score")
              )
            ), 
            br(), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "geneset_score_featureplot_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    sliderInput(
                      inputId = "geneset_score_featureplot_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    radioButtons(
                      inputId = "radiobutton_geneset_score_featureplot_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_geneset_score_featureplot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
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
          # ViolinPlot
          column(4, 
            fluidRow(
              column(12, 
                plotOutput("plot_violinplot_geneset_score")
              )
            ), 
            br(), 
            fluidRow(
              column(1, 
                shinyWidgets::dropdown(
                  tagList(
                    sliderInput(
                      inputId = "geneset_score_violinplot_width",
                      label = "width:",
                      min = 1,
                      max = 40,
                      value = 6), 
                    sliderInput(
                      inputId = "geneset_score_violinplot_height",
                      label = "height:",
                      min = 1,
                      max = 40,
                      value = 8), 
                    radioButtons(
                      inputId = "radiobutton_geneset_score_violinplot_file_format", 
                      label = "Select the download file format:", 
                      choices = c(".pdf", ".png", ".svg"), 
                      inline = TRUE), 
                    bs4Dash::tooltip(
                      actionButton("btn_download_geneset_score_violinplot", "Download", icon=icon("download")), 
                      title = "Download figure.", 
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
    )
  )
})


output[["plot_celldimplot_geneset_score"]] <- renderPlot({
  # reduction_names <- obj[["so_subset"]]@reductions %>% names()
  p <- myCellDimPlot(
    so = obj[["so_subset"]], 
    group = input[["picker_exploration_geneset_score_attribute"]], 
    reduction = input[["picker_exploration_geneset_score_projection"]], 
    group_colors = NULL
  )

  obj[["plot_object_celldimplot_geneset_score"]] <- p
  return(p)
})

observeEvent(input[["btn_download_geneset_score_celldimplot"]], {
  p <- obj[["plot_object_celldimplot_geneset_score"]]
  file_name <- "geneset_score_CellDimPlot"
  file_format <- input[["radiobutton_geneset_score_celldimplot_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["geneset_score_celldimplot_height"]],
    width = input[["geneset_score_celldimplot_width"]], 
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



output[["plot_featureplot_geneset_score"]] <- renderPlot({
  shiny::req(obj[["so_subset"]])
  so_subset <- obj[["so_subset"]]
  groupby <- input[["picker_exploration_geneset_score_attribute"]]
  geneset <- intersect(obj[["genes_symbol_user_input"]], rownames(so_subset))

  withProgress(message = "Calculation in progress", detail = "This may take a while...", value = 0, {
    incProgress(1/2, 
      message = "Calculating geneset score by AUCell...", 
      detail = ""
    )

    so_subset <- run_AUCell_score(
      so_subset, 
      assay = "RNA", 
      slot = "counts", 
      geneset = geneset, 
      geneset_name = "genes_user_input"
    )

    incProgress(1/2, 
      message = "Success.", 
      detail = ""
    )
  })
  
  obj[["so_subset"]] <- so_subset
  
  p <- SeuratExtend::DimPlot2(
    obj[["so_subset"]],
    features = "AUCell_genes_user_input", 
    reduction = input[["picker_exploration_geneset_score_projection"]], 
    cols = "BuGn",
    theme = theme_umap_arrows()
  ) + ggtitle("AUCell Score")

  obj[["plot_object_featureplot_geneset_score"]] <- p

  # violinplot
  {
    plotData <- obj[["so_subset"]]@meta.data %>% dplyr::select(c("AUCell_genes_user_input", !!sym(groupby)))
    old_groupby <- groupby
    groupby <- stringr::str_replace_all(groupby, pattern = "\\(", replacement = "_")
    groupby <- stringr::str_replace_all(groupby, pattern = "\\)", replacement = "_")
    plotData <- modify_column_name(plotData, old_name = old_groupby, new_name = groupby)
    plotData[, groupby] <- factor(plotData[, groupby], levels = gtools::mixedsort(unique(plotData[, groupby])))
    num_of_attribute_value <- obj[["so_subset"]]@meta.data[, groupby] %>% unique() %>% length()

    if (num_of_attribute_value == 2) {
      # palette <- c("#FC4E07", "#00AFBB")
      palette <- "npg"
      p1 <- ggpubr::ggviolin(
        plotData, 
        x = groupby, 
        y = "AUCell_genes_user_input", 
        add = "boxplot", 
        fill = groupby, 
        palette = palette, 
        size = 0.5
      )

      stat.test <- ggpubr::compare_means(
        as.formula(glue::glue("AUCell_genes_user_input ~ `{groupby}`")), 
        data = plotData, 
        method = "wilcox.test"
      )
      stat.test <- stat.test %>% mutate(y.position = 1.3*max(plotData$AUCell_genes_user_input))
      # 自定义p value格式
      stat.test$label <- ifelse(
        stat.test$p < 0.0001, 
        paste0("Wilcoxon test, p = ", format(stat.test$p, scientific = TRUE, digits = 2)), 
        paste0("Wilcoxon test, p = ", format(stat.test$p, digits = 3))
      )

      p1 <- p1 + ggpubr::stat_pvalue_manual(stat.test, label = "label", parse = TRUE) + ylab("AUCell Score")
    } else {
      palette <- custom_colors_list$discrete[1:num_of_attribute_value]
      p1 <- ggpubr::ggviolin(
        plotData, 
        x = groupby, 
        y = "AUCell_genes_user_input", 
        add = "boxplot", 
        fill = groupby, 
        palette = palette, 
        size = 0.5
      ) + ylab("AUCell Score")
    }

    p1 <- p1 + 
      theme(
        # axis.title.x = element_blank(), 
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 14), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_blank(), 
        axis.title.y = element_text(size = 14), 
        # axis.text.x = element_blank(), 
        # panel.grid.major.x = element_blank(),
        # panel.grid.minor.x = element_blank(),
        legend.position = 'none', 
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
      # facet_wrap("gene", ncol = 2)

    obj[["plot_object_geneset_score_violinplot"]] <- p1
  }

  return(p)
})

observeEvent(input[["btn_download_geneset_score_featureplot"]], {
  p <- obj[["plot_object_featureplot_geneset_score"]]
  file_name <- "geneset_score_FeaturePlot"
  file_format <- input[["radiobutton_geneset_score_featureplot_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["geneset_score_featureplot_height"]],
    width = input[["geneset_score_featureplot_width"]], 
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


output[["plot_violinplot_geneset_score"]] <- renderPlot({
  shiny::req(obj[["plot_object_geneset_score_violinplot"]])
  return(obj[["plot_object_geneset_score_violinplot"]])
})

observeEvent(input[["btn_download_geneset_score_violinplot"]], {
  p <- obj[["plot_object_geneset_score_violinplot"]]
  file_name <- "geneset_score_ViolinPlot"
  file_format <- input[["radiobutton_geneset_score_violinplot_file_format"]]

  # 创建文件
  pdf_name <- paste0(file_name, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["geneset_score_violinplot_height"]],
    width = input[["geneset_score_violinplot_width"]], 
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





######################################### Dimensional Reduction Plot of Gene Expression in Cell Subset ###########################################
# output[["ui_figure_exploration_gene_expression_dimensional_reduction"]] <- renderUI({
#   shiny::req(
#     obj[["so_subset"]], 
#     input[["picker_exploration_gene_expression_in_cell_subset_attribute"]]
#   )

#   n <- ceiling(length(unique(obj[['so_subset']]@meta.data[, input[['picker_exploration_gene_expression_in_cell_subset_attribute']]]))/3)
#   n_px <- n * 300
#   out <- div(style = "height: 400px; overflow: auto",
#     # plotly::plotlyOutput("figure_exploration_gene_expression_dimensional_reduction", width = "100%", height = glue::glue("{n_px}px"))
#     plotOutput("figure_exploration_gene_expression_dimensional_reduction", width = "100%", height = glue::glue("{n_px}px"))
#   ) %>% shinycssloaders::withSpinner(type = 6)

#   return(out)
# })


# output[["figure_exploration_gene_expression_dimensional_reduction"]] <- renderPlot({
#   shiny::req(
#     obj[["so_subset"]], 
#     input[["picker_exploration_gene_expression_in_cell_subset_attribute"]], 
#     input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]], 
#     input[["picker_exploration_gene_expression_in_cell_subset_dimensional_reduction_projection"]]
#   )

#   gene <- input[["picker_exploration_gene_expression_dimensional_reduction_gene_name"]]

#   # p1 <- myCellDimPlot(
#   #   so = obj[["so_subset"]], 
#   #   group = input[["picker_exploration_gene_expression_in_cell_subset_attribute"]], 
#   #   reduction = input[["picker_exploration_gene_expression_in_cell_subset_dimensional_reduction_projection"]], 
#   #   group_colors = NULL, 
#   #   legend_position = "bottom"
#   # )
#   p <- myFeaturePlot(
#     obj[["so_subset"]], 
#     gene, 
#     reduction = input[["picker_exploration_gene_expression_in_cell_subset_dimensional_reduction_projection"]], 
#     wrap_key = input[["picker_exploration_gene_expression_in_cell_subset_attribute"]], 
#     layer = "data", 
#     legend_position = "bottom"
#   )

#   # ply <- plotly::ggplotly(p, tooltip = c("x", "y", "color"))

#   # p <- p1 + p2 + patchwork::plot_layout(ncol = 2, widths = c(1, 1))
#   obj[["plot_object_gene_expression_dimensional_reduction"]] <- p
#   return(p)
# })


# observeEvent(input[["btn_download_gene_expression_subset_dimenional_reduction_plot"]], {
#   p <- obj[["plot_object_gene_expression_dimensional_reduction"]]

#   # 创建pdf文件
#   pdf_name <- paste0("GeneExpression_DimensionalReduction", ".pdf")
#   pdf_path <- file.path(pdf_dir, pdf_name)

  
#   # 生成PDF
#   # pdf(pdf_file)
#   ggsave(
#     pdf_path,
#     p,
#     height = input[["gene_expression_subset_dimenional_reduction_height"]],
#     width = input[["gene_expression_subset_dimenional_reduction_width"]], 
#     dpi = 600
#   )
#   # dev.off()
  
#   # 将临时目录添加为静态资源路径
#   # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
#   resource_path <- "temp_figure"
#   addResourcePath(resource_path, dirname(pdf_path))
  
#   # 构建可访问的URL
#   pdf_url <- paste0(resource_path, "/", pdf_name)
  
#   # pdf_url <- paste0(
#   #   session$clientData$url_protocol, "//",
#   #   session$clientData$url_hostname, ":",
#   #   session$clientData$url_port, "/",
#   #   pdf_path)
#   # print(pdf_url)

#   # 使用JavaScript在新标签页打开PDF
#   shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
# })
##################################################################################################################################################





######################### GO enrichment ###############################

# observeEvent(input[["radiobutton_enrichment"]] == "GO", {
#   shiny::req(
#     obj[["genes_user_input"]], 
#     is.null(obj[["go_enrichment_df"]])
#   )

#   withProgress(
#     message = "Running enrichment Analysis...", 
#     detail = "", value = 0, {
#       incProgress(1/2, 
#         message = "Running GO enrichment...", 
#         detail = "")

#       species <- tolower(obj[["species"]])
#       go_res <- run_GO_1_offline(
#         obj[["genes_user_input"]], 
#         species = species, 
#         ont = "ALL", 
#         pAdjustMethod = "BH", 
#         pvalueCutoff = 1, 
#         qvalueCutoff = 1
#       )

#       # enrich.go <- clusterProfiler::enrichGO(
#       #   gene = obj[["genes_user_input"]], 
#       #   OrgDb = OrgDb, 
#       #   keyType = "SYMBOL", 
#       #   ont = "ALL", 
#       #   pAdjustMethod = pAdjustMethod, 
#       #   pvalueCutoff = 1, 
#       #   qvalueCutoff = 1
#       # )

#       incProgress(2/2, 
#         message = "GO Plot", 
#         detail = "")
#       plotData <- go_res@compareClusterResult %>% dplyr::filter(p.adjust < 0.05)

#       if (nrow(plotData) == 0) {
#         enrich.go.dotplot <- ggplot() +
#           geom_blank() +
#           theme_void() +
#           annotate("text", x = 0.5, y = 0.7, label = "No significant results.", size = 10)
#       } else {
#         enrich.go.dotplot <- plot_GO_1(go_res, n_term_to_show = 5)

#         # enrich.go.dotplot <- enrichplot::dotplot(
#         #   enrich.go, 
#         #   x = "GeneRatio", 
#         #   color = "p.adjust", #默认参数（x和color可以根据eG里面的内容更改）
#         #   showCategory = 5, 
#         #   split="ONTOLOGY"
#         # ) + 
#         # facet_grid(ONTOLOGY~., scale='free')
#       }
#     }
#   )
  
#   obj[["plot_object_go_enrichment_dotplot"]] <- enrich.go.dotplot
#   obj[["go_enrichment_df"]] <- go_res@compareClusterResult
# })

output[["figure_exploration_input_genes_go_enrichment"]] <- renderPlot({
  shiny::req(
    obj[["plot_object_go_enrichment_dotplot"]]
  )

  p <- obj[["plot_object_go_enrichment_dotplot"]]
  return(p)
})


######################### KEGG enrichment ###########################
# observeEvent(input[["radiobutton_enrichment"]] == "KEGG", {
#   shiny::req(
#     obj[["genes_user_input"]], 
#     is.null(obj[["kegg_enrichment_df"]])
#   )

#   withProgress(
#     message = "Running enrichment Analysis...", 
#     detail = "", value = 0, {
#       incProgress(1/2, 
#         message = "Running KEGG enrichment...", 
#         detail = "")

#       species <- tolower(obj[["species"]])
#       kegg_res <- run_KEGG_1_offline(
#         obj[["genes_user_input"]], 
#         species = species, 
#         pAdjustMethod = "BH"
#       )

#       incProgress(2/2, 
#         message = "KEGG Plot", 
#         detail = "")

#       plotData <- kegg_res@result %>% dplyr::filter(p.adjust < 0.05)

#       if (nrow(plotData) == 0) {
#         enrich.kegg.dotplot <- ggplot() +
#           geom_blank() +
#           theme_void() +
#           annotate("text", x = 0.5, y = 0.7, label = "No significant results.", size = 10)
#       } else {
#         enrich.kegg.dotplot <- plot_KEGG_1(kegg_res, n_term_to_show = 10, plottype = "dotplot")
#       }
#     }
#   )
  
#   obj[["plot_object_kegg_enrichment_dotplot"]] <- enrich.kegg.dotplot
#   obj[["kegg_enrichment_df"]] <- kegg_res@result
# })

output[["figure_exploration_input_genes_kegg_enrichment"]] <- renderPlot({
  shiny::req(
    obj[["plot_object_kegg_enrichment_dotplot"]]
  )

  p <- obj[["plot_object_kegg_enrichment_dotplot"]]
  return(p)
})


observeEvent(input[["btn_download_enrichment_plot"]], {
  if (input[["radiobutton_enrichment"]] == "GO") {
    p <- obj[["plot_object_go_enrichment_dotplot"]]
    enrichment_type <- "GO"
  } else if (input[["radiobutton_enrichment"]] == "KEGG") {
    p <- obj[["plot_object_kegg_enrichment_dotplot"]]
    enrichment_type <- "KEGG"
  }

  file_format <- input[["radiobutton_enrichment_plot_file_format"]]

  # 创建pdf文件
  pdf_name <- paste0(enrichment_type, file_format)
  pdf_path <- file.path(pdf_dir, pdf_name)
  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["enrichment_plot_height"]],
    width = input[["enrichment_plot_width"]], 
    dpi = 600
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(pdf_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", pdf_name)
  
  # pdf_url <- paste0(
  #   session$clientData$url_protocol, "//",
  #   session$clientData$url_hostname, ":",
  #   session$clientData$url_port, "/",
  #   pdf_path)
  # print(pdf_url)

  # 使用JavaScript在新标签页打开PDF
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})


output[["enrichment_result_modal_datatable"]] <- DT::renderDataTable({
  if (input[["radiobutton_enrichment"]] == "GO") {
    df <- obj[["go_enrichment_df"]]
  } else if (input[["radiobutton_enrichment"]] == "KEGG") {
    df <- obj[["kegg_enrichment_df"]]
  }

  DT::datatable(
    df, 
    rownames = FALSE,
    options = list(
      pageLength = 10,
      scrollX = TRUE,
      autoWidth = TRUE, 
      dom = 'lftip'
    )
  )
})


# 显示模态框
observeEvent(input[["btn_exploration_show_enrichment_sourcedata"]], {
  shinyjs::show("enrichment_result_table_modal")

  # 仅初始化一次拖拽
  shinyjs::runjs('
    if (!$("#enrichment_result_table_modal").data("draggable-initialized")) {
      $("#enrichment_result_table_modal").draggable({
        handle: ".modal-header",
        containment: "document"  // 改为document约束
      }).data("draggable-initialized", true);
    }
  ')

})


# 使用shinyjs添加点击事件到关闭按钮
shinyjs::runjs('
  $(document).on("click", ".close-btn", function() {
    Shiny.setInputValue("enrichment_result_table_modal_close", Math.random());
  });
')


# 点击关闭按钮关闭模态框
observeEvent(input[["enrichment_result_table_modal_close"]], {
  shinyjs::hide("enrichment_result_table_modal")
})



############################## Cell filter container ##########################
{
  # 1. 用列表保存行 id（key-val 对）
  filter_container_rows <- reactiveValues(ids = integer(0))

  observeEvent(input[["btn_add_filter"]], {
    new_id <- if (length(filter_container_rows$ids) == 0) 1L else max(filter_container_rows$ids) + 1L
    filter_container_rows$ids <- c(filter_container_rows$ids, new_id)
  })

  # 2. 前端传来的删除信号形如 "remove_1"
  observe({
    lapply(grep("^remove_\\d+$", names(input), value = TRUE), function(btn) {
      observeEvent(input[[btn]], {
        id_to_del <- as.integer(sub("^remove_(\\d+)$", "\\1", btn))
        filter_container_rows$ids <- setdiff(filter_container_rows$ids, id_to_del)
      })
    })
  })

  # 3. 根据剩余 id 渲染 UI
  output[["ui_filter_container"]] <- renderUI({
    picker_attributes <- get_attributes_picker_content(obj[["so"]], CANDIDATE_GROUP_NAME)
    lapply(filter_container_rows$ids, function(id) {
      fluidRow(
        column(5,
          selectizeInput(
           inputId = paste0("key_", id),
           label   = paste("Attribute", id, "of cells"),
           choices = picker_attributes,
           selected = gtools::mixedsort(isolate(input[[paste0("key_", id)]]) %||%
             picker_attributes[[1]][1])
          )
        ),
        column(5,
          uiOutput(paste0("val_ui_", id))),
        column(2, 
          br(),
          actionButton(
            paste0("remove_", id),
            icon=icon("times"), 
            label = "", 
            class = "btn-danger btn-xs"), 
          align="center"
        )
      )
    })
  })

  # 4. 每个 val 下拉框的动态更新
  observe({
    lapply(filter_container_rows$ids, function(id) {
      output[[paste0("val_ui_", id)]] <- renderUI({
        req(input[[paste0("key_", id)]])
        vals <- unique(obj[["so"]]@meta.data[[input[[paste0("key_", id)]]]]) %>% gtools::mixedsort()
        selected <- isolate(input[[paste0("val_", id)]]) %>% gtools::mixedsort()
        if (is.null(selected) || !all(selected %in% vals)) selected <- vals[1]
        selectizeInput(
          inputId = paste0("val_", id), 
          label = paste0("Values of attribute ", id),
          choices = vals, 
          selected = selected, 
          multiple = TRUE)
      })
    })
  })


  observeEvent(input[["btn_clear_filter"]], {
    filter_container_rows$ids = integer(0)
  })


  # 5. 过滤逻辑
  observeEvent(input[["btn_confirm_filter"]], {
    # shiny::req(length(filter_container_rows$ids))
    withProgress(
      message = 'Calculation in progress',
      detail = 'This may take a while...', value = 0, {
      
      incProgress(1/2, 
        message = "Filtering cells...", 
        detail = "")
      
      if (length(filter_container_rows$ids) == 0) {
        obj[["so_subset"]] <- obj[["so"]]
      } else {
        idx <- rep(TRUE, ncol(obj[["so"]]))
        for (id in filter_container_rows$ids) {
          key <- input[[paste0("key_", id)]]
          val <- input[[paste0("val_", id)]]
          if (is.null(key) || is.null(val) || length(val) == 0) next
          idx <- idx & (obj[["so"]]@meta.data[[key]] %in% val)
        }
        obj[["so_subset"]] <- obj[["so"]][, idx]
      }

      incProgress(2/2, 
        message = "Success.", 
        detail = ""
      )

      showNotification(glue::glue("Filter completed ({ncol(obj[['so_subset']])} cells)."), duration = 5)
      
    })
    

    
  })

}






##################################################################
############## Gene Expression (Time Series) #####################
##################################################################
output[["ui_exploration_gene_expression_time_series_box"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    obj[["genes_user_input"]]
    # any(colnames(obj[["so_subset"]]@meta.data) %in% TIME_KEYWORD)
  )

  time_attributes <- get_time_attributes(obj[["so_subset"]], TIME_KEYWORD)

  shiny::req(length(time_attributes) > 0)

  binary_attributes <- setdiff(get_binary_attributes(obj[["so_subset"]]), time_attributes)
  picker_attributes <- get_attributes_picker_content(obj[["so_subset"]], pattern_vec = CANDIDATE_GROUP_NAME, exclude_vec = c(time_attributes, binary_attributes))

  fluidRow(
    column(12, 
      myBox(
        title = "Gene Expression (Time Series)", 
        closable = FALSE, 
        status = "purple", 
        solidHeader = TRUE, 
        width = 12, 
        collapsible = TRUE, 
        collapsed = FALSE, 
        sidebar = NULL, 
        content = fluidRow(
          column(12, 
            # gene selector
            column(3, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_gene_name_time_series", 
                label = "Select a gene:", 
                choices = obj[["genes_symbol_user_input"]] %>% gtools::mixedsort(), 
                selected = gtools::mixedsort(obj[["genes_user_input"]])[1], 
                multiple = FALSE, 
                width = "100%"
              )
            ), 
            column(3, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_time_variable_time_series", 
                label = "Select a time attribute:", 
                choices = time_attributes, 
                selected = time_attributes[1], 
                width = "100%", 
                multiple = FALSE, 
                options = list(`non-selected-text` = "Choose one attribute...")
              )
            ), 
            column(3, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_attribute_time_series", 
                label = "Select a group (for facets of plot):", 
                choices = picker_attributes, 
                selected = picker_attributes[1], 
                width = "100%", 
                multiple = FALSE, 
                options = list(`non-selected-text` = "Choose one attribute...")
              )
            ), 
            column(3, 
              selectizeInput(
                inputId = "picker_exploration_gene_expression_binary_variable_time_series", 
                label = "Select a subgroup:", 
                choices = binary_attributes, 
                selected = binary_attributes[1], 
                width = "100%", 
                multiple = FALSE, 
                options = list(`non-selected-text` = "Choose one attribute...")
              )
            )
          ),
          column(12, 
            br(), 
            uiOutput("ui_exploration_gene_expression_time_series")
          )
        )
      )
    )
  )
})



output[["ui_exploration_gene_expression_up_down_regulated"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_gene_expression_attribute"]]
  )

  groupby <- input[["picker_exploration_gene_expression_attribute"]]
  
  num_of_attribute_value <- obj[["so_subset"]]@meta.data[, groupby] %>% unique() %>% length()
  # print(num_of_attribute_value)
  if (num_of_attribute_value == 2) {
    out <- fluidRow(
      br(), 
      hr(), 
      # column(12, h3("DEG"), align = "center"), 
      # column(6, 
      #   # DT::dataTableOutput("table_up_down_regulated_genes") %>% shinycssloaders::withSpinner(type = 6)
      #   reactable::reactableOutput("table_up_down_regulated_genes") %>% shinycssloaders::withSpinner(type = 6)
      # ), 
      column(6, 
        column(12, h3("DEGs"), align = "center"), 
        column(12, 
          div(style = "overflow: auto;", 
            plotOutput("figure_exploration_gene_expression_up_down_regulated", height = "700px") %>% shinycssloaders::withSpinner(type = 6)
          ) %>% shinycssloaders::withSpinner(type = 6)
        ), 
        column(1, 
          shinyWidgets::dropdown(
            tagList(
              sliderInput(
                inputId = "gene_expression_up_down_regulated_width",
                label = "width:",
                min = 1,
                max = 40,
                value = 8), 
              sliderInput(
                inputId = "gene_expression_up_down_regulated_height",
                label = "height:",
                min = 1,
                max = 40,
                value = 4), 
              bs4Dash::tooltip(
                actionButton("btn_download_gene_expression_up_down_regulated_plot", "Download", icon=icon("download")), 
                title = "Download figure.", 
                placement = "right"
              )
            ), 
            size = "xs", 
            width = "300px", 
            icon = shiny::icon("download", class = "opt"), 
            up = TRUE
          )
        ), 
        column(3, 
          actionButton(
            inputId = "btn_exploration_show_up_down_regulated_sourcedata", 
            label = "Show SourceData", 
            class = "btn-sm"), 
          # 可拖动的模态框结构
          div(
            id = "up_down_regulated_genes_table_modal",
            class = "draggable-modal",
            div(
              class = "modal-header",
              "Source Data",
              span(class = "close-btn", HTML("&times;"))
            ),
            div(
              class = "modal-content",
              reactable::reactableOutput("up_down_regulated_genes_modal_datatable")
            )
          )
        )
      ), 
      column(6, 
        uiOutput("ui_deg_enrichment")
      )
    )
  } else {
    out <- NULL
  }

  return(out)
})


# 显示模态框
observeEvent(input[["btn_exploration_show_up_down_regulated_sourcedata"]], {
  shinyjs::show("up_down_regulated_genes_table_modal")

  # 仅初始化一次拖拽
  shinyjs::runjs('
    if (!$("#up_down_regulated_genes_table_modal").data("draggable-initialized")) {
      $("#up_down_regulated_genes_table_modal").draggable({
        handle: ".modal-header",
        containment: "document"  // 改为document约束
      }).data("draggable-initialized", true);
    }
  ')

})


# 使用shinyjs添加点击事件到关闭按钮
shinyjs::runjs('
  $(document).on("click", ".close-btn", function() {
    Shiny.setInputValue("up_down_regulated_genes_table_modal_close", Math.random());
  });
')


# 点击关闭按钮关闭模态框
observeEvent(input[["up_down_regulated_genes_table_modal_close"]], {
  shinyjs::hide("up_down_regulated_genes_table_modal")
})


output[["up_down_regulated_genes_modal_datatable"]] <- reactable::renderReactable({
  shiny::req(
    obj[["up_down_regulated_genes_df"]]
  )

  df <- obj[["up_down_regulated_genes_df"]]

  # DT::datatable(
  #   df, 
  #   rownames = FALSE, 
  #   selection = "none", 
  #   options = list(
  #     serverSide = FALSE, 
  #     processing = TRUE, 
  #     searchHighlight = TRUE, 
  #     pageLength = 15,
  #     scrollX = TRUE, 
  #     ordering = FALSE, 
  #     # autoWidth = FALSE, 
  #     dom = 'ftip'
  #   )
  # ) %>% 
  # formatStyle(
  #   "user_input", 
  #   color = styleEqual(c("TRUE", "FALSE"), c("green", "red")), 
  #   fontWeight = styleEqual(c("TRUE", "FALSE"), c("bold", "bold"))
  # )

  reactable::reactable(
    df, 
    elementId = "myreactable", 
    resizable = TRUE, 
    bordered = FALSE, 
    showSortable = TRUE, 
    searchable = TRUE, 
    defaultPageSize = 10, paginationType = "jump", pagination = TRUE, highlight = TRUE, 
    columns = list(
      "trend" = reactable::colDef(
        filterable = TRUE, 
        filterInput = dataListFilter("myreactable")
      ), 
      "user_input" = reactable::colDef(
        filterable = TRUE, 
        filterInput = dataListFilter("myreactable"), 
        cell = function(value) {if (is.na(value)) "NA" else value}, 
        style = function(value) {
          if (value == "TRUE") {
            color <- "green"
          } else if (value == "FALSE")
          {
            color <- "red"
          } else {
            color <- "black"
          }
          list(color = color, fontWeight = "bold")
        }
      )
    )
  )

})


output[["figure_exploration_gene_expression_up_down_regulated"]] <- renderPlot({
  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_gene_expression_attribute"]]
  )

  so <- obj[["so_subset"]]
  groupby <- input[["picker_exploration_gene_expression_attribute"]]
  group_value <- gtools::mixedsort(so@meta.data[, groupby] %>% unique())

  withProgress(
    message = "Finding DEGs...", 
    detail = "", value = 0, {

      incProgress(1/2, 
        message = "Finding DEGs...", 
        detail = "")

      Seurat::Idents(so) <- groupby
      de_genes <- Seurat::FindMarkers(
        so, 
        ident.1 = group_value[1], 
        ident.2 = group_value[2],
        assay = Seurat::DefaultAssay(so), 
        logfc.threshold = 0.25)

      incProgress(2/2, 
        message = "Finish.", 
        detail = "")
    }
  )

  showNotification("Finding DEGs is finished.", duration = 5)

  digits <- 3
  p_extreme_small_threshold <- 1e-10

  de_genes[, "p_val"] <- format(de_genes[, "p_val"], scientific = TRUE, digits = digits) %>% as.numeric()
  de_genes[, "p_val_adj"] <- format(de_genes[, "p_val_adj"], scientific = TRUE, digits = digits) %>% as.numeric()
  df <- de_genes %>% 
    tibble::rownames_to_column(var = "gene") %>% 
    as.data.frame() %>% 
    dplyr::rename(log2FC = avg_log2FC) %>% 
    mutate("-log10(P.Value)"=-log10(`p_val_adj`)) %>% 
    mutate(trend = case_when(
      log2FC > log2(1.5) & `-log10(P.Value)` > -log10(0.05) ~ "up",
      log2FC < -log2(1.5) & `-log10(P.Value)` > -log10(0.05) ~ "down",
      TRUE ~ "non-sig")) %>%
    mutate(
      p_extreme_small = case_when(
        p_val < p_extreme_small_threshold ~ "yes", 
        .default = "no"
      )
    )
  df <- df %>% dplyr::mutate(user_input = as.character(df$gene %in% obj[["genes_user_input"]]))

  df[, "log2FC"] <- round(df[, "log2FC"], digits)
  df[, "-log10(P.Value)"] <- round(df[, "-log10(P.Value)"], digits)

  df <- modify_column_name(df, old_name = "pct.1", new_name = group_value[1])
  df <- modify_column_name(df, old_name = "pct.2", new_name = group_value[2])

  plotData1 <- df %>% dplyr::filter(p_extreme_small == "no")
	p1 <- ggplot(plotData1, aes(x = log2FC, y = `-log10(P.Value)`,color = trend)) +
	  geom_point(alpha = 0.7,aes(size=`-log10(P.Value)`)) +
	  scale_color_manual(values = c("up" = "#C6295C", "down" = "#2C6DB2",
	                                "non-sig" = "grey")) +
	  scale_size_continuous(range = c(1,3)) +
	  geom_vline(xintercept = c(-log2(1.5),log2(1.5)),
	             linetype = "dashed", color = "grey50") +
	  geom_hline(yintercept = -log10(0.05), linetype = "dashed",color = "grey50") +
	  ggrepel::geom_text_repel(
	    data = plotData1 %>% filter(p_val_adj < 0.05, abs(log2FC) > log2(1.5)),
	    aes(label = gene),
	    size = 3, 
	    segment.size = 0, 
	    max.overlaps = 10,
	    box.padding = 0.5) +
	  guides(size=guide_legend(order = 1)) +
	  labs(x = "log<sub>2</sub>(Fold Change)",
	       y = "-log<sub>10</sub>(P.Value)", 
	       color = "Trend") +
	  theme_test() +
	  theme(axis.text=element_text(color="black"),
	        axis.title = ggtext::element_markdown())

	if ("yes" %in% df[, "p_extreme_small"]) {
		plotData2 <- df %>% dplyr::filter(p_extreme_small == "yes")
		p2 <- ggplot(plotData2, aes(x = log2FC, y = `-log10(P.Value)`,color = trend)) +
		  geom_point(alpha = 0.7,aes(size=`-log10(P.Value)`)) +
		  scale_color_manual(values = c("up" = "#C6295C", "down" = "#2C6DB2",
		                                "non-sig" = "grey")) +
		  scale_size_continuous(range = c(1,3)) +
		  geom_vline(xintercept = c(-log2(1.5),log2(1.5)),
		             linetype = "dashed", color = "grey50") +
		  geom_hline(yintercept = -log10(0.05), linetype = "dashed",color = "grey50") +
		  ggrepel::geom_text_repel(
		    data = plotData2 %>% filter(p_val_adj < 0.05, abs(log2FC) > log2(1.5)),
		    aes(label = gene),
		    size = 3, 
		    segment.size=0, 
		    max.overlaps = 10,
		    box.padding = 0.5) +
		  guides(size=guide_legend(order = 1)) +
		  labs(x = "log<sub>2</sub>(Fold Change)",
		       y = "-log<sub>10</sub>(P.Value)", 
		       color = "Trend") +
		  theme_test() +
		  theme(axis.text=element_text(color="black"),
		        axis.title = ggtext::element_markdown())

		p <- p1 + p2 + plot_layout(nrow=2)
	} else {
		p <- p1
	}
	
  obj[["up_down_regulated_genes_df"]] <- df
  obj[["plot_object_up_down_regulated_genes_volcanoplot"]] <- p

  return(p)
})


observeEvent(input[["btn_download_gene_expression_up_down_regulated_plot"]], {
  p <- obj[["plot_object_up_down_regulated_genes_volcanoplot"]]

  # 创建pdf文件
  pdf_name <- paste0("DEG_VolcanoPlot", ".pdf")
  pdf_path <- file.path(pdf_dir, pdf_name)

  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["gene_expression_up_down_regulated_height"]],
    width = input[["gene_expression_up_down_regulated_width"]], 
    dpi = 600
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(pdf_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", pdf_name)
  
  # pdf_url <- paste0(
  #   session$clientData$url_protocol, "//",
  #   session$clientData$url_hostname, ":",
  #   session$clientData$url_port, "/",
  #   pdf_path)
  # print(pdf_url)

  # 使用JavaScript在新标签页打开PDF
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})


output[["ui_deg_enrichment"]] <- renderUI({
  if (obj[["run_deg_enrichment_flag"]] == FALSE) {
    out <- div(
      style = "display: flex; justify-content: center; align-items: center; height: 500px;",
      actionButton("btn_exploration_run_deg_enrichment", "Run enrichment analysis for DEGs", disabled = FALSE)
    )
  } else {
    out <- fluidRow(
      column(12, h3("Enrichment of DEGs"), align = "center"), 
      column(12, 
        div(style = "overflow: auto;", 
          plotOutput("figure_exploration_gene_expression_up_down_regulated_enrichment", height = "700px") %>% shinycssloaders::withSpinner(type = 6)
        ) %>% shinycssloaders::withSpinner(type = 6)
      ), 
      column(1, 
        shinyWidgets::dropdown(
          tagList(
            sliderInput(
              inputId = "gene_expression_up_down_regulated_enrichment_width",
              label = "width:",
              min = 1,
              max = 40,
              value = 8), 
            sliderInput(
              inputId = "gene_expression_up_down_regulated_enrichment_height",
              label = "height:",
              min = 1,
              max = 40,
              value = 4), 
            bs4Dash::tooltip(
              actionButton("btn_download_gene_expression_up_down_regulated_enrichment_plot", "Download", icon=icon("download")), 
              title = "Download figure.", 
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
  }

  return(out)
  
})


observeEvent(input[["btn_exploration_run_deg_enrichment"]], {
  obj[["run_deg_enrichment_flag"]] <- TRUE
})


output[["figure_exploration_gene_expression_up_down_regulated_enrichment"]] <- renderPlot({
  shiny::req(
    obj[["so_subset"]], 
    obj[["up_down_regulated_genes_df"]], 
    input[["picker_exploration_gene_expression_attribute"]]
  )

  so <- obj[["so_subset"]]
  groupby <- input[["picker_exploration_gene_expression_attribute"]]
  group_value <- gtools::mixedsort(so@meta.data[, groupby] %>% unique())

  df <- obj[["up_down_regulated_genes_df"]]

  p_val_threshold <- 0.05
  top_k_degs <- 300
  abs_log2FC_threshold <- 0.5

  g1_degs <- df %>% 
    dplyr::filter(log2FC > abs_log2FC_threshold) %>% 
    dplyr::filter(p_val < p_val_threshold) %>% 
    head(top_k_degs) %>% 
    pull(gene) # up regulate
  g2_degs <- df %>% 
    dplyr::filter(log2FC < -abs_log2FC_threshold) %>% 
    dplyr::filter(p_val < p_val_threshold) %>% 
    head(top_k_degs) %>% 
    pull(gene) # down regulate

  species <- tolower(obj[["species"]])
  if (species == "human") {
    OrgDb <- "org.Hs.eg.db"
    enrichr_dbs <- obj[["enrichr_dbs_human"]]
    gprofiler_organism <- "hsapiens"
    organism <- "hsa"
  } else if (species == "mouse") {
    OrgDb <- "org.Mm.eg.db"
    enrichr_dbs <- obj[["enrichr_dbs_mouse"]]
    gprofiler_organism <- "mmusculus"
    organism <- "mmu"
  }
  pAdjustMethod <- "BH"

  withProgress(
    message = "Running enrichment Analysis...", 
    detail = "", value = 0, {
      incProgress(1/2, 
        message = "Running GO enrichment...", 
        detail = ""
      )

      enrich.go.g1 <- clusterProfiler::enrichGO(
        gene = g1_degs, 
        OrgDb = OrgDb, 
        keyType = "SYMBOL", 
        ont = "ALL", 
        pAdjustMethod = pAdjustMethod, 
        pvalueCutoff = 1, 
        qvalueCutoff = 1
      )
      enrich.go.g2 <- clusterProfiler::enrichGO(
        gene = g2_degs, 
        OrgDb = OrgDb, 
        keyType = "SYMBOL", 
        ont = "ALL", 
        pAdjustMethod = pAdjustMethod, 
        pvalueCutoff = 1, 
        qvalueCutoff = 1
      )

      ## plot
      {
        go_type <- "BP"  # BP, CC, MF
        g1_go_res <- enrich.go.g1@result %>% dplyr::filter(ONTOLOGY %in% go_type)
        g2_go_res <- enrich.go.g2@result %>% dplyr::filter(ONTOLOGY %in% go_type)
        g1_go_res <- g1_go_res[order(g1_go_res$pvalue),]
        g2_go_res <- g2_go_res[order(g2_go_res$pvalue),]

        g1_go_res <- head(g1_go_res, 8)
        g1_go_res$group <- group_value[1]
        g1_go_res$indicate <- 1

        g2_go_res <- head(g2_go_res, 8)
        g2_go_res$group <- group_value[2]
        g2_go_res$indicate <- -1

        dat <- rbind(g1_go_res, g2_go_res)
        dat$pvalue <- -log10(dat$pvalue)
        # dat$pvalue <- dat$pvalue * dat$group
        # dat <- dat[order(dat$pvalue, decreasing = F),];
        # dat$group <- ifelse(dat$group > 0, 'g1', 'g2')
        dat$Description <- factor(dat$Description, levels = unique(dat$Description))
        #Plot
        mytheme = theme(axis.text.x = element_text(hjust = 0.5,size = 20), 
                        axis.ticks.y = element_blank(),
                        axis.text.y = element_text(size = 20), 
                        axis.title.x = element_text(size = 20), 
                        axis.title.y = element_text(size = 20), 
                        axis.line = element_line(linewidth = 1),
                        plot.margin = unit(c(1,1,1,1), "cm"),
                        plot.title = element_text(hjust = 0.5,size =  22),
                        legend.title = element_blank(), 
                        legend.text = element_text(size = 22), 
                        legend.position = "right",
                        legend.background = element_rect(fill = 'transparent'))

        g1 <- group_value[1]
        g2 <- group_value[2]

        p <- ggplot(data = dat,aes(x = Description, y = pvalue, fill = group)) +
              geom_col() +
              #geom_hline(yintercept = c(-2,2),color = 'grey',size = 2,lty = 'dashed') + 
              coord_flip() +
              #geom_text(aes(label = GeneRatio),size =6) + 
              scale_x_discrete(limits = rev) +  # 关键修改：反转x轴水平
              scale_fill_manual(values = setNames(c('#A71981', '#77C1EC'), c(group_value[1], group_value[2]))) +
              labs(x = NULL, y = bquote("-"~Log[10]~"(P value)"), title = glue::glue("GO Term Enrichment ({go_type})")) + 
              theme_bw() + 
              mytheme
      }

      incProgress(2/2, 
        message = "Finish.", 
        detail = ""
      )
      Sys.sleep(0.5)
    }
  )
  



    obj[["plot_object_up_down_regulated_genes_enrichment_barplot"]] <- p
    return(p)
})


observeEvent(input[["btn_download_gene_expression_up_down_regulated_enrichment_plot"]], {
  p <- obj[["plot_object_up_down_regulated_genes_enrichment_barplot"]]

  # 创建pdf文件
  pdf_name <- paste0("DEG_Enrichment_Barplot", ".pdf")
  pdf_path <- file.path(pdf_dir, pdf_name)

  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["gene_expression_up_down_regulated_enrichment_height"]],
    width = input[["gene_expression_up_down_regulated_enrichment_width"]], 
    dpi = 600
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(pdf_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", pdf_name)
  
  # pdf_url <- paste0(
  #   session$clientData$url_protocol, "//",
  #   session$clientData$url_hostname, ":",
  #   session$clientData$url_port, "/",
  #   pdf_path)
  # print(pdf_url)

  # 使用JavaScript在新标签页打开PDF
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})


output[["ui_exploration_gene_expression_time_series"]] <- renderUI({
  shiny::req(
    obj[["so_subset"]], 
    # any(colnames(obj[["so_subset"]]@meta.data) %in% TIME_KEYWORD)
    length(find_elements(TIME_KEYWORD, table = colnames(obj[["so_subset"]]@meta.data))) > 0
  )

  out <- fluidRow(
    column(12, h3("Time Series LinePlot"), align = "center"), 
    column(12, 
      div(style = "overflow: auto;", 
        # plotly::plotlyOutput("figure_exploration_gene_expression_time_series")
        plotOutput("figure_exploration_gene_expression_time_series")
      ) %>% shinycssloaders::withSpinner(type = 6)
    ), 
    column(1, 
      shinyWidgets::dropdown(
        tagList(
          sliderInput(
            inputId = "gene_expression_subset_time_series_width",
            label = "width:",
            min = 1,
            max = 40,
            value = 8), 
          sliderInput(
            inputId = "gene_expression_subset_time_series_height",
            label = "height:",
            min = 1,
            max = 40,
            value = 4), 
          bs4Dash::tooltip(
            actionButton("btn_download_gene_expression_subset_time_series_plot", "Download", icon=icon("download")), 
            title = "Download figure.", 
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


output[["figure_exploration_gene_expression_time_series"]] <- renderPlot({

  shiny::req(
    obj[["so_subset"]], 
    input[["picker_exploration_gene_expression_gene_name_time_series"]], 
    nchar(input[["picker_exploration_gene_expression_attribute_time_series"]]) > 0
  )



  so <- obj[["so_subset"]]
  gene <- input[["picker_exploration_gene_expression_gene_name_time_series"]]

  time_variable <- input[["picker_exploration_gene_expression_time_variable_time_series"]]
  binary_variable <- input[["picker_exploration_gene_expression_binary_variable_time_series"]]
  group <- input[["picker_exploration_gene_expression_attribute_time_series"]]


  # group_value <- gtools::mixedsort(unique(so@meta.data[, group]))
  # Seurat::Idents(so) <- "Sex"
  # tmp_male <- subset(so, idents = "Male", invert = FALSE)
  # tmp_female <- subset(so, idents = "Female", invert = FALSE)
  # resDf <- data.frame(Expression=NULL, gene=NULL, Eday=NULL, Sex=NULL, group=NULL)
  # for (ct in group_value) {
  #   # male
  #   Seurat::Idents(tmp_male) <- group
  #   tmpSo <- subset(x = tmp_male, idents = ct, invert=FALSE)
  #   if ((gene %in% rownames(tmpSo)) == FALSE) {
  #     print(glue::glue("{gene} is not found"))
  #     next
  #   }
  #   gene_male_df <- data.frame(
  #     Expression=tmpSo[gene, ]@assays$RNA@data %>% as.vector(), 
  #     gene=gene,
  #     Eday=tmpSo@meta.data[, "Eday"], 
  #     Sex="Male", 
  #     group=ct)
  #   # female
  #   Seurat::Idents(tmp_female) <- group
  #   tmpSo <- subset(x = tmp_female, idents = ct, invert=FALSE)
  #   if ((gene %in% rownames(tmpSo)) == FALSE) {
  #     print(glue::glue("{gene} is not found"))
  #     next
  #   }
  #   gene_female_df <- data.frame(
  #     Expression=tmpSo[gene, ]@assays$RNA@data %>% as.vector(), 
  #     gene=gene,
  #     Eday=tmpSo@meta.data[, "Eday"], 
  #     Sex="Female", 
  #     group=ct)

  #   resDf <- rbind(resDf, gene_male_df, gene_female_df)
  # }

  # time_variable <- colnames(so@meta.data)[(colnames(so@meta.data) %in% TIME_KEYWORD)][1]

  # if (any(colnames(so@meta.data) %in% SEX_KEYWORD)) {
  #   binary_variable <- colnames(so@meta.data)[(colnames(so@meta.data) %in% SEX_KEYWORD)]
  # } else {
  #   if (any(apply(so@meta.data, 2, FUN=function(l){length(unique(l))}) == 2)) {
  #     binary_variable <- names(which(apply(so@meta.data, 2, FUN=function(l){length(unique(l))}) == 2))
  #   } else {
  #     binary_variable <- NULL
  #   }
  # }

  # binary_variable <- setdiff(binary_variable, c(group, time_variable))[1]

  # print(time_variable)
  # print(binary_variable)
  # print(group)
  
  # shiny::req(binary_variable)


  expr <- Seurat::FetchData(so, vars = gene, slot = "data")
  expr <- expr %>% dplyr::rename(Expression = gene) %>% dplyr::mutate(gene = gene)
  resDf <- cbind(so@meta.data, expr)

  # print(group)
  # print(time_variable)
  # print(binary_variable)

  if (group %in% c(time_variable, binary_variable)) {
    plotData <- resDf %>% 
      dplyr::group_by(gene, !!sym(time_variable), !!sym(binary_variable)) %>% 
      dplyr::summarise(
        Mean = mean(Expression), 
        SE = sd(Expression)/sqrt(n())
      ) %>% 
      as.data.frame()
  } else {
    plotData <- resDf %>% 
      dplyr::group_by(gene, !!sym(time_variable), !!sym(binary_variable), !!sym(group)) %>% 
      dplyr::summarise(
        Mean = mean(Expression), 
        SE = sd(Expression)/sqrt(n())
      ) %>% 
      as.data.frame()
  }

  plotData[, group] <- as.character(plotData[, group])
  plotData[, group] <- factor(plotData[, group], levels = gtools::mixedsort(unique(plotData[, group])))

  plotData[, time_variable] <- as.character(plotData[, time_variable])
  plotData[, time_variable] <- factor(plotData[, time_variable], levels = gtools::mixedsort(unique(plotData[, time_variable])))

  plotData[, binary_variable] <- as.character(plotData[, binary_variable])
  plotData[, binary_variable] <- factor(plotData[, binary_variable], levels = gtools::mixedsort(unique(plotData[, binary_variable])))

  binary_colors <- c("#fe97fd", "#33c9fc")
  binary_linetypes <- c("solid", "dashed")

  p <- ggplot(
    plotData, 
    aes(
      x = !!sym(time_variable), 
      y = Mean, 
      color = !!sym(binary_variable),
      group = !!sym(binary_variable), 
      linetype = !!sym(binary_variable))) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    # geom_errorbar(aes(ymin = Mean-SE, ymax = Mean+SE), width = 0.2) +
    scale_color_manual(values = binary_colors) +
    scale_linetype_manual(values = binary_linetypes) + 
    labs(
      # title = glue::glue("{gene} Expression in {celltype}"),
      x = NULL,
      y = NULL,
      title = gene, 
      color = binary_variable
    ) +
    # theme_minimal() +
    theme(
      axis.text.x = element_text(size = 14), 
      axis.text.y = element_text(size = 14), 
      axis.line = element_line(color = "black", linewidth = 0.5), 
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.position = "right", 
      legend.text = element_text(size = 14), 
      legend.title = element_text(size = 14), 
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(), 
      strip.text.x = element_text(
        size = 14, color = "black", face = "bold"), 
      strip.text.y = element_text(
        size = 14, color = "black", face = "bold"), 
      strip.background.x = element_rect(
       color="black", fill="white", linewidth=1.5, linetype="solid"),
      strip.background.y = element_rect(
       color="black", fill="white", linewidth=1.5, linetype="solid")
    ) +
    facet_wrap(group, scales = "free_y")

  # ply <- plotly::ggplotly(p, tooltip = c("x", "y", "color"))

  obj[["plot_object_gene_expression_time_series_lineplot"]] <- p

  return(p)
})


observeEvent(input[["btn_download_gene_expression_subset_time_series_plot"]], {
  p <- obj[["plot_object_gene_expression_time_series_lineplot"]]

  # 创建pdf文件
  pdf_name <- paste0("TimeSeries_LinePlot", ".pdf")
  pdf_path <- file.path(pdf_dir, pdf_name)

  
  # 生成PDF
  # pdf(pdf_file)
  ggsave(
    pdf_path,
    p,
    height = input[["gene_expression_subset_time_series_height"]],
    width = input[["gene_expression_subset_time_series_width"]], 
    dpi = 600
  )
  # dev.off()
  
  # 将临时目录添加为静态资源路径
  # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
  resource_path <- "temp_figure"
  addResourcePath(resource_path, dirname(pdf_path))
  
  # 构建可访问的URL
  pdf_url <- paste0(resource_path, "/", pdf_name)
  
  # pdf_url <- paste0(
  #   session$clientData$url_protocol, "//",
  #   session$clientData$url_hostname, ":",
  #   session$clientData$url_port, "/",
  #   pdf_path)
  # print(pdf_url)

  # 使用JavaScript在新标签页打开PDF
  shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
})









##########################################################################
########################## Correlation Plot Box ##########################
##########################################################################
{
  output[["ui_exploration_gene_expression_corplot_box"]] <- renderUI({
    shiny::req(
      obj[["so_subset"]], 
      obj[["genes_user_input"]]
    )

    picker_attributes <- get_attributes_picker_content(obj[["so_subset"]], pattern_vec = CANDIDATE_GROUP_NAME)

    fluidRow(
      column(12, 
        myBox(
          title = "Gene Correlation", 
          closable = FALSE, 
          status = "purple", 
          solidHeader = TRUE, 
          width = 12, 
          collapsible = TRUE, 
          collapsed = FALSE, 
          sidebar = NULL, 
          content = fluidRow(
            column(12, 
              # gene selector
              column(4, 
                selectizeInput(
                  inputId = "picker_exploration_corplot_gene_name_1", 
                  label = "Select gene 1:", 
                  choices = obj[["genes_symbol_user_input"]] %>% gtools::mixedsort(), 
                  selected = gtools::mixedsort(obj[["genes_symbol_user_input"]])[1], 
                  multiple = FALSE, 
                  width = "100%"
                )
              ), 
              column(4, 
                selectizeInput(
                  inputId = "picker_exploration_corplot_gene_name_2", 
                  label = "Select gene 2:", 
                  choices = obj[["genes_symbol_user_input"]] %>% gtools::mixedsort(), 
                  selected = gtools::mixedsort(obj[["genes_symbol_user_input"]])[2], 
                  multiple = FALSE, 
                  width = "100%"
                )
              ), 
              column(4, 
                selectizeInput(
                  inputId = "picker_exploration_gene_expression_attribute_corplot", 
                  label = "Select an attribute:", 
                  choices = picker_attributes, 
                  selected = picker_attributes[1], 
                  width = "100%", 
                  multiple = FALSE, 
                  options = list(`non-selected-text` = "Choose one attribute...")
                )
              )
            ),
            column(12, 
              br(), 
              fluidRow(
                column(12, 
                  div(
                    # style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;", 
                    style = "height: 400px; overflow: auto; box-sizing: border-box;", 
                    plotOutput(
                      "figure_exploration_corplot", 
                      height = "400px"
                    )
                  ) %>% shinycssloaders::withSpinner(type = 6)
                ), 
                column(1, 
                  shinyWidgets::dropdown(
                    tagList(
                      sliderInput(
                        inputId = "corplot_width",
                        label = "width:",
                        min = 1,
                        max = 40,
                        value = 8), 
                      sliderInput(
                        inputId = "corplot_height",
                        label = "height:",
                        min = 1,
                        max = 40,
                        value = 4), 
                      radioButtons(
                        inputId = "radiobutton_corplot_file_format", 
                        label = "Select the download file format:", 
                        choices = c(".pdf", ".png", ".svg"), 
                        inline = TRUE), 
                      bs4Dash::tooltip(
                        actionButton("btn_download_corplot_plot", "Download", icon=icon("download")), 
                        title = "Download figure.", 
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
      )
    )
  })


  output[["figure_exploration_corplot"]] <- renderPlot({
    gene1 <- input[["picker_exploration_corplot_gene_name_1"]]
    gene2 <- input[["picker_exploration_corplot_gene_name_2"]]
    groupby <- input[["picker_exploration_gene_expression_attribute_corplot"]]

    if (identical(gene1, gene2)) {
      plotData <- Seurat::FetchData(obj[["so_subset"]], vars=c(gene1))
    } else {
      plotData <- Seurat::FetchData(obj[["so_subset"]], vars=c(gene1, gene2))
    }

    plotData <- cbind(plotData, obj[["so_subset"]]@meta.data %>% dplyr::select(!!sym(groupby)))

    p <- ggplot2::ggplot(plotData, aes(x= !!sym(gene1), y = !!sym(gene2))) + 
      geom_smooth(method="lm") +
      geom_point(size = 1.2) +
      facet_wrap(~ .data[[groupby]]) +
      ggpubr::stat_cor(method = "spearman") + 
      theme(
        axis.text.x = element_text(size = 14), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 14), 
        axis.title.y = element_text(size = 14), 
        axis.line = element_line(color = "black", linewidth = 0.5), 
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        legend.position = "right", 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 14), 
        # panel.grid.major = element_blank(),
        # panel.grid.minor = element_blank(), 
        strip.text.x = element_text(
          size = 14, color = "black", face = "bold"), 
        strip.text.y = element_text(
          size = 14, color = "black", face = "bold"), 
        strip.background.x = element_rect(
         color="black", fill="white", linewidth=1.5, linetype="solid"),
        strip.background.y = element_rect(
         color="black", fill="white", linewidth=1.5, linetype="solid")
      )

    obj[["plot_object_gene_corplot"]] <- p

    return(p)
  })

  observeEvent(input[["btn_download_corplot_plot"]], {
    p <- obj[["plot_object_gene_corplot"]]
    file_name <- "gene_correlation_plot"
    file_format <- input[["radiobutton_corplot_file_format"]]

    # 创建文件
    pdf_name <- paste0(file_name, file_format)
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    # 生成PDF
    # pdf(pdf_file)
    ggsave(
      pdf_path,
      p,
      height = input[["corplot_height"]],
      width = input[["corplot_width"]], 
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








