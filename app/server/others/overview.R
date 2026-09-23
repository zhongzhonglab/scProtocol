# get_n_row <- function(x) {shang<-x %/% 3; yu <- x %% 3; if (yu < 3 && yu > 0) {return(shang+1)} else {return(shang)}}

# observe({
#   if (length(input[["picker_overview_gene_expression_all_cells_gene_name"]]) == 0) {
#     obj[["height"]] <- "400px"
#   } else {
#     n <- get_n_row(length(input[["picker_overview_gene_expression_all_cells_gene_name"]]))
#     obj[["height"]] <- as.character(glue::glue("{400*n}px"))
#   }
#   print(obj[["height"]])
# })


output[["ui_overview"]] <- renderUI({
  if (is.null(obj[["so"]])) {
    out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
  } else {
    obj[["gene_vec"]] <- obj[["so"]] %>% rownames() %>% sort()
    picker_attributes <- get_attributes_picker_content(obj[["so"]], CANDIDATE_GROUP_NAME)
    out <- fluidRow(column(12, div(strongTitleHTML("Overview")), align = "center"))
    out <- list(
      out, 
      hr(), 
      fluidRow(
        column(12, 
          myBox(
            title = "Cell/Gene Overview", 
            closable = FALSE, 
            status = "purple", 
            solidHeader = TRUE, 
            width = 12, 
            collapsible = TRUE, 
            collapsed = FALSE, 
            sidebar = NULL, 
            content = 
              fluidRow(
                column(12, 
                  column(4, 
                    selectInput(
                      inputId = "picker_overview_dimensional_reduction_attribute", 
                      label = "Select an attribute of cells:", 
                      choices = picker_attributes,
                      selected = picker_attributes[[1]][1]
                    )
                  ), 
                  column(4, 
                    selectInput(
                      inputId = "picker_overview_projection_method", 
                      label = "Projection:", 
                      choices = obj[["so"]]@reductions %>% names(), 
                      selected = find_umap_tsne_name(names(obj[["so"]]@reductions)), 
                      multiple=FALSE
                    )
                  ), 
                  column(4, 
                    shinyWidgets::virtualSelectInput(
                      inputId = "picker_overview_gene_expression_all_cells_gene_name", 
                      label = "Select gene(s):", 
                      choices = obj[["gene_vec"]], 
                      selected = NULL, 
                      multiple = TRUE, 
                      search = TRUE, 
                      width = "100%", 
                      inline = FALSE, 
                      maxValues = 18
                    )
                  )
                ), 
                column(6, 
                  conditionalPanel(
                    condition = "input.radiobutton_overview_cell_plot == 'Dimensional reduction plot'", 
                    fluidRow(
                      # column(6, 
                      #   prettyRadioButtons(
                      #     inputId = "radiobtn_select_candidate_or_other_group_dimensional_reduction", 
                      #     label = "Select candidate or other attributes to display:", 
                      #     choices = c("Candidate attributes", "Other attributes"), 
                      #     selected = "Candidate attributes", 
                      #     inline = TRUE, 
                      #     status = "primary", 
                      #     fill = TRUE
                      #   )
                      # ), 
                      # column(6, 
                      #   conditionalPanel(
                      #     condition = "input.radiobtn_select_candidate_or_other_group_dimensional_reduction == 'Candidate attributes'", 
                      #     selectInput(
                      #       inputId = "picker_candidate_group_dimensional_reduction", 
                      #       label = "Select an attribute of cells:", 
                      #       choices = getCandidateGroupNames(obj[["so"]]), 
                      #       selected = getCandidateGroupNames(obj[["so"]])[1])
                      #   ), 
                      #   conditionalPanel(
                      #     condition = "input.radiobtn_select_candidate_or_other_group_dimensional_reduction == 'Other attributes'", 
                      #     selectInput(
                      #       inputId = "picker_other_group_dimensional_reduction", 
                      #       label = "Select an attribute of cells:", 
                      #       choices = getOtherGroupNames(obj[["so"]]),
                      #       selected = getOtherGroupNames(obj[["so"]])[1])
                      #   )
                      # ), 
                      br(), 
                      column(12, 
                        plotOutput("figure_overview_dimensional_reduction") %>% shinycssloaders::withSpinner(type = 6)
                      )
                    )
                  ), 
                  conditionalPanel(
                    condition = "input.radiobutton_overview_cell_plot == 'Cell composition plot'", 
                    fluidRow(
                      column(12, 
                        plotOutput("figure_overview_cell_composition_stacked_barplot") %>% shinycssloaders::withSpinner(type = 6)
                      ), 
                      br(), 
                      column(12, 
                        div(
                          style = "display: flex; align-items: center; margin-top:20px; margin-bottom:20px; margin-left:6px;",  # 使用 Flexbox 布局
                          tags$label("Select an attribute name (x axis):", style = "margin-bottom:15px; margin-right:10px;"), 
                          selectInput(
                            inputId = "picker_group1", 
                            label = NULL, 
                            choices = picker_attributes,
                            selected = tail(picker_attributes[[1]], 1), 
                            width = "500px"
                          )
                        )
                      )
                    )
                  ), 
                  column(12, 
                    radioButtons(
                      "radiobutton_overview_cell_plot", 
                      label = NULL, 
                      choices = c("Dimensional reduction plot", "Cell composition plot"), 
                      inline = TRUE), 
                    align = "center"
                  ), 
                  column(1, 
                    shinyWidgets::dropdown(
                      tagList(
                        sliderInput(
                          inputId = "overview_cell_plot_width",
                          label = "width:",
                          min = 1,
                          max = 40,
                          value = 8), 
                        sliderInput(
                          inputId = "overview_cell_plot_height",
                          label = "height:",
                          min = 1,
                          max = 40,
                          value = 6), 
                        radioButtons(
                          inputId = "radiobutton_overview_cell_plot_file_format", 
                          label = "Select the download file format:", 
                          choices = c(".pdf", ".png", ".svg"), 
                          inline = TRUE), 
                        bs4Dash::tooltip(
                          actionButton("btn_download_overview_cell_plot", "Download", icon=icon("download")), 
                          title = "Download figure (pdf).", 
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
                column(6, 
                  conditionalPanel(
                    condition = "input.radiobutton_overview_gene_plot == 'ViolinPlot'", 
                    uiOutput("ui_figure_overview_violinplot")
                    
                  ), 
                  conditionalPanel(
                    condition = "input.radiobutton_overview_gene_plot == 'DotPlot'", 
                    uiOutput("ui_figure_overview_dotplot")
                    
                  ), 
                  conditionalPanel(
                    condition = "input.radiobutton_overview_gene_plot == 'Dimensional reduction plot'", 
                    uiOutput("ui_figure_overview_featureplot")
                  ), 
                  br(), 
                  column(12, 
                    radioButtons(
                      "radiobutton_overview_gene_plot", 
                      label = NULL, 
                      choices = c("ViolinPlot", "DotPlot", "Dimensional reduction plot"), 
                      inline = TRUE), 
                    align = "center"
                  ), 
                  column(1, 
                    shinyWidgets::dropdown(
                      tagList(
                        conditionalPanel(
                          condition = "input.radiobutton_overview_gene_plot == 'Dimensional reduction plot'", 
                          selectInput(
                            inputId = "picker_overview_gene_expression_dr_ncol", 
                            label = "ncol:", 
                            choices = c(2, 3, 4),
                            selected = 2
                          )
                        ), 
                        sliderInput(
                          inputId = "overview_gene_plot_width",
                          label = "width:",
                          min = 1,
                          max = 40,
                          value = 8), 
                        sliderInput(
                          inputId = "overview_gene_plot_height",
                          label = "height:",
                          min = 1,
                          max = 40,
                          value = 6), 
                        radioButtons(
                          inputId = "radiobutton_overview_gene_plot_file_format", 
                          label = "Select the download file format:", 
                          choices = c(".pdf", ".png", ".svg"), 
                          inline = TRUE), 
                        bs4Dash::tooltip(
                          actionButton("btn_download_overview_gene_plot", "Download", icon=icon("download")), 
                          title = "Download figure (pdf).", 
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
              )  # End content parameter          
          )
        )
      ), 
      hr(), 
      # fluidRow(
      #   column(12, 
      #     myBox(
      #       title = "DEGs in Cluster", 
      #       closable = FALSE, 
      #       status = "purple", 
      #       solidHeader = TRUE, 
      #       width = 12, 
      #       collapsible = TRUE, 
      #       collapsed = FALSE, 
      #       sidebar = NULL, 
      #       content = 
      #         fluidRow(
      #           column(12, 
      #             column(6, 
      #               selectInput(
      #                 inputId = "picker_overview_cluster_attribute", 
      #                 label = "Select a cluster of cells:", 
      #                 choices = picker_attributes,
      #                 selected = picker_attributes[[1]][1]
      #               )
      #             ), 
      #             column(6, 
      #               selectInput(
      #                 inputId = "picker_overview_compared_group_attribute", 
      #                 label = "Select a Compared Group for DEGs:", 
      #                 choices = getCellBinaryAttributes(obj[["so"]]),
      #                 selected = NULL
      #               )
      #             )
      #           ), 
      #           column(12, 
      #             plotOutput("figure_overview_degs_in_cluster") %>% shinycssloaders::withSpinner(type = 6)
      #           ), 
      #           column(1, 
      #             shinyWidgets::dropdown(
      #               tagList(
      #                 sliderInput(
      #                   inputId = "degs_in_cluster_width",
      #                   label = "width:",
      #                   min = 1,
      #                   max = 40,
      #                   value = 8), 
      #                 sliderInput(
      #                   inputId = "degs_in_cluster_height",
      #                   label = "height:",
      #                   min = 1,
      #                   max = 40,
      #                   value = 4), 
      #                 bs4Dash::tooltip(
      #                   actionButton("btn_download_degs_in_cluster_plot", "Download", icon=icon("download")), 
      #                   title = "Download figure (pdf).", 
      #                   placement = "right"
      #                 )
      #               ), 
      #               size = "xs", 
      #               width = "300px", 
      #               icon = shiny::icon("download", class = "opt"), 
      #               up = TRUE
      #             )
      #           ), 
      #           column(3, 
      #             actionButton(
      #               inputId = "btn_overview_show_degs_in_cluster_sourcedata", 
      #               label = "Show SourceData", 
      #               class = "btn-sm"), 
      #             # 可拖动的模态框结构
      #             div(
      #               id = "degs_in_cluster_table_modal",
      #               class = "draggable-modal",
      #               div(
      #                 class = "modal-header",
      #                 "Source Data",
      #                 span(class = "close-btn", HTML("&times;"))
      #               ),
      #               div(
      #                 class = "modal-content",
      #                 DT::dataTableOutput("degs_in_cluster_modal_datatable")
      #               )
      #             )
      #           )
      #         )  # End content parameter          
      #     )
      #   )
      # ), 
      # hr(), 
      uiOutput("ui_overview_markers"), 
      hr(), 
      fluidRow(
        column(12, 
          myBox(
            title = "Cell Metadata", 
            closable = FALSE, 
            status = "purple", 
            solidHeader = TRUE, 
            width = 12, 
            collapsible = TRUE, 
            collapsed = FALSE, 
            content = uiOutput("ui_cell_metadata")
          )
        )
      ), 
      hr(), 
      fluidRow(
        column(12, 
          myBox(
            title = "Gene Summary", 
            closable = FALSE, 
            status = "purple", 
            solidHeader = TRUE, 
            width = 12, 
            collapsible = TRUE, 
            collapsed = FALSE, 
            content = uiOutput("ui_gene_summary")
          )
        )
      ), 
      hr(), 
      fluidRow(
        column(12, 
          myBox(
            title = "QC Metrics of Samples", 
            closable = FALSE, 
            status = "purple", 
            solidHeader = TRUE, 
            width = 12, 
            collapsible = TRUE, 
            collapsed = FALSE, 
            content = uiOutput("ui_overview_qc_metrics") %>% shinycssloaders::withSpinner(type = 6)
          )
        )
      )
    )
  }
  
  return(out)
})


# DEGs in Cluster
{
  output[["figure_overview_degs_in_cluster"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_cluster_attribute"]], 
      input[["picker_overview_compared_group_attribute"]]
    )

    p_threshold <- 0.01
    so <- obj[["so"]]

    groupby_cluster <- input[["picker_overview_cluster_attribute"]]
    groupby_deg <- input[["picker_overview_compared_group_attribute"]]

    withProgress(
      message = "Finding DEGs...", 
      detail = "", value = 0, {
        incProgress(1/2, 
          message = "Finding DEGs...", 
          detail = ""
        )
        group_deg_values <- gtools::mixedsort(so@meta.data[, groupby_deg] %>% unique()) %>% as.character()
        Seurat::Idents(so) <- factor(so@meta.data[, groupby_cluster], levels = gtools::mixedsort(so@meta.data[, groupby_cluster] %>% unique()))
        so.deg <- lapply(gtools::mixedsort(unique(Seurat::Idents(so))), function(i) {

          so_sub <- subset(so, idents = i, invert = FALSE)

          Seurat::Idents(so_sub) <- groupby_deg

          # print(group_deg_values)
          # print(so_sub@meta.data[, groupby_deg] %>% table())

          if (sum(group_deg_values[1] == so_sub@meta.data[, groupby_deg]) < 3 || sum(group_deg_values[2] == so_sub@meta.data[, groupby_deg]) < 3) {
            markers <- NULL
          } else {
            markers <- Seurat::FindMarkers(
              so_sub, 
              ident.1 = group_deg_values[1], 
              ident.2 = group_deg_values[2],
              assay = Seurat::DefaultAssay(so), 
              slot = "data", 
              only.pos = F, 
              return.thresh = 0.01, 
              logfc.threshold = 0.5, 
              min.pct = 0.2)
            markers <- markers %>% dplyr::mutate(cluster = i) %>%
              dplyr::mutate(gene = rownames(markers), .before = 1) %>% dplyr::relocate(gene, .before = 1)
            rownames(markers) <- 1:nrow(markers)
          }
          
          return(markers)
        })
        so.deg <- dplyr::bind_rows(so.deg)
        
        print(group_deg_values)
        print(so.deg %>% dim())

        incProgress(2/2, 
          message = "Finish.", 
          detail = "")
        Sys.sleep(0.5)

        # Plot
        {
          ## 添加显著性 红色 p_val_adj < 0.01,  黑色 p_val_adj >= 0.01
          so.deg[, "sig"] <- if_else(so.deg$p_val_adj < p_threshold, glue::glue("adjusted P-val < {p_threshold}"), glue::glue("adjusted P-val >= {p_threshold}"))
          so.deg[, "reg"] <- if_else(so.deg$avg_log2FC > 0, "up", "down")
          so.deg[, "reg"] <- as.factor(so.deg[, "reg"])

          ## 挑选 红色 p_val_adj < p_threshold 中log2FC的top10
          top10 <- so.deg %>% 
            dplyr::filter(sig == glue::glue("adjusted P-val < {p_threshold}")) %>% 
            group_by(cluster, reg) %>% 
            top_n(abs(avg_log2FC), n = 5) %>%
            ungroup()

          ## 灰色背景柱子
          #根据图p中log2FC区间确定背景柱长度：
          up_log2FC <- so.deg %>%
            group_by(cluster) %>%       # 按cluster分组
            slice_max(avg_log2FC, n = 1) %>%# 在每个分组中选择log2FC最大的值
            ungroup()                   # 取消分组

          down_log2FC <- so.deg %>%
            group_by(cluster) %>%       # 按cluster分组
            slice_min(avg_log2FC, n = 1) %>%# 在每个分组中选择log2FC最大的值
            ungroup()                   # 取消分组

          dfbar <- data.frame(cluster=unique(so.deg$cluster), up=up_log2FC$avg_log2FC, down=down_log2FC$avg_log2FC)

          ## 绘制背景柱：这里注意要将背景画在底部，不然放在点图后面会遮住点

          set.seed(123)
          # so.deg$cluster_jitter <- as.numeric(so.deg$cluster) + runif(nrow(so.deg), -0.4, 0.4)
          # top10$cluster_jitter <- as.numeric(top10$cluster) + runif(nrow(top10), -0.4, 0.4)

          # print(top10)

          p <- ggplot() +
            geom_col(data = dfbar, mapping = aes(x = cluster,y = up), fill = "#efefef") +
            geom_col(data = dfbar,mapping = aes(x = cluster,y = down), fill = "#efefef") + 

            # geom_point(data = so.deg, aes(x = cluster_jitter, y = avg_log2FC, color = sig),
            #    size = 0.6) +  # 使用geom_point而不是geom_jitter
            geom_jitter(data = so.deg, aes(x = cluster, y = avg_log2FC, color = sig),
                        size = 0.6, width = 0.4) + 
            # geom_jitter(data = top10, aes(x = cluster, y = avg_log2FC, color = sig),
            #             size = 1, width =0.4) + ## top10的点，大小突出一下

            scale_color_manual(name=NULL, values = c("#f05f63","#1b1b1b")) + ## 点的颜色调整
            ggrepel::geom_text_repel(
              data=top10, 
              aes(x=cluster, y=avg_log2FC, label=gene), 
              position = position_jitter(width = 0.4, height = 0, seed = 123), 
              force = 1.2,
              arrow = arrow(length = unit(0.008, "npc"), type = "open", ends = "last")
              # size = 3, 
              # segment.size = 0.5, 
              # max.overlaps = 10,
              # box.padding = 0.5
            ) ## 添加文字标签

          ## 添加cluster方框
          ## 方框的高度为前面 log2FC的阈值的两倍，好看一点可以*0.8
          # 添加X轴的cluster色块标签：
          dfcol <- data.frame(
            x = unique(so.deg$cluster), 
            y = 0, 
            label = unique(so.deg$cluster),
            labelcol = rep("white", length(unique(so.deg$cluster)))
          )

          # mycol <- c("#2f3084","#76a5d9","#43a8a8","#3c75a9","#197638","#a44395","#f9a213","#dba478","#969730","#000000")[1:length(unique(so.deg$cluster))]
          mycol <- custom_colors_list$discrete[1:length(unique(so.deg$cluster))]

          p <- p + 
            geom_tile(data = dfcol, aes(x=x,y=y), height=0.5 * 2 * 0.8, color = "black", fill = mycol,  show.legend = F) + 
            geom_text(data = dfcol, aes(x=x,y=y,label=label), size = 6, color = dfcol$labelcol) + ## 添加方框中的cluster标签
            labs(x="Cluster",y="average logFC") + 
            theme_minimal() + 
            ggtitle(glue::glue("{group_deg_values[1]} vs {group_deg_values[2]}")) + 
            theme(axis.title = element_text(size = 13, color = "black", face = "bold"),
              axis.line.y = element_line(color = "black", linewidth = 1.2),
              axis.line.x = element_blank(),
              axis.text.x = element_blank(),
              panel.grid = element_blank(),
              legend.position = "top",
              legend.direction = "vertical",
              legend.justification = c(1,0),
              legend.text = element_text(size = 15), 
              plot.title = element_text(hjust = 0.5, face = "bold")
            ) + 
            guides(color=guide_legend(override.aes = list(size=4.5))) ## 修改图例中图标的大小
        }

      }
    )
    
    obj[["cluster_degs_df"]] <- so.deg
    obj[["plot_object_overview_cluster_degs"]] <- p
    return(p)
  })


  observeEvent(input[["btn_download_degs_in_cluster_plot"]], {
    p <- obj[["plot_object_overview_cluster_degs"]]

    # 创建pdf文件
    pdf_name <- paste0("DEGs_in_Cluster", ".pdf")
    pdf_path <- file.path(pdf_dir, pdf_name)

    
    # 生成PDF
    # pdf(pdf_file)
    ggsave(
      pdf_path,
      p,
      height = input[["degs_in_cluster_height"]],
      width = input[["degs_in_cluster_width"]], 
      dpi = 600
    )
    # dev.off()
    
    # 将临时目录添加为静态资源路径
    # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
    resource_path <- "temp_figure"
    addResourcePath(resource_path, dirname(pdf_path))
    
    # 构建可访问的URL
    pdf_url <- paste0(resource_path, "/", pdf_name)

    # 使用JavaScript在新标签页打开PDF
    shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
  })


  # 显示模态框
  observeEvent(input[["btn_overview_show_degs_in_cluster_sourcedata"]], {
    shinyjs::show("degs_in_cluster_table_modal")

    # 仅初始化一次拖拽
    shinyjs::runjs('
      if (!$("#degs_in_cluster_table_modal").data("draggable-initialized")) {
        $("#degs_in_cluster_table_modal").draggable({
          handle: ".modal-header",
          containment: "document"  // 改为document约束
        }).data("draggable-initialized", true);
      }
    ')

  })


  # 点击关闭按钮关闭模态框
  observeEvent(input[["degs_in_cluster_table_modal_close"]], {
    shinyjs::hide("degs_in_cluster_table_modal")
  })

  # 使用shinyjs添加点击事件到关闭按钮
  shinyjs::runjs('
    $(document).on("click", ".close-btn", function() {
      Shiny.setInputValue("degs_in_cluster_table_modal_close", Math.random());
    });
  ')


  output[["degs_in_cluster_modal_datatable"]] <- DT::renderDataTable({
    df <- obj[["cluster_degs_df"]]
    DT::datatable(
      df, 
      filter = "top",
      rownames = FALSE, 
      extensions = 'Buttons', 
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        autoWidth = TRUE, 
        dom = 'Blftip', 
        buttons = c("copy", "csv", "excel", "pdf", "print")
      )
    )
  })
}



# Cell/Gene Overview
{
  output[["figure_overview_dimensional_reduction"]] <- renderPlot({
    shiny::req(obj[["so"]])

    # if (input[["radiobtn_select_candidate_or_other_group_dimensional_reduction"]] == "Candidate attributes") {
    #   group_by <- input[["picker_candidate_group_dimensional_reduction"]]
    # } else if (input[["radiobtn_select_candidate_or_other_group_dimensional_reduction"]] == "Other attributes") {
    #   group_by <- input[["picker_other_group_dimensional_reduction"]]
    # }

    # p <- DimPlot(
    #   obj[["so"]], 
    #   reduction=input[["picker_overview_projection_method"]], 
    #   label=TRUE, 
    #   group.by = group_by) + 
    #   scale_color_manual(values = custom_colors_list$discrete)
    # ply <- plotly::ggplotly(p)

    group_by <- input[["picker_overview_dimensional_reduction_attribute"]]

    p <- myCellDimPlot(
      so = obj[["so"]], 
      group = group_by, 
      reduction = input[["picker_overview_projection_method"]], 
      group_colors = NULL
    )

    obj[["plot_object_overview_cell_dimensional_reduction"]] <- p
    return(p)
  })


  output[["figure_overview_cell_composition_stacked_barplot"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_group1"]]
    )

    so <- obj[["so"]]
    g1 <- input[["picker_group1"]]
    g2 <- input[["picker_overview_dimensional_reduction_attribute"]]

    if (identical(g1, g2)) {
      p <- ggplot() +
        geom_blank() +
        theme_void() +
        annotate("text", x = 0.5, y = 0.7, label = "Two attributes cannot be the same.", size = 10)
    } else {
      g2_colors <- custom_colors_list$discrete[1:length(unique(so@meta.data[, g2]))]
      par(mar = c(1, 1, 1, 1))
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
    }
    
    obj[["plot_object_overview_cell_composition_stacked_barplot"]] <- p
    return(p)
  })


  output[["ui_figure_overview_violinplot"]] <- renderUI({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_dimensional_reduction_attribute"]], 
      input[["picker_overview_gene_expression_all_cells_gene_name"]]
    )

    so <- obj[["so"]]
    attribute_selected <- input[["picker_overview_dimensional_reduction_attribute"]]
    gene_vec <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    
    ifelse(length(gene_vec) < 3, h_px <- 0, h_px <- (length(gene_vec) - 3) * 60)

    ifelse(length(so@meta.data[, attribute_selected] %>% unique()) < 30, w_px <- 0, w_px <- (length(so@meta.data[, attribute_selected] %>% unique()) - 30) * 20)

    out <- div(style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;",
      # plotly::plotlyOutput("figure_overview_gene_expression_all_cells_dotplot", height = "600px")
      plotOutput("figure_overview_gene_expression_all_cells_violinplot", height = glue::glue("calc(100% + {h_px}px)"), width = glue::glue("calc(100% + {w_px}px)"))
    ) %>% shinycssloaders::withSpinner(type = 6)

    return(out)
  
  })

  output[["figure_overview_gene_expression_all_cells_violinplot"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_gene_expression_all_cells_gene_name"]], 
      input[["picker_overview_dimensional_reduction_attribute"]]
    )

    so <- obj[["so"]]
    gene_vec <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    Seurat::Idents(so) <- input[["picker_overview_dimensional_reduction_attribute"]]

    # plot
    p <- StackedVlnPlot(
      obj = so, 
      features = gene_vec, 
      plot.margin = unit(c(1,1,1,1), "cm")
    )

    obj[["plot_object_overview_gene_expression_violinplot"]] <- p
    return(p)
  })


  output[["ui_figure_overview_dotplot"]] <- renderUI({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_dimensional_reduction_attribute"]], 
      input[["picker_overview_gene_expression_all_cells_gene_name"]]
    )

    so <- obj[["so"]]
    attribute_selected <- input[["picker_overview_dimensional_reduction_attribute"]]
    gene_vec <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    
    ifelse(length(gene_vec) < 10, h_px <- 0, h_px <- (length(gene_vec) - 10) * 5)

    ifelse(length(so@meta.data[, attribute_selected] %>% unique()) < 30, w_px <- 0, w_px <- (length(so@meta.data[, attribute_selected] %>% unique()) - 30) * 20)

    out <- div(style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;",
      plotOutput("figure_overview_gene_expression_all_cells_dotplot", height = glue::glue("calc(100% + {h_px}px)"), width = glue::glue("calc(100% + {w_px}px)"))
    ) %>% shinycssloaders::withSpinner(type = 6)
    
    return(out)
  
  })

  output[["figure_overview_gene_expression_all_cells_dotplot"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_gene_expression_all_cells_gene_name"]], 
      input[["picker_overview_dimensional_reduction_attribute"]]
    )

    so <- obj[["so"]]
    g <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    Seurat::Idents(so) <- input[["picker_overview_dimensional_reduction_attribute"]]

    # plot
    p <- DotPlot(so, 
        features = g
      ) + 
      # scale_colour_gradient2(low="blue", mid="white", high="red") + 
      ggplot2::scale_color_distiller(palette = "Spectral") + 
      labs(x = NULL, y = NULL) + 
      coord_flip() + 
      # scale_y_discrete(limits=c("Mesenchyme", "Endothelium", "Epithelium", "Macrophage", "Melanocyte", "Smooth muscle", "Preputial gland")) +
      RotatedAxis() + 
      # ggtitle(glue::glue("{g}")) + 
      theme(
        legend.position = "right", 
        plot.title = element_text(hjust = 0.5, face = "bold"), 
        plot.margin = unit(c(1,1,1,1), "cm")
      )
    # ply <- plotly::ggplotly(p, tooltip = c("x", "y", "color"))

    obj[["plot_object_overview_gene_expression_dotplot"]] <- p
    return(p)
  })


  observeEvent(input[["btn_download_overview_cell_plot"]], {
    if (input[["radiobutton_overview_cell_plot"]] == "Dimensional reduction plot") {
      p <- obj[["plot_object_overview_cell_dimensional_reduction"]]
      file_name <- "overview_dimensional_reduction_cell_plot"
    } else if (input[["radiobutton_overview_cell_plot"]] == "Cell composition plot") {
      p <- obj[["plot_object_overview_cell_composition_stacked_barplot"]]
      file_name <- "overview_cell_composition_plot"
    }
    file_format <- input[["radiobutton_overview_cell_plot_file_format"]]

    # 创建文件
    pdf_name <- paste0(file_name, file_format)
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    ggsave(
      pdf_path,
      p,
      height = input[["overview_cell_plot_height"]],
      width = input[["overview_cell_plot_width"]], 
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


  output[["ui_figure_overview_featureplot"]] <- renderUI({
    shiny::req(
      input[["picker_overview_gene_expression_all_cells_gene_name"]], 
      input[["picker_overview_gene_expression_dr_ncol"]]
    )

    genes <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    num_col <- as.numeric(input[["picker_overview_gene_expression_dr_ncol"]])
    quotient <- length(genes) %/% num_col
    remainder <- length(genes) %% num_col
    ifelse(remainder > 0, num_row <- quotient + 1, num_row <- quotient)

    ifelse(num_row < 2, h_px <- 400, h_px <- 400 + (num_row - 2) * 100)

    out <- div(style = "height: 400px; overflow: auto; width: calc(100% - 20px); box-sizing: border-box;",
      plotOutput("figure_overview_gene_expression_featureplot", height = glue::glue("{h_px}px"), width = "100%")
    ) %>% shinycssloaders::withSpinner(type = 6)
    
    return(out)
  })


  output[["figure_overview_gene_expression_featureplot"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_gene_expression_all_cells_gene_name"]], 
      input[["picker_overview_dimensional_reduction_attribute"]], 
      input[["picker_overview_gene_expression_dr_ncol"]]
    )

    so <- obj[["so"]]
    genes <- input[["picker_overview_gene_expression_all_cells_gene_name"]]
    Seurat::Idents(so) <- input[["picker_overview_dimensional_reduction_attribute"]]
    num_col <- as.numeric(input[["picker_overview_gene_expression_dr_ncol"]])

    # plot
    if (length(genes) < num_col) {
      num_col <- length(genes)
    }

    plotlist <- list()
    for (i in 1:length(genes)) {
      g <- genes[i]
      p_i <- Seurat::FeaturePlot(
        so, 
        features = g, 
        reduction = input[["picker_overview_projection_method"]], 
        order = TRUE) + 
        scale_colour_gradientn(colours = RColorBrewer::brewer.pal(n = 9, name = "Reds")) + 
        SeuratExtend::theme_umap_arrows()
      plotlist[[i]] <- p_i
    }
    p <- cowplot::plot_grid(plotlist=plotlist, ncol=num_col)

    # p <- Seurat::FeaturePlot(
    #   so, 
    #   features = genes, 
    #   reduction = input[["picker_overview_projection_method"]], 
    #   ncol = num_col
    # )
    # ply <- plotly::ggplotly(p, tooltip = c("x", "y", "color"))

    obj[["plot_object_overview_gene_expression_featureplot"]] <- p

    return(p)
  })


  observeEvent(input[["btn_download_overview_gene_plot"]], {
    if (input[["radiobutton_overview_gene_plot"]] == "ViolinPlot") {
      p <- obj[["plot_object_overview_gene_expression_violinplot"]]
      file_name <- "overview_gene_violinplot"
    } else if (input[["radiobutton_overview_gene_plot"]] == "DotPlot") {
      p <- obj[["plot_object_overview_gene_expression_dotplot"]]
      file_name <- "overview_gene_dotplot"
    } else if (input[["radiobutton_overview_gene_plot"]] == "Dimensional reduction plot") {
      p <- obj[["plot_object_overview_gene_expression_featureplot"]]
      file_name <- "overview_gene_featureplot"
    }
    file_format <- input[["radiobutton_overview_gene_plot_file_format"]]

    # 创建文件
    pdf_name <- paste0(file_name, file_format)
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    ggsave(
      pdf_path,
      p,
      height = input[["overview_gene_plot_height"]],
      width = input[["overview_gene_plot_width"]], 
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
  
}



# marker genes of celltype
{
  output[["ui_overview_markers"]] <- renderUI({
    shiny::req(
      obj[["so"]], 
      !is.null(obj[["so"]]@misc$marker$celltype)
    )

    fluidRow(
      column(12, 
        myBox(
          title = "Marker Genes of Celltype", 
          closable = FALSE, 
          status = "purple", 
          solidHeader = TRUE, 
          width = 12, 
          collapsible = TRUE, 
          collapsed = FALSE, 
          content = fluidRow(
            column(12, 
              plotOutput(outputId="figure_overview_marker") %>% shinycssloaders::withSpinner(type = 6)
            ), 
            column(1, 
              shinyWidgets::dropdown(
                tagList(
                  sliderInput(
                    inputId = "overview_marker_width",
                    label = "width:",
                    min = 1,
                    max = 40,
                    value = 8), 
                  sliderInput(
                    inputId = "overview_marker_height",
                    label = "height:",
                    min = 1,
                    max = 40,
                    value = 6), 
                  radioButtons(
                    inputId = "radiobutton_overview_marker_file_format", 
                    label = "Select the download file format:", 
                    choices = c(".pdf", ".png", ".svg"), 
                    inline = TRUE), 
                  bs4Dash::tooltip(
                    actionButton("btn_download_overview_marker", "Download", icon=icon("download")), 
                    title = "Download figure (pdf).", 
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
  })

  output[["figure_overview_marker"]] <- renderPlot({
    so <- obj[["so"]]
    df <- so@misc$marker$celltype
    markers <- df %>% dplyr::group_by(cluster) %>% slice_head(n = 3) %>% as.data.frame() %>% pull(gene)
    p <- Seurat::DotPlot(so, 
      features = markers, 
    ) + 
    # scale_colour_gradient2(low="blue", mid="white", high="red") + 
    scale_color_distiller(palette = "Spectral") + 
    labs(x = NULL, y = NULL) + 
    # coord_flip() + 
    # scale_y_discrete(limits=c("Mesenchyme", "Endothelium", "Epithelium", "Macrophage", "Melanocyte", "Smooth muscle", "Preputial gland")) +
    RotatedAxis() + 
    # ggtitle("Known Markers") + 
    theme(
      legend.position = "right", 
      plot.title = element_text(hjust = 0.5, face = "bold"))

    return(p)
  })

  observeEvent(input[["btn_download_overview_marker"]], {
    p <- obj[["plot_object_overview_markers"]]
    file_name <- "celltype_markers"
    file_format <- input[["radiobutton_overview_marker_file_format"]]

    # 创建文件
    pdf_name <- paste0(file_name, file_format)
    pdf_path <- file.path(pdf_dir, pdf_name)
    
    ggsave(
      pdf_path,
      p,
      height = input[["overview_marker_height"]],
      width = input[["overview_marker_width"]], 
      dpi = 600
    )
    # dev.off()
    
    # 将临时目录添加为静态资源路径
    # resource_path <- paste0("pdf_temp_", gsub("[^0-9]", "", Sys.time()))
    resource_path <- "temp_figure"
    addResourcePath(resource_path, dirname(pdf_path))
    
    # 构建可访问的URL
    pdf_url <- paste0(resource_path, "/", pdf_name)

    # 使用JavaScript在新标签页打开PDF
    shinyjs::runjs(sprintf("window.open('%s', '_blank');", pdf_url))
  })
}



# cell_metadata
{
  output[["ui_cell_metadata"]] <- renderUI({
    fluidPage(
      titlePanel(title = NULL), 
      sidebarLayout(
        sidebarPanel(
          numericInput(
            "cell_metadata_page_size", 
            "#Rows per page:", 
            value = 10, 
            min = 5, 
            max = 200), 
          br(), 
          uiOutput("ui_cell_metadata_page_nav"), 
          width = 2
        ), 
        mainPanel(
          htmlOutput("cell_metadata_page_info"), 
          br(), 
          div(style = "height: 400px; overflow: auto",
            DT::dataTableOutput("cell_metadata_datatable")
          ), 
          width = 10
        )
      )
      
    )
  })

  # 响应式变量
  current_page_cell_metadata <- reactiveVal(1)
  valid_page_size_cell_metadata <- reactive({
    psize <- input[["cell_metadata_page_size"]]
    if(is.na(psize) || psize < 5) 5 else min(as.integer(psize), 200)
  })
  
  # 总记录数计算
  total_records_cell_metadata <- reactive({
    shiny::req(db_pool)

    dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM cell_metadata")$cnt

    # if(input$filter_category == "全部") {
    #   dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM cell_metadata")$cnt
    # } else {
    #   dbGetQuery(db_pool, glue_sql(
    #     "SELECT COUNT(*) AS cnt FROM cell_metadata WHERE category = {category}",
    #     category = input$filter_category, .con = db_pool))$cnt
    # }

  })
  
  # 分页数据查询
  get_page_data_cell_metadata <- reactive({
    shiny::req(db_pool, current_page_cell_metadata())
    
    offset_val <- (current_page_cell_metadata() - 1) * valid_page_size_cell_metadata()
    
    # query <- glue::glue_sql(
    #   "SELECT * FROM cell_metadata 
    #    LIMIT {limit} OFFSET {offset}",
    #   limit = as.integer(valid_page_size_cell_metadata()),
    #   offset = as.integer(offset_val),
    #   .con = db_pool)
    
    page_size <- as.integer(valid_page_size_cell_metadata())
    offset <- as.integer(offset_val)
    query <- "SELECT * FROM cell_metadata LIMIT ? OFFSET ?"
    result <- dbGetQuery(db_pool, query, params = list(page_size, offset))

    rm(query, page_size, offset)
    return(result)
  })
  
  # 渲染数据表格
  output[["cell_metadata_datatable"]] <- renderDT({
    shiny::req(get_page_data_cell_metadata())
    
    # DT::datatable(
    #   get_page_data_cell_metadata(), 
    #   # extensions = "Scroller", 
    #   fillContainer = TRUE, 
    #   options = list(
    #     autoWidth = FALSE, 
    #     serverSide = FALSE,  # 使用纯客户端渲染
    #     processing = TRUE,
    #     pageLength = valid_page_size_cell_metadata(),
    #     dom = 'lftip', 
    #     ordering = FALSE,      # 禁用排序
    #     scrollX = TRUE, 
    #     scrollY = 300
    #     # scroller = TRUE
    #   ),
    #   rownames = FALSE, 
    #   selection = 'none'
    # )

    df <- get_page_data_cell_metadata()

    res <- DT::datatable(
      df, 
      # fillContainer = TRUE, 
      # filter = "top", 
      options = list(
        # autoWidth = FALSE, 
        serverSide = FALSE,  # 使用纯客户端渲染
        processing = TRUE,
        pageLength = valid_page_size_cell_metadata(),
        dom = 'ftip', 
        ordering = FALSE,      # 禁用排序
        searchHighlight = TRUE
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
  
  # 分页导航UI
  output[["ui_cell_metadata_page_nav"]] <- renderUI({
    shiny::req(total_records_cell_metadata())
    total_pages <- ceiling(total_records_cell_metadata() / valid_page_size_cell_metadata())
    
    div(
      class = "btn-group",
      actionButton("cell_metadata_first_page", "Home", class = "btn-sm"),
      actionButton("cell_metadata_prev_page", "←Previous", class = "btn-sm"),
      numericInput("cell_metadata_jump_page", NULL, 
                   value = current_page_cell_metadata(), 
                   min = 1, max = total_pages, 
                   width = "80px"),
      actionButton("cell_metadata_next_page", "Next→", class = "btn-sm"),
      actionButton("cell_metadata_last_page", "Last", class = "btn-sm")
    )
  })
  
  # 分页控制逻辑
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

  # 同步页码输入框
  observeEvent(current_page_cell_metadata(), {
    updateNumericInput(session, "cell_metadata_jump_page", value = current_page_cell_metadata())
  })
  
  # 显示分页信息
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
  
  # 重置页码当过滤条件或页大小变化
  observeEvent(input[["cell_metadata_page_size"]], {
    current_page_cell_metadata(1)
  })
  
  

}




# gene_summary
{
  output[["ui_gene_summary"]] <- renderUI({
    fluidPage(
      titlePanel(title = NULL), 
      sidebarLayout(
        sidebarPanel(
          numericInput(
            "gene_summary_page_size", 
            "#Rows per page:", 
            value = 10, 
            min = 5, 
            max = 200), 
          br(), 
          uiOutput("ui_gene_summary_page_nav"), 
          width = 2
        ), 
        mainPanel(
          htmlOutput("gene_summary_page_info"), 
          br(), 
          div(style = "height: 400px; overflow: auto",
            DT::dataTableOutput("gene_summary_datatable")
          ), 
          width = 10
        )
      )
      
    )
  })


  # 响应式变量
  current_page_gene_summary <- reactiveVal(1)
  valid_page_size_gene_summary <- reactive({
    psize <- input[["gene_summary_page_size"]]
    if(is.na(psize) || psize < 5) 5 else min(as.integer(psize), 200)
  })
  
  # 总记录数计算
  total_records_gene_summary <- reactive({
    shiny::req(db_pool)

    dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM gene_summary")$cnt

    # if(input$filter_category == "全部") {
    #   dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM gene_summary")$cnt
    # } else {
    #   dbGetQuery(db_pool, glue_sql(
    #     "SELECT COUNT(*) AS cnt FROM gene_summary WHERE category = {category}",
    #     category = input$filter_category, .con = db_pool))$cnt
    # }

  })
  
  # 分页数据查询
  get_page_data_gene_summary <- reactive({
    shiny::req(db_pool, current_page_gene_summary())
    
    offset_val <- (current_page_gene_summary() - 1) * valid_page_size_gene_summary()
    
    page_size <- as.integer(valid_page_size_gene_summary())
    offset <- as.integer(offset_val)
    query <- "SELECT * FROM gene_summary LIMIT ? OFFSET ?"
    result <- dbGetQuery(db_pool, query, params = list(page_size, offset))

    rm(query, page_size, offset)
    return(result)
  })
  
  # 渲染数据表格
  output[["gene_summary_datatable"]] <- renderDT({
    shiny::req(get_page_data_gene_summary())
    
    # DT::datatable(
    #   get_page_data_gene_summary(), 
    #   # extensions = "Scroller", 
    #   fillContainer = TRUE, 
    #   options = list(
    #     autoWidth = FALSE, 
    #     serverSide = FALSE,  # 使用纯客户端渲染
    #     processing = TRUE,
    #     pageLength = valid_page_size_gene_summary(),
    #     dom = 'lftip', 
    #     ordering = FALSE,      # 禁用排序
    #     scrollX = TRUE, 
    #     scrollY = 300
    #     # scroller = TRUE
    #   ),
    #   rownames = FALSE, 
    #   selection = 'none'
    # )

    # DT::datatable(
    #   get_page_data_gene_summary(),
    #   filter = "none",
    #   selection = "multiple",
    #   escape = FALSE,
    #   autoHideNavigation = TRUE,
    #   rownames = FALSE,
    #   options = list(
    #     scrollX = FALSE,
    #     dom = "Bfrtip",
    #     lengthMenu = c(15, 30, 50, 100),
    #     pageLength = 50
    #   )
    # )

    DT::datatable(
      get_page_data_gene_summary(), 
      # fillContainer = TRUE, 
      # filter = "top", 
      options = list(
        # autoWidth = FALSE, 
        serverSide = FALSE,  # 使用纯客户端渲染
        processing = TRUE,
        pageLength = valid_page_size_gene_summary(),
        dom = 'ftip', 
        ordering = FALSE,      # 禁用排序
        searchHighlight = TRUE
      ),
      rownames = FALSE, 
      selection = 'none'
    )

  })
  
  # 分页导航UI
  output[["ui_gene_summary_page_nav"]] <- renderUI({
    shiny::req(total_records_gene_summary())
    total_pages <- ceiling(total_records_gene_summary() / valid_page_size_gene_summary())
    
    div(
      class = "btn-group",
      actionButton("gene_summary_first_page", "Home", class = "btn-sm"),
      actionButton("gene_summary_prev_page", "←Previous", class = "btn-sm"),
      numericInput("gene_summary_jump_page", NULL, 
                   value = current_page_gene_summary(), 
                   min = 1, max = total_pages, 
                   width = "80px"),
      actionButton("gene_summary_next_page", "Next→", class = "btn-sm"),
      actionButton("gene_summary_last_page", "Last", class = "btn-sm")
    )
  })
  
  # 分页控制逻辑
  observeEvent(input[["gene_summary_first_page"]], current_page_gene_summary(1))
  observeEvent(input[["gene_summary_last_page"]], {
    current_page_gene_summary(ceiling(total_records_gene_summary() / valid_page_size_gene_summary()))
  })
  observeEvent(input[["gene_summary_prev_page"]], {
    if(current_page_gene_summary() > 1) current_page_gene_summary(current_page_gene_summary() - 1)
  })
  observeEvent(input[["gene_summary_next_page"]], {
    total_pages <- ceiling(total_records_gene_summary() / valid_page_size_gene_summary())
    if(current_page_gene_summary() < total_pages) {
      current_page_gene_summary(current_page_gene_summary() + 1)
    }
  })

  observeEvent(input[["gene_summary_jump_page"]], {
    shiny::req(input[["gene_summary_jump_page"]])
    total_pages <- ceiling(total_records_gene_summary() / valid_page_size_gene_summary())
    current_page_gene_summary(min(max(1, input[["gene_summary_jump_page"]]), total_pages))
  })

  # 同步页码输入框
  observeEvent(current_page_gene_summary(), {
    updateNumericInput(session, "gene_summary_jump_page", value = current_page_gene_summary())
  })
  
  # 显示分页信息
  output[["gene_summary_page_info"]] <- renderUI({
    shiny::req(total_records_gene_summary())
    total_pages <- ceiling(total_records_gene_summary() / valid_page_size_gene_summary())
    
    div(
      style = "margin-top: 10px; color: #666;",
      paste(
        "Total:", format(total_records_gene_summary(), big.mark = ","),
        " |  Current page:", current_page_gene_summary(), "/", total_pages,
        " |  #Rows per page:", valid_page_size_gene_summary()
      )
    )
  })
  
  # 重置页码当过滤条件或页大小变化
  observeEvent(input[["gene_summary_page_size"]], {
    current_page_gene_summary(1)
  })
}



# plot_qc_metrics
{
  output[["ui_overview_qc_metrics"]] <- renderUI({
    out <- fluidPage(
      title = NULL,
      sidebarLayout(
        # Sidebar with a slider input
        sidebarPanel(
          pickerInput(
            inputId = "picker_overview_qc_metrics_sample_variable", 
            label = "Select an attribute referenced to samples: ", 
            choices = find_elements(SAMPLE_KEYWORD, table = colnames(obj[["so"]]@meta.data)),
            selected = NULL), 
          pickerInput(
            inputId = "picker_overview_qc_metrics_sample_values", 
            label = "Select sample values to display:", 
            choices = NULL, 
            multiple = FALSE, 
            options = list(`actions-box` = FALSE, `live-search` = FALSE)), 
          sliderInput(
            inputId = "min_nCount",
            label = "min_nCount:",
            min = 0,
            max = 100,
            value = 0), 
          sliderInput(
            inputId = "min_nFeature",
            label = "min_nFeature:",
            min = 0,
            max = 100,
            value = 0), 
          sliderInput(
            inputId = "min_percent_mt",
            label = "min_percent_mt:",
            min = 0,
            max = 100,
            value = 0), 
          sliderInput(
            inputId = "coef_of_mad",
            label = "Coefficient of Median Absolute Deviation:",
            min = 0,
            max = 10,
            value = 5), 
          width = 3
        ),

        # Show a plot of the generated distribution
        mainPanel(
          plotOutput("figure_qc_metrics"), 
          width = 9
        )
      )
    )
    return(out)
  })


  observeEvent(input[["picker_overview_qc_metrics_sample_variable"]], {
    # shiny::req(obj[["so"]])
    group_name <- input[["picker_overview_qc_metrics_sample_variable"]]
    updatePickerInput(
      session = session, 
      inputId = "picker_overview_qc_metrics_sample_values",
      # choices = NULL, 
      choices = unique(obj[["so"]]@meta.data[, group_name]),
      # multiple = TRUE, 
      options = list(`actions-box` = FALSE, `live-search` = FALSE)
    )
  })


  output[["figure_qc_metrics"]] <- renderPlot({
    shiny::req(
      obj[["so"]], 
      input[["picker_overview_qc_metrics_sample_variable"]], 
      input[["picker_overview_qc_metrics_sample_values"]]
    )

    sample_variable <- input[["picker_overview_qc_metrics_sample_variable"]]
    sample_values <- input[["picker_overview_qc_metrics_sample_values"]]

    cells <- obj[["so"]]@meta.data
    if (class(obj[["so"]]@assays[[Seurat::DefaultAssay(obj[["so"]])]])[1] == "Assay5") {
      cells[, "expressed_genes"] <- colSums(obj[["so"]]@assays[[Seurat::DefaultAssay(obj[["so"]])]]@layers$counts > 0)
    } else {
      cells[, "expressed_genes"] <- colSums(obj[["so"]]@assays[[Seurat::DefaultAssay(obj[["so"]])]]@counts > 0)
    }

    coef_of_mad <- input$coef_of_mad
    min_nCount <- input$min_nCount
    min_nFeature <- input$min_nFeature
    min_percent_mt <- input$min_percent_mt

    nCount_attribute <- find_elements(pattern_vec=c("nCounts_RNA", "nCount_RNA"), table = colnames(cells))[1]
    median_nCount <- median(cells[, nCount_attribute])
    mad_nCount <- mad(cells[, nCount_attribute])

    nFeature_attribute <- find_elements(pattern_vec=c("nFeaturess_RNA", "nFeatures_RNA", "nFeature_RNA"), table = colnames(cells))[1]
    median_nFeature <- median(cells[, nFeature_attribute])
    mad_nFeature <- mad(cells[, nFeature_attribute])

    percent_mt_attribute <- find_elements(pattern_vec=c("percent_mito", "percent.mt"), table = colnames(cells))[1]
    median_percent_MT <- median(cells[, percent_mt_attribute])
    mad_percent_MT <- mad(cells[, percent_mt_attribute])

    thresholds_nCount <- c(min_nCount, median_nCount + coef_of_mad*mad_nCount)
    thresholds_nFeature <- c(min_nFeature, median_nFeature + coef_of_mad*mad_nFeature)
    thresholds_percent_mt <- c(min_percent_mt, median_percent_MT + coef_of_mad*mad_percent_MT)

    plotData <- cells[cells[, sample_variable] == sample_values, ]

    plot_violin_nCount_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = nCount_attribute, fill = sample_variable)) + 
      geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
      geom_hline(yintercept = median_nCount, color = 'blue') +
      geom_hline(yintercept = thresholds_nCount, color = 'red') + 
      theme_bw() +
      scale_fill_manual(values = custom_colors_list$discrete) +
      scale_y_log10(labels = scales::comma) +
      labs(
        x = "Number of reads (log10-scale)", 
        y = NULL
        # title = 'Number of reads (before qc)', 
        # subtitle = 'log10-scale'
      ) +
      theme(
        # axis.title.x = element_blank(), 
        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
        axis.text.x = element_blank(), 
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.position = 'none'
      )


    plot_violin_nFeature_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = nFeature_attribute, fill = sample_variable)) + 
      geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
      geom_hline(yintercept = median_nFeature, color = 'blue') +
      geom_hline(yintercept = thresholds_nFeature, color = 'red') + 
      theme_bw() +
      scale_fill_manual(values = custom_colors_list$discrete) +
      scale_y_continuous(labels = scales::comma) +
      labs(
        x = "Number of expressed genes", 
        y = NULL
        # title = 'Number of expressed genes (before qc)', 
        # subtitle = 'log10-scale'
      ) + 
      theme(
        # axis.title.x = element_blank(), 
        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
        axis.text.x = element_blank(), 
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.position = 'none'
      )

    if (length(percent_mt_attribute) > 0) {
      plot_violin_percent_mt_before_qc <- ggplot(plotData, aes_string(x = sample_variable, y = percent_mt_attribute, fill = sample_variable)) + 
        geom_violin(draw_quantiles = c(0.5), scale = 'area', trim = FALSE) + 
        geom_hline(yintercept = median_percent_MT, color = 'blue') +
        geom_hline(yintercept = thresholds_percent_mt, color = 'red') + 
        theme_bw() +
        scale_fill_manual(values = custom_colors_list$discrete) +
        scale_y_continuous(labels = scales::comma) +
        labs(
          x = "Percent MT transcripts", 
          y = NULL
          # title = 'Number of expressed genes (before qc)', 
          # subtitle = 'log10-scale'
        ) + 
        theme(
          # axis.title.x = element_blank(), 
          # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1), 
          axis.text.x = element_blank(), 
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          legend.position = 'none'
        )
        p <- plot_violin_nCount_before_qc + 
          plot_violin_nFeature_before_qc + 
          plot_violin_percent_mt_before_qc +
          plot_layout(ncol = 3)
    } else {
      p <- plot_violin_nCount_before_qc + 
        plot_violin_nFeature_before_qc + 
        plot_layout(ncol = 2)
    } 
    
    return(p)

  })
} # End plot_qc_metrics




















































# # dt_cellMetadata
# {
#   output[["dt_cellMetadata"]] <- renderReactable({
#     shiny::req(obj[["so"]])
#     rea <- reactable(obj[["so"]]@meta.data, 
#               resizable = TRUE, 
#               wrap = FALSE, 
#               bordered = TRUE, 
#               showSortable = TRUE, 
#               filterable = TRUE, 
#               searchable = TRUE, 
#               showPageSizeOptions = TRUE, 
#               pageSizeOptions = seq(5, 25, 10), 
#               defaultPageSize = 15, 
#               paginationType = "jump", 
#               pagination = TRUE, 
#               highlight = TRUE

#     )
#     return(rea)

#   })
# } # End dt_cellMetadata

# # dt_geneSummary
# {
#   output[["dt_geneSummary"]] <- renderReactable({
#     importedFeatureSummary_reactable()
#   })


#   importedFeatureSummary_reactable <- reactive({
#     shiny::req(obj[["so"]])
#     rownames(obj[["geneExpressionData"]]) <- rownames(obj[["so"]])
#     colnames(obj[["geneExpressionData"]]) <- colnames(obj[["so"]])
#     obj[["geneSummaryDataTable"]] <- do.call(data.frame, 
#       list(min = apply(obj[["geneExpressionData"]], 1, function(vec) {round(min(vec), obj$sig_digits)}),
#           max = apply(obj[["geneExpressionData"]], 1, function(vec) {round(max(vec), obj$sig_digits)}),
#           median = apply(obj[["geneExpressionData"]], 1, function(vec) {round(median(vec), obj$sig_digits)}),
#           mean = apply(obj[["geneExpressionData"]], 1, function(vec) {round(mean(vec), obj$sig_digits)}),
#           variance = apply(obj[["geneExpressionData"]], 1, function(vec) {round(var(vec), obj$sig_digits)}),
#           # n = apply(obj[["geneExpressionData"]], 1, length), 
#           "expressed_cells_pct" = apply(obj[["geneExpressionData"]], 1, calPercentageExpressedCells)))
#     rownames(obj[["geneSummaryDataTable"]]) <- rownames(obj[["geneExpressionData"]])

#     # shiny::req(obj[["geneSummaryDataTable"]])
#     rea <- reactable(obj[["geneSummaryDataTable"]], 
#                      defaultSorted = "expressed_cells_pct", 
#                      defaultColDef = colDef(headerClass = "header", align = "left"), 
#                      columns = list(
#                        expressed_cells_pct = colDef(
#                            name = "Percent of Expressed Cells", 
#                            defaultSortOrder = "desc", 
#                            cell = reactable::JS(changeStyleExpressedCellsForReactable()),
#                            html = TRUE
#                        )
#                      ), 
#                      compact = TRUE, 
#                      class = "imported-feature-summary-tbl", 
#                      showPageSizeOptions = TRUE, pageSizeOptions = seq(10, 50, 10), defaultPageSize = 20, paginationType = "jump", pagination = TRUE, 
#                      highlight = TRUE, 
#                      filterable = FALSE, 
#                      searchable = TRUE, 
#                      onClick = reactable::JS("function(rowInfo) {
#                                                 // Send the click event to Shiny, which will be available in input$show_plot_imported
#                                                 // Note that the row index starts at 0 in JavaScript, so we add 1
#                                                 if (window.Shiny) {
#                                                   Shiny.setInputValue('show_plot_imported', { index: rowInfo.index + 1 }, { priority: 'event' })
#                                                 }
#                                               }")
#            )
#     removeModal()
#     return(rea)
#   })


#   observeEvent(input$show_plot_imported, {
#       # print(input$show_plot_imported)
#       removeModal()
#       showModal(
#           modalDialog(
#               title = "Distribution Plot", 
#               plotOutput("distplot_imported")
#       ))
#   })


#   output$distplot_imported <- renderPlot({
#     idx <- input$show_plot_imported$index

#     feature <- rownames(obj[["geneSummaryDataTable"]])[idx]
#     plotData <- obj[["geneExpressionData"]] %>% 
#       as.matrix() %>% 
#       t() %>% 
#       as.data.frame()

#     # print(plotData[1:4,1:4])
#     # print(feature)
#     ggplot(plotData, aes_string(x = feature)) + 
#       geom_density(fill = "#69b3a2", color = "#e9ecef", alpha = 0.8)
#   })
# } # End dt_geneSummary