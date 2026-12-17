shinyUI(

  bslib::page_navbar(
    title = "scProtocol",
    id = "navbar", 
    theme = shiny_theme, 
    window_title = "scProtocol",
    fillable = FALSE, 

    header = tagList(
      includeCSS("www/styles.css"), 
      shinyjs::useShinyjs(), 
      tags$style(HTML("
        :root {
          --footer-height: 56px;
        }

        .app-footer {
          position: fixed;
          bottom: 0;
          left: 0;
          width: 100%;
          min-height: var(--footer-height);
          background-color: #f8f9fa;
          border-top: 1px solid #dee2e6;
          display: flex;
          align-items: center;
          justify-content: center;
          z-index: 1000;
        }

        .bslib-page-navbar {
          padding-bottom: calc(var(--footer-height) + 16px) !important;
        }

        .app-footer p {
          margin: 0;
        }

        .navbar {position: sticky; top: 0; z-index:1030;}

      "))
    ), 
    footer = tags$footer(
      class = "app-footer", 
      style = "bottom: 0; left: 0; width: 100%; 
        background-color: #f8f9fa; padding: 10px; text-align: center;",
      p(HTML("<strong>Copyright @ <a>Lab of Dr. Zhongzhong Chen</a> of 
      Phenotype Data Analysis and Precision Genetic Diagnosis Laboratory</strong>"))
    ), 


    #####################
    # Home tab
    #####################
    bslib::nav_panel(
      title = "Home", 
      icon = icon("home"),
      div(class = "bg-light p-5 rounded", 
        h1(
          "scProtocol: a user-friendly Shiny application for interactive scRNA-seq analysis",
          style = "text-align: center; white-space: nowrap; font-size: 2.2rem;"
        ), 
        br(), 
        fluidRow(
          column(2), 
          column(8, 
            tags$p(
              "This is a Docker-based Shiny platform that integrates a complete standard scRNA-seq analysis pipeline, 
              from data import, quality control, normalization, dimensionality reduction, batch correction, clustering, 
              cell type annotation, to differential expression and functional enrichment. Compared to existing tools, 
              scProtocol requires only one command to launch, completely eliminates software environment configuration, 
              and provides LLM models for automated cell type annotation. Our software and user interface are designed 
              to enable biologists and clinicians without any programming experience to independently complete end-to-end 
              scRNA-seq analysis and generate high-quality results ready for publication.",
              style = "font-size: 1.2rem;"
            )
          ), 
          column(2)
        )
        
      ), 
      fluidRow(
        column(2), 
        column(8, 
          shiny::img(src = "home.png", height = 800, width = 1200), align = "center"
        ), 
        column(2)
      )
    ),  

    #####################
    # Basic Pipeline tab
    #####################
    bslib::nav_panel(
      title = "Basic Pipeline", 
      icon = icon("table"), 
      fluidPage(
        titlePanel(
          title = div(
            "Basic Pipeline", style = "color: #2c3e50; font-weight: bold;"
          )
        ),
        sidebarLayout(
          sidebarPanel(
            width = 3, 
            h4("1. Import Single-cell Data", style = "margin-top: 0;"), 
            shiny::radioButtons(
              inputId = "radiobtn_import_data_type", 
              label = "Select the type of imported data:", 
              choices = c("fastq", "expression profile"), 
              selected = "expression profile", 
              inline = TRUE, 
              width = "100%"
            ), 
            conditionalPanel(
              condition = "input.radiobtn_import_data_type == 'fastq'", 
              fluidRow(
                column(12, 
                  tagList(
                    sliderInput(
                      inputId = "slider_cores_cellranger",
                      label = "Set max cores the pipeline (cellranger count) may request at one time:",
                      min = 1,
                      max = TotalCores,
                      value = floor(TotalCores / 2), 
                      step = 1
                    ), 
                    sliderInput(
                      inputId = "slider_ram_cellranger",
                      label = "Set max GB the pipeline (cellranger count) may request at one time:",
                      min = 1,
                      max = TotalRAM,
                      value = floor(TotalRAM / 2), 
                      step = 1
                    )
                  )
                )
              ), 
              fluidRow(
                column(12, 
                  shinyFiles::shinyDirButton(
                    id = "btn_cellranger_ref",
                    label = "Folder of reference genome",
                    title = "Please select a CellRanger reference genome directory", 
                    icon = icon("folder"), 
                    style = "width: 100%;"
                  )
                )
              ),
              fluidRow(
                column(12, 
                  shinyFiles::shinyDirButton(
                    id = "btn_fastq_directory", 
                    label = " Folder of fastq", 
                    title = "Please select a directory of fastq files", 
                    icon = icon("folder"), 
                    style = "width: 100%;"
                  )
                )
              ), 
              tags$div(
                style = "margin-top: 8px;",
                uiOutput("ui_cellranger_progress_text"), # cellranger progress text
                # shiny::downloadButton(
                #   "btn_download_cellranger", "Download 10x results",
                #   class = "btn-sm", style = "width: 100%; margin-top: 6px;"
                # ),
                shiny::actionButton(
                  "btn_download_cellranger", "Download 10x results",
                  icon = icon("download"), class = "btn-primary",
                  style = "width: 100%; margin-top: 6px;"
                ), 
                shiny::actionButton(
                  "btn_import_cellranger", "Import results into platform",
                  icon = icon("upload"), class = "btn-primary",
                  style = "width: 100%; margin-top: 6px;"
                )
              )
            ), 
            conditionalPanel(
              condition = "input.radiobtn_import_data_type == 'expression profile'", 
              fluidRow(
                column(6, 
                  shinyFiles::shinyDirButton(
                    "btn_directory", 
                    "Folder select", 
                    "Please select a folder", 
                    icon = icon("folder"), 
                    style = "width: 100%;"
                  )
                ), 
                column(6, 
                  shinyFiles::shinyFilesButton(
                    "btn_file", 
                    "File select", 
                    "Please select an R object file", 
                    multiple = FALSE, 
                    viewtype = "detail", 
                    icon = icon("file"), 
                    style = "width: 100%;"
                  )
                )
              )
            ), 
            tags$p(), 
            shinyFiles::shinyFilesLink(
              id = "link_load_cell_metadata",
              label = "Load cell metadata",
              title = "Please select a file of cell metadata",
              multiple = FALSE,
              class = NULL,
              icon = NULL,
              style = NULL,
              viewtype = "detail"
            ), 
            tags$p(), 
            actionLink("link_add_new_attribute", "Add new attribute", class = "btn-primary"), 
            hr(), 
            h4("2. QC and Normalization", style = "margin-top: 0;"), 
            actionButton(
              "btn_qc_norm_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_qc_norm_settings%2", 
              tagList(
                sliderInput(
                  inputId = "min_nCount", 
                  label = bslib::tooltip(
                    trigger = list("Minimum number of reads per cell:", bsicons::bs_icon("info-circle")), 
                    "The minimum total reads (UMI) required for a single cell, below which cells will be considered low quality and filtered.", 
                    placement = "top"), 
                  min = 0,
                  max = 100,
                  value = 0), 
                sliderInput(
                  inputId = "min_nFeature", 
                  label = bslib::tooltip(
                    trigger = list("Minimum number of genes per cell:", bsicons::bs_icon("info-circle")), 
                    "The minimum number of genes detected in a single cell. Cells with too few genes (such as dead cells/empty droplets) will be filtered.", 
                    placement = "top"), 
                  min = 0,
                  max = 100,
                  value = 0), 
                # sliderInput(
                #   inputId = "min_percent_mt",
                #   label = "min_percent_mt:",
                #   min = 0,
                #   max = 100,
                #   value = 0), 
                sliderInput(
                  inputId = "coef_of_mad",
                  label = bslib::tooltip(
                    trigger = list("Coefficient of Median Absolute Deviation:", bsicons::bs_icon("info-circle")), 
                    "Coefficient for dynamic upper limit. Upper limit = median + coefficient × MAD. Outlier cells exceeding this upper limit will be filtered.", 
                    placement = "top"), 
                  min = 0,
                  max = 10,
                  value = 5), 
                sliderInput(
                  inputId = "num_expressed_genes", 
                  label = bslib::tooltip(
                    trigger = list("# expressed genes:", bsicons::bs_icon("info-circle")), 
                    "At least how many genes must be detected in a single cell (expression level > 0), otherwise the cell will be filtered.", 
                    placement = "top"), 
                  min = 0,
                  max = 100,
                  value = 5), 
                sliderInput(
                  inputId = "num_expressed_cells", 
                  label = bslib::tooltip(
                    trigger = list("# expressed cells:", bsicons::bs_icon("info-circle")), 
                    "At least how many cells a single gene is expressed in (>0), rare genes below this value will be filtered to reduce noise.", 
                    placement = "top"), 
                  min = 0,
                  max = 100,
                  value = 5), 
                sliderInput(
                  inputId = "scale_factor", 
                  label = bslib::tooltip(
                    trigger = list("Scale factor:", bsicons::bs_icon("info-circle")), 
                    "Scaling factor when normalizing the total reads per cell to this value (default 10,000, i.e. CPM-like).", 
                    placement = "top"), 
                  min = 1000,
                  max = 20000,
                  value = 10000, 
                  step = 1000
                )
              )
            ), 
            actionButton(
              "btn_run_qc_normalization", 
              "Run QC and Normalization", 
              icon=icon("paper-plane"), 
              class = "btn-success", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            hr(), 
            h4("3. Principal Component Analysis (PCA)", style = "margin-top: 0;"), 
            actionButton(
              "btn_dimensional_reduction_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_dimensional_reduction_settings%2", 
              tagList(
                selectizeInput(
                  inputId = "picker_find_variable_features_method", 
                  label = "Select a method to find variable features:", 
                  choices = c("vst", "mean.var.plot", "dispersion"),
                  selected = "vst"
                ), 
                sliderInput(
                  inputId = "num_variable_features",
                  label = "Number of variable features:",
                  min = 1000,
                  max = 10000,
                  value = 3000, 
                  step = 1000
                ), 
                sliderInput(
                  inputId = "num_pcs",
                  label = "Number of PCs:",
                  min = 5,
                  max = 100,
                  value = 50, 
                  step = 1
                ), 
                checkboxInput(
                  "checkbox_run_cellcyclescoring", 
                  "Run Cell-Cycle Scoring and Regression", 
                  TRUE
                ), 
              )
            ), 
            actionButton(
              "btn_check_pca_dimensions", 
              "Check PCA Dimensions", 
              icon = NULL, 
              class = "btn-primary", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            actionButton(
              "btn_run_pca", 
              "Run PCA", 
              icon = icon("paper-plane"), 
              class = "btn-success", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            hr(), 
            h4("4. Nonlinear Dimensional Reduction", style = "margin-top: 0;"), 
            actionButton(
              "btn_nonlinear_dimensional_reduction_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_nonlinear_dimensional_reduction_settings%2", 
              tagList(
                selectizeInput(
                  inputId = "picker_nonlinear_dimensional_reduction", 
                  label = "Reduction:", 
                  choices = c("tSNE", "UMAP"),
                  selected = "UMAP"
                ), 
                uiOutput("slider_ndr_num_dims")
              )
            ), 
            actionButton(
              "btn_run_nonlinear_dimensional_reduction", 
              "Run Nonlinear Dimensional Reduction", 
              icon=icon("paper-plane"), 
              class = "btn-success", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            checkboxInput(
              inputId = "checkbox_run_integration_or_not", 
              label = "Run data integration", 
              value = FALSE
            ), 
            conditionalPanel(
              condition = "input.checkbox_run_integration_or_not", 
              selectizeInput(
                inputId = "picker_covariates_for_harmony", 
                label = "Select the name(s) of covariates that harmony will remove its effect:", 
                choices = NULL, 
                selected = NULL, 
                multiple = TRUE
              ), 
              uiOutput("ui_num_pcs_for_harmony"), 
              actionButton(
                "btn_run_data_integration", 
                "Run Data Integration", 
                icon=icon("paper-plane"), 
                class = "btn-success", 
                style = "margin-bottom: 10px; width: 100%;"
              )
            ), 
            hr(), 
            h4("5. Cell Clustering", style = "margin-top: 0;"), 
            actionButton(
              "btn_clustering_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_clustering_settings%2", 
              tagList(
                selectInput(
                  inputId = "picker_clustering_method", 
                  label = "Method:", 
                  choices = c("Louvain", "Leiden"), 
                  selected = "Louvain", 
                  width = "100%"
                ), 
                selectInput(
                  inputId = "picker_reduction_method_for_clustering", 
                  label = "Reduction:", 
                  choices = NULL, 
                  width = "100%"
                ), 
                sliderInput(
                  inputId = "resolution",
                  label = "Resolution:",
                  min = 0.01,
                  max = 1,
                  value = 0.1, 
                  step = 0.01
                ), 
                uiOutput("slider_clustering_num_dims")
              )
            ), 
            actionButton(
              "btn_run_clustering", 
              "Run Clustering", 
              icon=icon("paper-plane"), 
              class = "btn-success", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            hr(), 
            h4("6. Find Markers", style = "margin-top: 0;"), 
            actionButton(
              "btn_find_markers_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_find_markers_settings%2", 
              tagList(
                selectInput(
                  inputId = "picker_find_markers_method", 
                  label = "Method:", 
                  choices = c("Seurat", "COSG"), 
                  selected = "Seurat", 
                  width = "100%"
                ), 
                selectInput(
                  inputId = "picker_find_markers_attribute", 
                  label = "Group by:", 
                  choices = NULL,
                  # selected = picker_attributes[[1]][1], 
                  width = "100%"
                ), 
                shiny::splitLayout(
                  cellWidths = c("auto", "30%"), 
                  cellArgs = list(style = "padding: 4px"),
                  tags$label("Number of markers per cluster:", style = "margin-top: 10px;"), 
                  numericInput(
                    inputId = "num_markers_per_cluster", 
                    label = NULL, 
                    value = 100, 
                    min = 5, 
                    max = 500)
                )
              )
            ), 
            actionButton(
              "btn_run_find_markers", 
              "Run Find Markers", 
              icon=icon("paper-plane"), 
              class = "btn-success", 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            hr(), 
            h4("7. Cell Type Annoatation", style = "margin-top: 0;"), 
            actionButton(
              "btn_celltype_annotation_settings", 
              "Settings", 
              icon=icon("gear"), 
              style = "margin-bottom: 10px; width: 100%;"
            ), 
            conditionalPanel(
              condition = "input.btn_celltype_annotation_settings%2", 
              tagList(
                selectInput(
                  inputId = "picker_cell_attribute_for_annotation", 
                  label = "Please select the cell attribute (generated by step 5) to be annotated:", 
                  choices = NULL, 
                  width = "100%"
                ), 
                shiny::radioButtons(
                  inputId = "radiobtn_annotation_type", 
                  label = "Choose how to annotate cells:", 
                  choices = c("Automatic annotation (LLM)", "Manual annotation"), 
                  selected = "Automatic annotation (LLM)", 
                  inline = TRUE, 
                  width = "100%"
                ), 
                conditionalPanel(
                  condition = "input.radiobtn_annotation_type == 'Automatic annotation (LLM)'", 
                  tagList(
                    selectInput(
                      inputId = "picker_automatic_annotation_llm", 
                      label = "Please select an LLM for automatic annotation:", 
                      choices = c(
                        llm_no_need_api_key, 
                        "deepseek-v4.1-flash (Need API Key)" = "deepseek-flash", 
                        "deepseek-v4-pro (Need API Key)" = "deepseek-v4-pro"
                      ), 
                      width = "100%"
                    ), 
                    conditionalPanel(
                      # condition = "input.picker_automatic_annotation_llm != 'gemini-3.8-flash' && input.picker_automatic_annotation_llm != 'kimi-k2.6'", 
                      condition = sprintf("!['%s'].includes(input.picker_automatic_annotation_llm)", paste(llm_no_need_api_key, collapse = "', '")), 
                      textInput(
                        inputId = "text_api_key", 
                        label = "API key:", 
                        value = "", 
                        placeholder = ""
                      )
                    ), 
                    shiny::radioButtons(
                      inputId = "radiobtn_auto_annotation_type", 
                      label = "Annotation type:", 
                      choices = c("Cell Type", "Cell Subtype"), 
                      selected = "Cell Type", 
                      inline = TRUE, 
                      width = "100%"
                    ), 
                    textInput(
                      inputId = "text_tissue_name", 
                      label = "Tissue name:", 
                      value = "", 
                      placeholder = "e.g. Brain or Heart"
                    ), 
                    conditionalPanel(
                      condition = "input.radiobtn_auto_annotation_type == 'Cell Subtype'", 
                      textInput(
                        inputId = "text_parent_cell_type", 
                        label = "Parent cell type name:", 
                        value = "", 
                        placeholder = "e.g. T cell, Neuron"
                      )
                    )
                    
                  )
                )
              )
            ), 
            conditionalPanel(
              condition = "input.radiobtn_annotation_type == 'Automatic annotation (LLM)'", 
              actionButton(
                "btn_run_automatic_annotation", 
                "Automatic annotation", 
                icon=icon("paper-plane"), 
                class = "btn-success", 
                style = "margin-bottom: 10px; width: 100%;"
              )
            ), 
            conditionalPanel(
              condition = "input.radiobtn_annotation_type == 'Manual annotation'", 
              tagList(
                actionButton(
                  "btn_run_manual_annotation", 
                  "Manual annotation", 
                  icon=icon("paper-plane"), 
                  class = "btn-success", 
                  style = "margin-bottom: 10px; width: 100%;"
                )
              )
            ), 
            hr(), 
            h4("Save Data (Seurat Object).", style = "margin-top: 0;"), 
            shinyFiles::shinySaveButton(
              "btn_save", 
              "Save Seurat Object", 
              "Save seurat object as...", 
              filetype = list(qs2="qs2", qs="qs", `Hierarchical Data Format version 5` = "h5ad", `R object` = "rds"), 
              viewtype = "detail", 
              icon = icon("save"), 
              disabled = TRUE, 
              class = "btn-success", 
              style = "width: 100%;"
            )
          ),
          mainPanel(
            fluidRow(
              column(12, 
                uiOutput("ui_data_info")
              )
            ), 
            br(), 
            fluidRow(
              column(12, 
                uiOutput("ui_qc")
              )
            ), 
            br(), 
            fluidRow( 
              column(12, 
                uiOutput("ui_clustering_cell_dimplot")
              )
            ), 
            br(), 
            fluidRow(
              column(12, 
                uiOutput("ui_find_markers")
              )
            ), 
            br(), 
            fluidRow(
              column(12, 
                uiOutput("ui_celltype_annotation")
              )
            )
          )
        )
      )
    ),  

    ######################
    # Analysis Tools tab #
    ######################
    bslib::nav_menu(
      title = "Analysis Tools", 
      icon = icon("table"), 
      bslib::nav_panel(
        "Visualization of Gene Expression", 
        fluidPage(
          titlePanel(
            title = div(
              "Visualization of Gene Expression", style = "color: #2c3e50; font-weight: bold;"
            )
          ),
          sidebarLayout(
            sidebarPanel(
              width = 3, 
              uiOutput("ui_gene_expression_sidebar")
            ),
            mainPanel(
              uiOutput("ui_gene_expression")
            )
          )
        )
      ), 
      bslib::nav_panel(
        "Differential Expression Analysis", 
        fluidPage(
          titlePanel(
            title = div(
              "Differential Expression Analysis", style = "color: #2c3e50; font-weight: bold;"
            )
          ),
          sidebarLayout(
            sidebarPanel(
              width = 3, 
              tagList(
                h4("1.Select a subset for analysis.", style = "margin-top: 0;"), 
                selectizeInput(
                  inputId = "picker_deg_attribute_cell_subset", 
                  label = "Select an attribute of cells for subset selection: ", 
                  choices = NULL
                ), 
                selectizeInput(
                  inputId = "picker_deg_attribute_cell_subset_values", 
                  label = "Select cell subsets:", 
                  choices = NULL, 
                  selected = NULL, 
                  multiple = TRUE
                ), 
                actionButton(
                  "btn_deg_select_subset", 
                  "Get subset", 
                  icon = NULL, 
                  class = "btn-primary", 
                  style = "margin-bottom: 10px; width: 100%;"
                ), 
                hr(), 
                h4("2.Select two groups for comparison.", style = "margin-top: 0;"), 
                selectizeInput(
                  inputId = "picker_deg_attribute_two_groups", 
                  label = "Select an attribute of cells for selecting two groups: ", 
                  choices = NULL
                ), 
                selectizeInput(
                  inputId = "picker_deg_attribute_two_groups_values", 
                  label = "Select two groups for differential expression analysis:", 
                  choices = NULL, 
                  selected = NULL, 
                  multiple = TRUE
                ), 
                hr(), 
                h4("3.Select a method.", style = "margin-top: 0;"), 
                selectizeInput(
                  inputId = "picker_find_deg_method", 
                  label = "Select a method to find DEGs:", 
                  choices = c("Seurat", "Pseudobulk"),
                  selected = "Seurat"
                ), 
                checkboxInput(
                  inputId = "checkbox_deg_run_enrichment_or_not", 
                  label = "Run enrichment analysis.", 
                  value = FALSE
                ), 
                hr(), 
                actionButton(
                  "btn_run_deg", 
                  "Run Differential Expression Analysis", 
                  icon=icon("paper-plane"), 
                  class = "btn-success", 
                  style = "margin-bottom: 10px; width: 100%;"
                )
              )
            ),
            mainPanel(
              fluidRow(
                column(12, 
                  uiOutput("ui_deg_result")
                )
              )
            )
          )
        )
      ), 
      bslib::nav_panel(
        "inferCNV", 
        fluidPage(
          titlePanel(
            title = div(
              "inferCNV", 
              style = "color: #2c3e50; font-weight: bold;"
            )
          ),
          sidebarLayout(
            sidebarPanel(
              width = 3, 
              tagList(
                h4("1.Select a sample.", style = "margin-top: 0;"), 
                selectizeInput(
                  inputId = "picker_infercnv_attribute_sample", 
                  label = "Please select a sample: ", 
                  choices = NULL
                ), 
                hr(), 
                h4("2.Select reference groups.", style = "margin-top: 0;"), 
                selectizeInput(
                  inputId = "picker_infercnv_attribute_reference_group", 
                  label = "Select an attribute of cells for reference groups: ", 
                  choices = NULL
                ), 
                selectizeInput(
                  inputId = "picker_infercnv_attribute_reference_group_values", 
                  label = "Select reference groups:", 
                  choices = NULL, 
                  selected = NULL, 
                  multiple = TRUE
                ), 
                hr(), 
                h4("3.(Optional) Select downsampling ratio for observation cells.", style = "margin-top: 0;"), 
                # textOutput("text_observation_cell_num_infercnv") %>% 
                #   htmltools::tagAppendAttributes(style = "white-space: pre-wrap;"), 
                sliderInput(
                  inputId = "slider_downsample_pct_infercnv",
                  label = "Downsampling ratio (%):", 
                  min = 0.1,
                  max = 100, 
                  step = 0.1, 
                  value = 100), 
                hr(), 
                h4("4.Setting parameters for inferCNV program.", style = "margin-top: 0;"), 
                radioButtons(
                  inputId = "radiobutton_hmm_infercnv", 
                  label = bslib::tooltip(
                    trigger = list("Use HMM or not:", bsicons::bs_icon("info-circle")), 
                    "When set to True, runs HMM to predict CNV level.", 
                    placement = "top"), 
                  choices = c("TRUE", "FALSE"), 
                  inline = TRUE
                ), 
                sliderInput(
                  inputId = "slider_cutoff_infercnv", 
                  label = bslib::tooltip(
                    trigger = list("Cutoff:", bsicons::bs_icon("info-circle")), 
                    "Cut-off for the min average read counts per gene among reference cells. 10X data recommended 0.1, Smart-seq recommended 1.", 
                    placement = "top"), 
                  min = 0,
                  max = 1,
                  value = 0.1), 
                radioButtons(
                  inputId = "radiobutton_output_format_infercnv", 
                  label = "Select the output file format:", 
                  choices = c("pdf", "png"), 
                  inline = TRUE
                ), 
                conditionalPanel(
                  condition = "input.radiobutton_output_format_infercnv == 'png'", 
                  selectizeInput(
                    inputId = "png_dpi_infercnv", 
                    label = "dpi: ", 
                    choices = c(150, 300, 600),
                    selected = 300
                  )
                ), 
                sliderInput(
                  inputId = "slider_cores_infercnv",
                  label = "Select number of threads for parallel steps:",
                  min = 1,
                  max = TotalCores,
                  value = floor(TotalCores / 2), 
                  step = 1
                ), 
                hr(), 
                actionButton(
                  "btn_run_infercnv", 
                  "Run inferCNV", 
                  icon=icon("paper-plane"), 
                  class = "btn-success", 
                  style = "margin-bottom: 10px; width: 100%;"
                )
              )
            ),
            mainPanel(
              fluidRow(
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
                          uiOutput("ui_download_png_infercnv")
                        ), 
                        position = "right", 
                        open = TRUE, 
                        border = TRUE
                      ), 
                      fluidRow(
                        column(12, 
                          uiOutput("ui_plot_infercnv")
                        )
                      )
                    )
                  )
                )
              )
            )
          )
        )
      )
    ),  

    
    ##########
    # Help tab
    ##########
    bslib::nav_panel("Help",
      icon = shiny::icon("question-circle"), 
      fluidPage(
        titlePanel("FAQ"), 
        br(), 
        build_faq(qa_list, open_index = NULL)
      )
    )
  )

)

