
observe({
	shiny::req(obj[["so"]])
	obj[["so_geneset"]] <- obj[["so"]]
})


# ---------- 1. 加载所有基因集数据库，构建查找表 ----------
geneset_lookup <- reactive({
	shiny::req(obj[["species"]])
	species <- obj[["species"]]

	if (species %in% c("human", "Human", "HUMAN")) {
		kegg_name <- "hsa"
		hallmark_species <- "human"
	} else if (species %in% c("mouse", "Mouse", "MOUSE")) {
		kegg_name <- "mmu"
		hallmark_species <- "mouse"
	}
  withProgress(message = "Loading geneset database...", value = 0, {
    # Loading GO BP
    incProgress(1/6, detail = "Loading GO BP")
    go_bp <- geneset::getGO(org = species, ont = "bp")
    
    # Loading GO MF
    incProgress(1/6, detail = "Loading GO MF")
    go_mf <- geneset::getGO(org = species, ont = "mf")
    
    # Loading GO CC
    incProgress(1/6, detail = "Loading GO CC")
    go_cc <- geneset::getGO(org = species, ont = "cc")
    
    # Loading KEGG 通路
    incProgress(1/6, detail = "Loading KEGG")
    kegg <- geneset::getKEGG(org = kegg_name, category = "pathway")

    # Loadinghallmark（SeuratExtend）
    incProgress(1/6, detail = "Loading HALLMARK")
    hallmark <- hall50[[hallmark_species]]
    
    incProgress(1/6, detail = "Finished.")
  })
  
  # 辅助函数：处理每个数据库返回的对象，构建查找表
  build_lookup <- function(x, source_label) {
  	if (source_label == "HALLMARK") {
  		id_vec <- paste0("hallmark_", 1:length(x))
  		name_vec <- gsub(pattern="HALLMARK_", replacement="", x=names(x)) %>% tolower()
  		gene_vec <- lapply(x, function(v){paste0(v, collapse=",")}) %>% unlist() %>% unname()
  		merged <- data.frame(id=id_vec, name=name_vec, genes=gene_vec)
		} else {
			# x 包含 geneset (id, gene) 和 geneset_name (id, term)
	    geneset_df <- x$geneset        # id, gene
	    colnames(geneset_df)[1] <- "id"
	    term_df <- x$geneset_name      # id, term
	    
	    # 按 id 合并基因（一个基因集可能有多行基因）
	    genes_by_id <- aggregate(gene ~ id, data = geneset_df, 
	                             FUN = function(x) paste(unique(x), collapse = ","))
	    
	    # 合并名称
	    merged <- merge(genes_by_id, term_df, by = "id")
		}
    
    
    # 构建命名列表，key 为显示名称（例如 "细胞周期 (GO:BP)"）
    lookup <- list()
    for (i in 1:nrow(merged)) {
      display_name <- paste0(merged$name[i], " (", source_label, ")")
      # display_name <- merged$name[i]
      lookup[[display_name]] <- list(
        id = merged$id[i],
        name = merged$name[i],
        genes = merged$gene[i],
        gene_count = length(strsplit(merged$gene[i], ",")[[1]]),
        source = source_label
      )
    }
    return(lookup)
  }
  
  # 合并所有数据库
  c(
    build_lookup(go_bp, "GO:BP"),
    build_lookup(go_mf, "GO:MF"),
    build_lookup(go_cc, "GO:CC"),
    build_lookup(kegg, "KEGG"), 
    build_lookup(hallmark, "HALLMARK")
  )
})

# ---------- 2. 右侧搜索添加UI（依赖查找表） ----------
output[["ui_geneset_input_database"]] <- renderUI({
  shiny::req(geneset_lookup())  # 确保数据加载完成
  lookup <- geneset_lookup()
  all_choices <- names(lookup)  # 所有基因集的显示名称
  
  myBox(
    title = "Add geneset by searching the database", 
    closable = FALSE, 
    status = "purple", 
    solidHeader = FALSE, 
    width = 12, 
    collapsible = TRUE, 
    collapsed = FALSE, 
    sidebar = NULL, 
    content = tagList(
      shinyWidgets::virtualSelectInput(
        inputId = "picker_search_geneset_database",
        label = NULL,
        choices = all_choices,
        selected = NULL,
        multiple = TRUE,
        search = TRUE,
        width = "100%",
        inline = FALSE,
        maxValues = 18
      ),
      actionButton(
        "btn_add_geneset_database",
        "Add Geneset",
        icon = icon("plus"),
        class = "btn-primary"
      ),
      br(), br(), 
      helpText("Enter keywords in the input box, and the matching gene sets will be displayed in real time below. After selecting, click the button to add to the list.")
    )
  )
})

# ---------- 3. 存储已添加基因集的反应值 ----------
added_genesets <- reactiveVal(data.frame(
  # id = character(),           # 唯一标识
  display_name = character(), # 显示名称
  gene_count = integer(),     # 基因数量
  source = character(),       # 来源
  stringsAsFactors = FALSE
))

# ---------- 4. 手动添加逻辑 ----------
observeEvent(input[["btn_add_geneset_custom"]], {
  # 检查输入是否完整
  if (is.null(input[["text_custom_name"]]) || input[["text_custom_name"]] == "" ||
      is.null(input[["text_custom_genes"]]) || input[["text_custom_genes"]] == "") {
    showNotification("Please fill in the geneset name and gene list", type = "error")
    return()
  }
  
  # 解析基因列表（支持换行或逗号分隔）
  genes_text <- input[["text_custom_genes"]]
  # 替换逗号为换行，然后按换行分割，去除空白，去重
  genes <- unique(trimws(unlist(strsplit(gsub(",", "\n", genes_text), "\n"))))
  genes <- genes[genes != ""]  # 移除空字符串
  
  if (length(genes) == 0) {
    showNotification("Gene list cannot be empty", type = "error")
    return()
  }
  
  # 生成唯一ID（简单使用时间戳+随机数）
  # new_id <- paste0("custom_", format(Sys.time(), "%Y%m%d%H%M%S"), "_", sample(1000, 1))
  
  # 添加到反应值
  current <- added_genesets()
  new_row <- data.frame(
    # id = new_id,
    display_name = input[["text_custom_name"]],
    gene_count = length(genes),
    source = "Manual input",
    stringsAsFactors = FALSE
  )
  added_genesets(rbind(current, new_row))
  
  # 可选：清空输入框
  updateTextInput(session, "text_custom_name", value = "")
  updateTextAreaInput(session, "text_custom_genes", value = "")
  
  showNotification("Manual gene set added successfully", type = "message")
})

# ---------- 5. 数据库添加逻辑 ----------
observeEvent(input[["btn_add_geneset_database"]], {
  selected <- input[["picker_search_geneset_database"]]
  if (is.null(selected) || length(selected) == 0) {
    showNotification("Please select at least one geneset.", type = "error")
    return()
  }
  
  lookup <- geneset_lookup()
  current <- added_genesets()

  
  # 遍历每个选中的基因集，添加到列表
  for (disp_name in selected) {
    info <- lookup[[disp_name]]
    if (!is.null(info)) {
      # new_id <- paste0("db_", format(Sys.time(), "%Y%m%d%H%M%S"), "_", sample(1000, 1))
      new_row <- data.frame(
        # id = new_id,
        display_name = info$name,
        gene_count = info$gene_count,
        source = info$source,
        stringsAsFactors = FALSE
      )
      # print(current)
      # cat("\n--------------------------------------------------------\n")
      # print(new_row)
      current <- rbind(current, new_row)
    }
  }

  
  added_genesets(current)
  
  # 可选项：清空选择
  updateVirtualSelect(inputId = "picker_search_geneset_database", selected = character(0))
  
  showNotification("Geneset from database added successfully", type = "message")
})

# ---------- 6. 删除单个基因集（通过按钮触发）----------
observeEvent(input[["delete_btn"]], {
  id_to_delete <- input[["delete_btn"]] %>% as.numeric()
  # print(glue::glue("id: {id_to_delete}"))
  current <- added_genesets()
  # 过滤掉匹配的id
  new <- current[-id_to_delete, ]
  # new <- current[current$id != id_to_delete, ]
  # new$id <- as.character(1:nrow(new))
  added_genesets(new)
})

# ---------- 7. 清除所有基因集 ----------
observeEvent(input[["btn_geneset_clear_all"]], {
  added_genesets(data.frame(
    # id = character(),
    display_name = character(),
    gene_count = integer(),
    source = character(),
    stringsAsFactors = FALSE
  ))
  obj[["geneset_display_df"]] <- NULL
  showNotification("All genesets are deleted.", type = "message")
})

# ---------- 8. 渲染已添加基因集表格 ----------
output[["df_added_genesets_info"]] <- DT::renderDT({
  df <- added_genesets()

  if (nrow(df) == 0) {
    # 返回空表格
    return(datatable(data.frame(提示 = "No genesets available."), options = list(dom = "t")))
  }

  # 删除重复基因集
  df <- df[!duplicated(df), ]
  
  # 创建删除按钮列，每个按钮用唯一id触发
  df$id <- as.character(1:nrow(df))
  df[, "Operation"] <- sprintf(
    '<button class="btn btn-danger btn-sm" onclick="Shiny.setInputValue(\'delete_btn\', \'%s\', {priority: \'event\'})">Delete</button>',
    df$id
  )
  
  # 选择要显示的列（隐藏id）
  display_df <- df[, c("display_name", "gene_count", "source", "Operation")]
  display_df[, "display_name"] <- gsub(pattern="\\(.*\\)", replacement="", display_df[, "display_name"])
  # print(display_df)
  colnames(display_df) <- c("Geneset Name", "Number of Genes", "Source", "Operation")
  rownames(display_df) <- 1:nrow(display_df)
  
  obj[["geneset_display_df"]] <- display_df

  DT::datatable(
    display_df,
    escape = FALSE,   # 允许HTML渲染
    options = list(
      pageLength = 5,
      lengthMenu = c(5, 10, 15, 20),
      dom = "Bfrtip",
      columnDefs = list(list(className = "dt-center", targets = "_all"))
    ),
    rownames = TRUE
  )
})


output[["ui_geneset"]] <- renderUI({
	if (is.null(obj[["so_geneset"]])) {
		out <- fluidRow(column(12, div(strongTitleHTML("Please load single-cell data first.")), align = "center"))
	} else {
		picker_attributes <- get_attributes_picker_content(obj[["so_geneset"]], pattern_vec = CANDIDATE_GROUP_NAME)
		out <- fluidRow(
			column(12, div(strongTitleHTML("Geneset Analysis")), align = "center"), 
			hr(), 
			hr(), 
			### input ###
			### 手动 ###
			column(6, 
				myBox(
	        title = "Manually input gene set", 
	        closable = FALSE, 
	        status = "purple", 
	        solidHeader = FALSE, 
	        width = 12, 
	        collapsible = TRUE, 
	        collapsed = FALSE, 
	        sidebar = NULL, 
	        content = tagList(
	          textInput(
	          	"text_custom_name", 
	          	"Geneset Name", 
	          	placeholder = "e.g. apoptosis-related genes"),
		        textAreaInput(
		        	"text_custom_genes", 
		        	"Input a gene list",
		          placeholder = "Enter gene names, separated by one or a comma per line.\nFor example, \nTP53\nBRCA1\nMYC",
		          rows = 6
		        ),
		        actionButton(
		        	"btn_add_geneset_custom", 
		        	"Add Geneset",
		          icon = icon("plus"),
		          class = "btn-primary"
		        ),
		        br(), br(),
		        helpText("Supports inputting multiple genes, separated by newlines or commas.")
	        )
	      )
			), 
			### 搜索数据库 ###
			column(6, 
				uiOutput("ui_geneset_input_database")
			), 
			hr(), 
			### 基因集列表 ###
			column(12, 
				myBox(
	        title = "List of added gene sets", 
	        closable = FALSE, 
	        status = "purple", 
	        solidHeader = TRUE, 
	        width = 12, 
	        collapsible = TRUE, 
	        collapsed = FALSE, 
	        sidebar = NULL, 
	        content = tagList(
	          DT::DTOutput("df_added_genesets_info"),
			      br(), 
			      column(2, 
				      actionButton(
				      	"btn_geneset_clear_all", 
				      	"Clear",
				        icon = icon("trash-alt"),
				        class = "btn-danger"
				      )
			      ), 
			      column(2, 
				      actionButton(
				      	"btn_plot_geneset", 
				      	"Plot",
				        icon = icon("drafting-compass"),
				        class = "btn-primary"
				      )
			      )
	        )
	      )
			), 
			hr(), 
			column(12, 
				myBox(
	        title = "Plot", 
	        closable = FALSE, 
	        status = "purple", 
	        solidHeader = TRUE, 
	        width = 12, 
	        collapsible = TRUE, 
	        collapsed = FALSE, 
	        sidebar = NULL, 
	        content = tagList(
	          fluidRow(
	          	column(12, 
	          		selectizeInput(
	                inputId = "picker_geneset_attribute", 
	                label = "Select a cell attribute:", 
	                choices = picker_attributes, 
	                selected = picker_attributes[1], 
	                width = "100%", 
	                multiple = FALSE, 
	                options = list(`non-selected-text` = "Choose one attribute...")
	              )
	          	), 
	          	column(2), 
	          	column(8, 
	          		plotOutput("plot_geneset_heatmap")
	          	), 	
	          	column(2)
	          )
	        )
	      )
			)
		)
	}
	
	return(out)
})


observeEvent(input[["btn_plot_geneset"]], {
	shiny::req(
		obj[["geneset_display_df"]], 
		obj[["so_geneset"]], 
		input[["picker_geneset_attribute"]]
	)
	so <- obj[["so_geneset"]]
	lookup <- geneset_lookup()

	geneset_vec <- obj[["geneset_display_df"]][, "Geneset Name"]
	source_label_vec <- obj[["geneset_display_df"]][, "Source"]

	withProgress(message = "Calculation in progress", detail = "This may take a while...", value = 0, {
		for (i in 1:length(geneset_vec)) {
			incProgress(1/(length(geneset_vec)+1), 
	      message = "Calculating geneset score by AUCell...", 
	      detail = ""
	    )
			gn <- glue::glue("{geneset_vec[i]} ({source_label_vec[i]})") 
			geneset_genes <- strsplit(lookup[[gn]]$genes, split=",")[[1]]
			gene_vec <- intersect(geneset_genes, rownames(so))
			# print(gene_vec)
			so <- run_AUCell_score(
	      so, 
	      assay = "RNA", 
	      slot = "counts", 
	      geneset = gene_vec, 
	      geneset_name = gn
	    )
		}
		incProgress(1/(length(geneset_vec)+1), 
      message = "Success.", 
      detail = ""
    )
    obj[["so_geneset"]] <- so
	})
	

	groupby <- input[["picker_geneset_attribute"]]
	df <- so@meta.data
	mat <- df %>%
    dplyr::group_by(!!sym(groupby)) %>%
    dplyr::summarise(dplyr::across(tidyselect::starts_with("AUCell_"), mean, na.rm = TRUE))


  mat <- mat %>% tibble::column_to_rownames(groupby) %>% as.matrix()

  mat <- scale(mat)

	# avg_rna <- AverageExpression(obj.rna, features = c(
  #   "GPAM", "FASN", # adipocytes
  #    "RYR2", "MYH7", # vCMs
  #   "VWF", "PECAM1", # Endo
  #   "DCN", "PDGFRA", # Fib
  #   "CD8A", "IL7R", # Lymphoid
  #   "KIT", "CPA3", # Mast cells
  #   "CD14", "C1QA", # Myeloid
  #   "NRXN1", # Neuronal 
  #   "RGS5", "ABCC9", # Pericyte
  #   "MKI67", # cycling
  #   "MYH11", "MYLK" # vSMCs
  #   ))$RNA

	# avg_rna_scale <- t(scale(t(avg_rna)))

	# avg_rna_scale <- avg_rna_scale[, c("Adipo", "CM", "Endo", "Fib", "Lymphoid" , "Mast", "Myeloid",
	#                                   "Neuronal", "Pericyte", "prolif", "vSMCs")]

	# colnames(avg_rna_scale) <- c("Adipocytes", "vCMs", "Endothelial", "Fibroblast", "Lymphoid", "Mast cells",
	#                             "Myeloid", "Neuronal", "Pericyte", "cycling cells", "vSMCs")

	ht <- ComplexHeatmap::Heatmap(t(mat),
    rect_gp = gpar(col = "black", lwd = 0.5),
		# col = ArchR::paletteContinuous("solarExtra", n = 100),
		cluster_rows = FALSE,
		cluster_columns = FALSE,
		name = "AUCell Score")
	obj[["plot_object_geneset_heatmap"]] <- ht
})


output[["plot_geneset_heatmap"]] <- renderPlot({
	shiny::req(
		obj[["plot_object_geneset_heatmap"]]
	)	

	ht <- obj[["plot_object_geneset_heatmap"]]
	return(ht)
})