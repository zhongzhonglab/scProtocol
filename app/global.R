suppressPackageStartupMessages({
  library(shinythemes)
  library(shinyWidgets)
  library(shinyBS)
  library(shinyjs)
  library(shinycssloaders)
  library(rintrojs)
  library(DT)
  library(reactable)
  library(markdown)
  library(ggpubr)
  library(ggplot2)
  # library(ggExtra)
  library(plotly)
  library(bslib)
  library(dplyr)
  library(patchwork)
  library(Seurat)
  # library(SeuratExtend)
  # library(SCopeLoomR)
  # library(AUCell)
  # library(SCENIC)

  library(DBI)
  library(pool)
  library(parallel)
  library(future)
  library(promises)

  # For some of the plots:
  #library(dplyr)
  library(KernSmooth)
  library(RColorBrewer)
  library(grid)
  library(ComplexHeatmap)
  library(data.table)

  library(org.Hs.eg.db)  # 人类基因数据库
  library(org.Mm.eg.db)  # 小鼠基因数据库
  library(clusterProfiler)
})

app_dir <- normalizePath(getwd(), winslash = "/")

options(scipen = 999)
options(shinyApp.data = NULL)
options(shiny.maxRequestSize = 2*1024^3) # max file size: 2GB

Sys.setenv(USE_DEEPCELLSEEK_API = "TRUE")
Sys.setenv(TZ = "Asia/Shanghai") # default: Etc/UTC

source("utils/qa.R")
source("utils/basic_analysis.R")
source("utils/DEG.R")


if (dir.exists("JobManagement/SCENIC/") == FALSE) {
  dir.create("JobManagement/SCENIC/inputs/", recursive = TRUE)
  dir.create("JobManagement/SCENIC/outputs/", recursive = TRUE)
}



################ shiny theme ################
if (require(bslib)) {
  shiny_theme <- bslib::bs_theme(version = 5, bootswatch = "flatly")
  # shiny_theme <- bslib::bs_theme(bootswatch = "flatly")
  # shiny_theme <- shinythemes::shinytheme("flatly")
} else {
  shiny_theme <- NULL
}
card_height <- "600px"
card_sidebar_width <- 300


################# The computing power of local PC ###################
TotalCores <- parallel::detectCores()
TotalRAM <- floor(as.numeric(stringr::str_extract(
  system("cat /proc/meminfo | grep MemTotal", intern = TRUE), "\\d+")) / 1024 / 1024)


################# config #################
# config <- configr::read.config(file = file.path("config-files/config.yaml"))
# custom_colors_list <- list()
# colors_dutch <- config$global_settings$color_settings$colors_dutch
# colors_spanish <- config$global_settings$color_settings$colors_spanish
# colors_german <- config$global_settings$color_settings$colors_german
# colors_china <- config$global_settings$color_settings$colors_china
# custom_colors_list$discrete <- c(colors_dutch, colors_spanish, colors_german, colors_china)
# custom_colors_list$samples <- config$global_settings$color_settings$colors_samples %>% unlist()



############################ Self-defined important attribute ######################
CONDITION_KEYWORD <- c("Condition", tolower("Condition"), toupper("Condition"), "sample_type", "SampleType", "sampleType")
TIME_KEYWORD <- c("Day", tolower("Day"), toupper("Day"), 
  "Eday", tolower("Eday"), toupper("Eday"), 
  "Week", tolower("Week"), toupper("Week"), 
  "Time", tolower("Time"), toupper("Time"), 
  "Age", tolower("Age"), toupper("Age"), 
  "Pcw", tolower("Pcw"), toupper("Pcw"), 
  "developmental_stage"
)
SAMPLE_KEYWORD <- c(
  "Sample", tolower("Sample"), toupper("Sample"), 
  "Donor", tolower("Donor"), toupper("Donor"), 
  "orig.ident", tolower("orig.ident"), toupper("orig.ident")
)
SEX_KEYWORD <- c("Sex", tolower("Sex"), toupper("Sex"))
CELLTYPE_KEYWORD <- c("Celltype", tolower("Celltype"), toupper("Celltype"), "CellType", "cell_type", "Cell_type", "Cell_Type")
REGION_KEYWORD <- c("region", tolower("region"), toupper("region"), 
	"site", tolower("site"), toupper("site"), 
  "position", tolower("position"), toupper("position"), 
  "location", tolower("location"), toupper("location")
)

CANDIDATE_GROUP_NAME <- c(
  CONDITION_KEYWORD, 
  TIME_KEYWORD, 
  SAMPLE_KEYWORD, 
  SEX_KEYWORD, 
  CELLTYPE_KEYWORD, 
  REGION_KEYWORD
)



######################### LLM info list ######################
LLM_info_list <- list(
  "gemini-2.5-flash" = list("Provider" = "Gemini", "label" = "gemini-2.5-flash"), 
  "doubao-seed-1-6-250615" = list("Provider" = "Doubao", "label" = "doubao"), 
  "deepseek-v4-flash" = list("Provider" = "DeepSeek", "label" = "deepseek-v4-flash"), 
  "deepseek-v4-pro" = list("Provider" = "DeepSeek", "label" = "deepseek-v4-pro")
)



######################### Create directory for download #######################
# location of figure file
figure_dir <- file.path(getwd(), ".figure")
if (dir.exists(dirname(figure_dir)) == FALSE) {
  dir.create(dirname(figure_dir))
}






# 数据库初始化
init_database <- function(
  dbname = "scprotocol.sqlite"
) {
  # 定义 SQLite 标志常量（从 SQLite 头文件获取）
  SQLITE_OPEN_READWRITE <- 0x00000002
  SQLITE_OPEN_CREATE <- 0x00000004
  SQLITE_OPEN_FULLMUTEX <- 0x00010000
  if (!dir.exists("SQL")) {
    dir.create("SQL")
  }

  path <- file.path("SQL", dbname)

  if (file.exists(path)) {
    unlink(path)
  }

  flags <- bitwOr(bitwOr(SQLITE_OPEN_READWRITE, SQLITE_OPEN_CREATE), SQLITE_OPEN_FULLMUTEX)

  # 每次都创建新连接确保隔离
  pool <- pool::dbPool(
    RSQLite::SQLite(),
    dbname = path,
    synchronous = "off",
    flags = flags
  )
  
  
  # 设置页面大小优化内存
  # dbExecute(pool, "PRAGMA page_size = 4096;")
  # dbExecute(pool, "PRAGMA cache_size = -2000;") # 2000页缓存约8MB
  
  return(pool)
}

# 响应式数据库连接（全局）
db_pool <- init_database(dbname = "scprotocol.sqlite")
# 当Shiny应用停止时，应该关闭连接池
onStop(function() {
  poolClose(db_pool)
  gc()
})





##---------------------------------------------------------------------------------------##
## Custom functions.
## Thanks: https://github.com/romanhaa/cerebroApp/blob/master/inst/shiny/v1.3/shiny_UI.R
## Thanks: LLM (DeepSeek, Qwen)
##---------------------------------------------------------------------------------------##

myBox <- function(
  title = "Title", 
  closable = FALSE, 
  status = "primary", 
  solidHeader = TRUE, 
  width = 12, 
  height = NULL, 
  collapsible = TRUE,
  collapsed = FALSE, 
  sidebar = NULL, 
  content = NULL
) {
    shinydashboardPlus::box(
      title = title, 
      closable = closable, 
      status = status,
      solidHeader = solidHeader,
      width = width, 
      height = height, 
      collapsible = collapsible,
      collapsed = collapsed, 
      sidebar = sidebar, 
      content
    )
}

myInfoButton <- function(id, ...) {
  actionButton(
    inputId = id,
    label = "info",
    icon = NULL,
    class = "btn-xs",
    title = "Show additional information for this panel.",
    ...
  )
}

boxTitle <- function(title) {
  p(title, style = "padding-right: 5px; display: inline")
}


get_seurat_version <- function(so) {
  version <- so@version %>% as.character()
  version_num <- stringr::str_sub(version, 1, 1)
  if ("layers" %in% slotNames(so@assays$RNA)) {
    return("V5")
  } else {
    return("V4")
  }
}



myTimeStamp <- function()
{
  a <- as.character(Sys.time())
  a <- a %>% stringr::str_remove_all(c("-")) %>%
             stringr::str_remove_all(c(" ")) %>%
             stringr::str_remove_all(c(":"))
  return(a)
}


remove_punct <- function(string) 
{
  ### Remove punct in the beginning and the end of a string.
  while (grepl("[[:punct:]]", substr(string, 1, 1))) 
  {
    string <- sub("^.", "", string)
  }

  while (grepl("[[:punct:]]", substr(string, nchar(string), nchar(string)))) 
  {
    string <- sub(".$", "", string)
  }

  # remove whitespace
  string <- trimws(string, which = c("both"))

  return(string)
}


myTooltip <- function(title, note, class = "help-tip")
{
  htmlCode <- paste0("<table><tr><td><strong>", title, "</strong></td>", 
                     "<td><div class=", class, "><p>", note, "</p></div></td></tr></table>")
  return(shiny::HTML(htmlCode))
}


strongTitleHTML <- function(title)
{
    return(HTML(paste0('<h2 style="text-align: center; margin-top: 0"><strong>', 
                       title, 
                       '</strong></h2>')))
}


myActionButton <- function(inputId, label, btn.style="", css.class="") {
  if ( btn.style %in% c("primary","info","success","warning","danger","inverse","link")) {
    btn.css.class <- paste("btn", btn.style, sep="-")
  } else {
    btn.css.class <- btn.style
  }
  tags$button(id=inputId, 
                type="button", 
                class=paste("btn action-button", btn.css.class, css.class, collapse=" "), 
                label)
}


myActionButton2 <- function(inputId, label, class="", btn.style = "default", style = "vertical-align:middle", type = "button")
{
    if ( btn.style %in% c("primary","info","success","warning","danger","inverse","link")) {
      btn.style <- paste("btn", btn.style, sep="-")
    }
    
    # id <- paste0('id="', inputId, '"')
    # class <- paste0('class="btn action-button ', btn.style, '"')
    # Style <- paste0('style="', style, '"')
    # Type <- paste0('type="', type, '"')
    # spanLabel <- paste0('<span>', label, '</span>')
    # HTML(paste0('<button ', id, ' ', class, ' ', Style, ' ', Type, '>', spanLabel, '</button>'))

    shinyBS::bsButton(inputId = inputId, 
                      label = shiny::span(label), 
                      class = class, 
                      style = btn.style)
}


calPercentageExpressedCells <- function(vec)
{
    if (any(is.na(vec)))
    {
        return(NA)
    }

    if (min(vec) >= 0)
    {
        return(round(sum(vec > 0) / length(vec), 4))
    } else
    {
        # stop("Have negative values!")
        return(NA)
    }
  
}


changeStyleExpressedCellsForReactable <- function()
{
  jscode <- "function(cellInfo) {
               let value = '' 
               let pct = '';
               
               if (!cellInfo || isNaN(cellInfo.value)) {
                value = 'NA'
                value = value.padStart(5)
                pct = '0%';
               } else {  

                 if (cellInfo.value == 1)
                 {
                    // Format as percentage
                    pct = (cellInfo.value * 100) + '%'
                 } else 
                 {
                   // Format as percentage
                   pct = (cellInfo.value * 100).toFixed(1) + '%';
                 }
                   

                 // Pad single-digit numbers
                 value = pct.padStart(5)
               }
                
               // Render bar chart
               return (
                 '<div class=\"bar-cell\">' +
                   '<span class=\"number\">' + value + '</span>' +
                   '<div class=\"bar-chart\" style=\"background-color: #e1e1e1\">' +
                     '<div class=\"bar\" style=\"width: ' + pct + '; background-color: #fc5185\"></div>' +
                   '</div>' +
                 '</div>'
               )
            }"
  return(jscode)
}


convert_seurat_v5_to_v4 <- function(so) {
  so2 <- SeuratObject::JoinLayers(so)

  if (class(so2@assays$RNA@layers$counts) %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    counts <- as(so2@assays$RNA@layers$counts, "dgCMatrix")
    rownames(counts) <- rownames(so2)
    colnames(counts) <- colnames(so2)
    so2@assays$RNA@layers$counts <- counts
  }

  if (class(so2@assays$RNA@layers$data) %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    data <- as(so2@assays$RNA@layers$data, "dgCMatrix")
    rownames(data) <- rownames(so2)
    colnames(data) <- colnames(so2)
    so2@assays$RNA@layers$data <- data
  }

  if (class(so2@assays$RNA@layers$scale.data) %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    scale.data <- as(so2@assays$RNA@layers$scale.data, "matrix")
    so2@assays$RNA@layers$scale.data <- scale.data
  }

  so3 <- scCustomize::Convert_Assay(so2, convert_to = "V3")

  return(so3)
}


so2sce <- function(so, seurat_version = "v5", add_colData = TRUE, add_rowData = TRUE, 
                   add_reducedDims = TRUE, add_metadata = TRUE) {
  if (seurat_version %in% c("v5", "V5")) {
    so <- SeuratObject::JoinLayers(so)
    count_mat <- so@assays$RNA@layers$counts
  } else if (seurat_version %in% c("v4", "V4", "v3", "V3")) {
    count_mat <- so@assays$RNA@counts
  }
  
  if (class(count_mat) %in% c("RenameDims", "IterableMatrix")) {
    count_mat <- as(count_mat, "dgCMatrix")
  }

  colnames(count_mat) <- colnames(so)
  rownames(count_mat) <- rownames(so)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = count_mat))

  # 添加细胞元数据
  if (add_colData) {
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(so[[]], row.names = colnames(so))
  }
  
  # 添加基因元数据（如有）
  # if (add_rowData && !is.null(so[["RNA"]]@meta.features)) {
  #   SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(so[["RNA"]]@meta.features, 
  #                                        row.names = rownames(so))
  # }
  
  # 添加降维结果
  if (add_reducedDims) {
    red_names <- Reductions(so)
    if (!is.null(red_names)) {
      for (nm in red_names) {
        emb <- so[[nm]]@cell.embeddings
        if (!is.null(emb) && nrow(emb) == ncol(sce)) {
          SingleCellExperiment::reducedDim(sce, nm) <- as.matrix(emb)
        }
      }
    }
  }
  
  # 添加主实验元数据
  if (add_metadata) {
    S4Vectors::metadata(sce) <- so@misc
  }

  return(sce)
}


convertHumanSymbol2Mouse <- function(human_symbols) {
  df <- homologene::homologene(human_symbols, inTax = 9606, outTax = 10090)
  mouse_symbols <- df[, "10090"]
  return(mouse_symbols)
}

convertMouseSymbol2Human <- function(mouse_symbols) {
  df <- homologene::homologene(mouse_symbols, inTax = 10090, outTax = 9606)
  human_symbols <- df[, "9606"]
  return(human_symbols)
}


getCellGroupNames <- function(so) {
  if (is.null(so)) {return(NULL)}
  group_names <- colnames(so@meta.data)[sapply(so@meta.data, class) %in% c("character", "factor")]
  res <- c()
  for (i in 1:length(group_names)) {
    if (length(unique(so@meta.data[, group_names[i]])) < nrow(so@meta.data)) {
      res <- c(res, group_names[i])
    }
  }
  return(res)
}


getCellBinaryAttributes <- function(so) {
  group_names <- colnames(so@meta.data)[sapply(so@meta.data, class) %in% c("character", "factor")]
  res <- c()
  for (i in 1:length(group_names)) {
    tmp <- unique(so@meta.data[, group_names[i]]) # maybe NA/NaN is in
    tmp <- tmp[(tmp %in% c(NA, "NaN", NaN)) == FALSE]
    if (length(tmp) == 2) {
      res <- c(res, group_names[i])
    }
  }
  return(res)
}



find_elements <- function(pattern_vec, table, exclude_pattern_vec = NULL) {
  ##############################################
  # Find elements with pattern_vec in a table #
  ##############################################

  if (is.null(exclude_pattern_vec) == FALSE) {
    exclude_idx <- Reduce(union, lapply(exclude_pattern_vec, FUN = function(pattern) {grep(pattern, table)}))
    if (length(exclude_idx) > 0) {
      table <- table[-exclude_idx]
    }
  }
  
  idx <- Reduce(union, lapply(pattern_vec, FUN = function(pattern) {grep(pattern, table)}))
  return(table[idx])
}


find_umap_tsne_name <- function(reduction_vec) {
  res <- find_elements(pattern_vec = c("umap", "UMAP", "tsne", "tSNE", "TSNE"), reduction_vec)
  if (length(res) == 0) {
    return(NULL)
  } else {
    res2 <- find_elements(pattern="harmony", res)
    if (length(res2) == 0) {
      return(res[1])
    } else {
      return(res2[1])
    }
  }
}



.COSG_cosg <- function (object, groups = "all", assay = "RNA", slot = "data",
    mu = 1, remove_lowly_expressed = TRUE, expressed_pct = 0.1,
    n_genes_user = 100)
{
  version <- get_seurat_version(object)
  if (version %in% c("v5", "V5")) {
    object <- SeuratObject::JoinLayers(object)
    genexcell <- Seurat::GetAssayData(
      object = object[[assay]],
      layer = slot)
  } else {
    genexcell <- Seurat::GetAssayData(
      object = object[[assay]],
      slot = slot)
  }
    
  if (length(groups) > 1) {
    object <- subset(x = object, idents = groups)
    group_info <- Seurat::Idents(object = object)
  }
  else {
    if (groups == "all") {
        group_info <- Seurat::Idents(object = object)
    }
    else {
        stop("Cannot perform marker gene identification on a single cluster. Please reset the groups variable.")
    }
  }
  groups_order = sort(unique(group_info))
  n_cluster = length(groups_order)
  if (n_cluster == 1) {
      stop("Cannot perform marker gene identification on a single cluster.")
  }
  n_cell = ncol(genexcell)
  n_gene = nrow(genexcell)
  gene_name = rownames(genexcell)
  if (n_genes_user > n_gene) {
      n_genes_user = n_gene
  }
  cluster_mat = matrix(0, nrow = n_cluster, ncol = n_cell)
  order_i = 1
  for (group_i in groups_order) {
      idx_i = group_info == group_i
      cluster_mat[order_i, idx_i] = 1
      order_i = order_i + 1
  }
  cluster_mat_sparse = as(cluster_mat, "dgCMatrix")

  genexcell2 <- as(genexcell, "dgCMatrix")

  cosine_sim = proxyC::simil(genexcell2, cluster_mat_sparse,
      method = "cosine", drop0 = TRUE)
  pos_nonzero = cosine_sim != 0
  pos_nonzero = which(as.matrix(pos_nonzero), arr.ind = TRUE)
  genexlambda = cosine_sim * cosine_sim
  e_power2_sum = Matrix::rowSums(genexlambda)
  if (mu == 1) {
      genexlambda[pos_nonzero] = genexlambda[pos_nonzero]/(replicate(ncol(genexlambda),
          e_power2_sum)[as.matrix(pos_nonzero)])
  }
  else {
      genexlambda[pos_nonzero] = genexlambda[pos_nonzero]/(((1 -
          mu) * genexlambda[pos_nonzero] + mu * (replicate(ncol(genexlambda),
          e_power2_sum)[as.matrix(pos_nonzero)])))
  }
  genexlambda = genexlambda * cosine_sim
  rank_stats_names = data.frame(matrix(matrix(), n_genes_user,
      length(groups_order), dimnames = list(seq(1, n_genes_user),
          groups_order)), stringsAsFactors = F)
  rank_stats_scores = data.frame(matrix(matrix(), n_genes_user,
      length(groups_order), dimnames = list(seq(1, n_genes_user),
          groups_order)), stringsAsFactors = F)
  order_i = 1
  for (group_i in groups_order) {
      idx_i = group_info == group_i
      scores = genexlambda[, order_i]
      if (remove_lowly_expressed) {
          n_cells_expressed = tabulate(genexcell2[, idx_i]@i +
              1)
          n_cells_i = sum(idx_i)
          scores[n_cells_expressed < n_cells_i * expressed_pct] = -1
      }
      global_indices = COSG:::select_top_n(scores, n_genes_user)
      rank_stats_names[, order_i] = gene_name[global_indices]
      rank_stats_scores[, order_i] = scores[global_indices]
      order_i = order_i + 1
  }
  colnames(rank_stats_names) <- groups_order
  colnames(rank_stats_scores) <- groups_order
  ranks_stats = list(names = rank_stats_names, scores = rank_stats_scores)
  return(ranks_stats)
}


myFindAllMarkers <- function(so, idents, method = "COSG", n_markers_each_cluster = 200) {
  Seurat::Idents(so) <- idents
  if (method == "COSG") {
    cosg_res <- .COSG_cosg(
      so, 
      groups="all", 
      assay="RNA", 
      slot="data", 
      mu=1, 
      n_genes_user=n_markers_each_cluster)

    final_markers_df <- data.frame()
    for (cluster in colnames(cosg_res$scores)) {
      cosg_cluster_scores_df <- data.frame(
        gene = cosg_res$names[, cluster], 
        cosgScore = round(cosg_res$scores[, cluster], 3), 
        cluster = cluster
      )

      rownames(cosg_cluster_scores_df) <- NULL

      cosg_cluster_scores_df <- cosg_cluster_scores_df %>%
        dplyr::mutate(rank_in_cluster = 1:nrow(cosg_cluster_scores_df))

      final_markers_df <- rbind(final_markers_df, cosg_cluster_scores_df)
    }
    final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
  } else if (method == "Seurat") {
    seurat_markers_df <- Seurat::FindAllMarkers(
      so, 
      only.pos = TRUE, 
      min.pct = 0.25, 
      logfc.threshold = 0.25, 
      test.use = "wilcox")

    final_markers_df <- seurat_markers_df %>% 
      dplyr::select(c("gene", "p_val", "p_val_adj", "cluster"))

    rownames(final_markers_df) <- NULL
    final_markers_df <- cbind(final_markers_df, seurat_markers_df[, c("avg_log2FC", "pct.1", "pct.2")])
    final_markers_df <- final_markers_df %>% 
      dplyr::group_by(cluster) %>% 
      dplyr::mutate(rank_in_cluster = 1:(dplyr::n())) %>%
      slice_head(n=n_markers_each_cluster) %>%
      as.data.frame()

    # final_markers_df <- rbind(final_markers_df, tmp_df)
    final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(final_markers_df$cluster)))
  }

  return(final_markers_df)
}


# getCandidateGroupNames <- function(so) {
#   all_group_names <- getCellGroupNames(so)
#   res <- CANDIDATE_GROUP_NAME[CANDIDATE_GROUP_NAME %in% all_group_names]
#   return(res)
# }


# getOtherGroupNames <- function(so) {
#   res <- setdiff(getCellGroupNames(so), getCandidateGroupNames(so))
#   return(res)
# }


capitalize_first <- function(x) {
  # 将首字母转为大写，其余转为小写
  paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
}


#' plot.stack.bar
#' @description
#'
#' @param 
#' @param 
#' @param 
#'
#'
#' @return 
#' 
#' @examples
#' \dontrun{
#' so <- female_FGC_so
#' x <- "week"
#' group_name <- "Cluster"
#' new_group_name_in_legend <- "Cell type"
#' group_colors <- custom_colors_list$discrete
#' plot.stack.bar(so, x, group_name, new_group_name_in_legend, group_colors)
#' }
plot.stack.bar <- function(
  so, 
  x, 
  group_name, 
  new_group_name_in_legend = NULL, 
  group_colors, 
  y_numeric_type, # "percentage" or "number"
  y_axis_label_name, 
  legend.position, 
  x_axis_angle = 0, 
  x_axis_hjust = 0.5, 
  x_axis_vjust = 1) {
  if (is.null(new_group_name_in_legend)) {
    new_group_name_in_legend <- group_name
  }

  so@meta.data[, x] <- factor(so@meta.data[, x], levels = gtools::mixedsort(unique(so@meta.data[, x])))
  so@meta.data[, group_name] <- factor(so@meta.data[, group_name], levels = gtools::mixedsort(unique(so@meta.data[, group_name])))

  table_x_by_group <- so@meta.data %>%
    dplyr::group_by(!!as.name(x), !!as.name(group_name)) %>%
    dplyr::summarize(count = n()) %>%
    tidyr::spread(!!as.name(group_name), count, fill = 0) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(total_cell_count = rowSums(.[c(2:ncol(.))])) %>%
    dplyr::select(c(x, "total_cell_count", dplyr::everything()))
  
  # table_x_by_group %>% knitr::kable()
  
  temp_labels <- so@meta.data %>%
    group_by(!!as.name(x)) %>%
    tally()
  
  
  p <- table_x_by_group %>%
    dplyr::select(-c('total_cell_count')) %>%
    reshape2::melt(id.vars = x) %>%
    mutate(x = factor(.[[x]], levels = levels(so@meta.data[, x]))) %>%
    ggplot(aes(!!as.name(x), value)) +
    geom_bar(aes(fill = variable), position = 'fill', stat = 'identity', show.legend = TRUE) +
    geom_text(
      data = temp_labels,
      aes(
        x = !!as.name(x),
        y = Inf,
        label = paste0('n = ', format(n, big.mark = ',', trim = TRUE)),
        vjust = -1
      ),
      color = 'black', size = 2.8
    ) +
    scale_fill_manual(name = new_group_name_in_legend, values = group_colors) +
    coord_cartesian(clip = 'off') +
    theme_bw() +
    theme(
      legend.position = legend.position, 
      legend.title = element_blank(), 
      plot.title = element_text(hjust = 0.5),
      text = element_text(size = 16),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = x_axis_angle, hjust = x_axis_hjust, vjust = x_axis_vjust),
      plot.margin = margin(t = 1, r = 1, b = 1, l = 1, unit = 'cm')
    )
  
  if (y_numeric_type == "percentage") {
    p <- p + scale_y_continuous(
      name = y_axis_label_name,
      labels = scales::percent_format(), 
      expand = c(0.01,0)
    )
  } else if (y_numeric_type == "number") {
    p <- p + scale_y_continuous(
      name = y_axis_label_name,
      labels = scales::comma, 
      expand = c(0.01,0)
    )
  }

  return(p)
}


myCellDimPlot <- function(
  so, 
  group, 
  reduction, 
  group_colors = NULL, 
  legend_position = "right", 
  legend_text_size = 10, 
  first_idx = 1, 
  wrap_key = NULL, 
  wrap_nrow = NULL, 
  wrap_ncol = NULL
) {

  ###################################################################################
  # 为某一个group的所有value（例如celltype中的各个具体细胞类型）分配一个index，以供绘图用 #
  ###################################################################################
  {
    Seurat::Idents(so) <- group
    group_values <- so@meta.data[, group] %>% unique() %>% gtools::mixedsort()
    so@meta.data[, group] <- factor(so@meta.data[, group], levels = group_values)

    if (first_idx == 0) {
      group_idx <- seq(first_idx, length(group_values)-1)
    } else if (first_idx == 1) {
      group_idx <- seq(1, length(group_values))
    }
    
    txt_rename <- paste0("'", group_values, "'", " = ", "'", group_idx, "'") %>% paste0(collapse=", ")
    r_cmd <- glue::glue("so <- Seurat::RenameIdents(object=so, {txt_rename}); so@meta.data[, '{group}_idx'] <- Seurat::Idents(so)")
    eval(parse(text = r_cmd))
  }

  cluster_ident <- glue::glue("{group}_idx")

  if (ncol(so) < 500) {
    point_size <- 2
  } else if (ncol(so) >=500 && ncol(so) < 2000) {
    point_size <- 1
  } else if (ncol(so) >= 2000 && ncol(so) < 10000) {
    point_size <- 0.5
  } else {
    point_size <- 0.1
  }
  
  ## colors
  # group_colors <- custom_colors_list$discrete[1:length(group_values)]
  # names(group_colors) <- group_values
  group_colors <- SCP::palette_scp(group_values, palette = "Paired", type = "discrete")
  # if unknown, grey
  group_colors[match("Unknown", group_values)] <- "grey"
  group_colors[match("unknown", group_values)] <- "grey"

  idx_colors <- group_colors
  names(idx_colors) <- group_idx

  if (grepl("tsne", reduction) || grepl("tSNE", reduction)) {
    xlabel <- "tSNE_1"
    ylabel <- "tSNE_2"
  } else if (grepl("umap", reduction) || grepl("UMAP", reduction)) {
    xlabel <- "UMAP_1"
    ylabel <- "UMAP_2"
  } else if (grepl("pca", reduction) || grepl("PCA", reduction)) {
    xlabel <- "PCA_1"
    ylabel <- "PCA_2"
  } else {
    xlabel <- "Dim_1"
    ylabel <- "Dim_2"
  }

  embedding_centers_cluster <- tibble(
    dim_1 = so@reductions[[reduction]]@cell.embeddings[, 1],
    dim_2 = so@reductions[[reduction]]@cell.embeddings[, 2],
    cluster = so@meta.data[, cluster_ident]
  ) %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarize(x = median(dim_1), y = median(dim_2))

  dim1 <- colnames(so@reductions[[reduction]]@cell.embeddings)[1]
  dim2 <- colnames(so@reductions[[reduction]]@cell.embeddings)[2]

  # Custom key glyph
  draw_key_cust <- function(data, params, size) {
    data_text <- data
    data_text$label <- names(idx_colors)[match(data$colour, idx_colors)]
    
    # data_text[c("fill")] <- NULL
    data_text$colour <- "white"
    data_text$alpha <- 1
    data_text$size <- 4
    
    grid::grobTree(
      draw_key_point(data, list()),
      draw_key_text(data_text, list())
    )
  }

  plotData <- dplyr::bind_cols(so@meta.data, as.data.frame(so@reductions[[reduction]]@cell.embeddings))
  p <- plotData %>%
    ggplot(aes(!!sym(dim1), !!sym(dim2), colour = !!sym(cluster_ident))) +
    geom_point(size = point_size, key_glyph = draw_key_cust) +
    geom_label(
      data = embedding_centers_cluster,
      mapping = aes(x, y, label = cluster),
      size = 4.5,
      fill = 'white',
      color = 'black',
      fontface = 'bold',
      alpha = 0.2,
      linewidth = 0,
      show.legend = FALSE
    ) +
    theme_bw() +
    scale_color_manual(
      name = NULL, values = idx_colors, 
      labels = group_values, 
      guide = guide_legend(override.aes = list(size = 6))
    ) +
    labs(x = xlabel, y = ylabel) + 
    ggtitle(glue::glue("{format(ncol(so), big.mark = ',', trim = TRUE)} cells")) + 
    theme(
      text = element_text(family = "Arial", size = 14), 
      legend.position = legend_position, 
      legend.text = element_text(size = legend_text_size), 
      plot.title = element_text(hjust = 0.5), 
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank())

  if (is.null(wrap_key) == FALSE) {
    p <- p + facet_wrap(wrap_key, nrow = wrap_nrow, ncol = wrap_ncol)
  }
  return(p)
}


myFeaturePlot <- function(
  so, 
  gene, 
  reduction, 
  wrap_key = NULL, 
  layer = "data", 
  legend_position = "right") {

  if (grepl("tsne", reduction) || grepl("tSNE", reduction)) {
    xlabel <- "tSNE_1"
    ylabel <- "tSNE_2"
  } else if (grepl("umap", reduction) || grepl("UMAP", reduction)) {
    xlabel <- "UMAP_1"
    ylabel <- "UMAP_2"
  } else if (grepl("pca", reduction) || grepl("PCA", reduction)) {
    xlabel <- "PCA_1"
    ylabel <- "PCA_2"
  } else {
    xlabel <- "Dim_1"
    ylabel <- "Dim_2"
  }

  if (ncol(so) < 500) {
    point_size <- 2
  } else if (ncol(so) >=500 && ncol(so) < 2000) {
    point_size <- 1
  } else if (ncol(so) >= 2000 && ncol(so) < 10000) {
    point_size <- 0.8
  } else {
    point_size <- 0.3
  }

  embedding_df <- as.data.frame(so@reductions[[reduction]]@cell.embeddings)
  gene_df <- as.data.frame(FetchData(object = so, vars = gene, layer = layer))

  plotData <- dplyr::bind_cols(so@meta.data, 
    embedding_df, 
    gene_df)

  p <- plotData %>%
    ggplot(aes(x = !!sym(colnames(embedding_df)[1]), y = !!sym(colnames(embedding_df)[2]), color = !!sym(gene))) +
    geom_point(size = point_size) +
    theme_bw() +
    viridis::scale_color_viridis(
      name = gene, 
      # limits = c(0,1), 
      oob = scales::squish,
      guide = guide_colorbar(frame.colour = 'black', ticks.colour = 'black')
    ) +
    labs(x = xlabel, y = ylabel) + 
    theme(legend.position = legend_position, text = element_text(family = "Arial")) +
    coord_fixed() +
    annotate(
      geom = 'text', x = Inf, y = -Inf,
      label = paste0('n = ', format(nrow(so@meta.data), big.mark = ',', trim = TRUE)),
      vjust = -1.5, hjust = 1.25, color = 'black', size = 2.5
    )

  if (!is.null(wrap_key)) {
    p <- p + 
    theme(
      strip.text.x = element_text(
        size = 12, color = "black", face = "bold"), 
      strip.text.y = element_text(
        size = 12, color = "black", face = "bold"), 
      strip.background.x = element_rect(
       color="black", fill="white", linewidth=1.5, linetype="solid"),
      strip.background.y = element_rect(
       color="black", fill="white", linewidth=1.5, linetype="solid")
    ) + 
    facet_wrap(wrap_key, ncol = 3)
  }
  return(p)
}


myGOenrichment <- function(
  final_markers_df, 
  species = "human", 
  pAdjustMethod = "BH"
) {
  if (species == "human") {
    OrgDb <- "org.Hs.eg.db"
  } else if (species == "mouse") {
    OrgDb <- "org.Mm.eg.db"
  }

  go_enrichment_result_list <- list()
  # go_enrichment_dotplot_list <- list()
  for (cl in unique(final_markers_df$cluster)) {
    print(cl)
    tmp_list <- list()
    for (ont in c("BP", "MF", "CC")) {
      enrich.go <- clusterProfiler::enrichGO(
        gene = final_markers_df %>% dplyr::filter(cluster == cl) %>% pull(gene), 
        OrgDb = OrgDb, 
        keyType = "SYMBOL", 
        ont = ont, 
        pAdjustMethod = pAdjustMethod, 
        pvalueCutoff = 1, 
        qvalueCutoff = 1
      )
      tmp_res_df <- enrich.go@result
      tmp_res_df <- tmp_res_df %>% dplyr::mutate(ONTOLOGY = ont)
      rownames(tmp_res_df) <- 1:nrow(tmp_res_df)
      tmp_list[[ont]] <- tmp_res_df
    }
    
    go_enrichment_result_list[[cl]] <- dplyr::bind_rows(tmp_list) %>% dplyr::mutate(group = cl)

  }

  go_enrichment_result <- dplyr::bind_rows(go_enrichment_result_list)

  return(go_enrichment_result)
}


# 定义GO富集分析函数（对于每一个cluster）
run_go_enrichment_per_cluster <- function(one_cluster_markerData, progress_file, species) {
  
  

  print(progress_file)

  if (species == "human") {
    # library(org.Hs.eg.db)
    OrgDb <- "org.Hs.eg.db"
  } else if (species == "mouse") {
    # library(org.Mm.eg.db)
    OrgDb <- "org.Mm.eg.db"
  }
  
  l <- list()
  for (ont in c("BP", "MF", "CC")) {
    enrich.go <- clusterProfiler::enrichGO(
      gene = one_cluster_markerData %>% pull(gene), 
      OrgDb = OrgDb, 
      keyType = "SYMBOL", 
      ont = ont, 
      pAdjustMethod = "BH", 
      pvalueCutoff = 1, 
      qvalueCutoff = 1
    )
    tmp_res_df <- enrich.go@result
    tmp_res_df <- tmp_res_df %>% dplyr::mutate(ONTOLOGY = ont)
    rownames(tmp_res_df) <- 1:nrow(tmp_res_df)
    l[[ont]] <- tmp_res_df
    rm(tmp_res_df)
  }

  # 借助临时文件读取并行分析进度
  # 子进程独立打开文件并写入
  con <- file(progress_file, open = "a")
  writeLines("ok", con)
  flush(con)  # 确保缓冲区内容写入磁盘
  close(con)

  res <- dplyr::bind_rows(l)
  return(res)
}

# 定义主函数（并行分析）
run_go_analysis_parallel <- function(all_cluster_markerData_list, progress_file, species) {
  total_tasks <- length(all_cluster_markerData_list)

  # 清空文件内容（如果存在）
  if (file.exists(progress_file)) {
    unlink(progress_file)
  }
  
  results <- mclapply(seq_along(all_cluster_markerData_list), function(i) {
    run_go_enrichment_per_cluster(all_cluster_markerData_list[i], progress_file, species = species)
  }, mc.cores = detectCores() - 1, mc.preschedule = FALSE)
  
  return(results)

}


myKEGGenrichment <- function(
  final_markers_df, 
  species = "human", 
  pAdjustMethod = "BH"
) {
  if (species == "human") {
    OrgDb <- "org.Hs.eg.db"
    organism <- "hsa"
  } else if (species == "mouse") {
    OrgDb <- "org.Mm.eg.db"
    organism <- "mmu"
  }

  kegg_enrichment_result_list <- list()
  for (cl in unique(final_markers_df$cluster)) {
    # print(cl)
    entrezid <- clusterProfiler::bitr(final_markers_df %>% dplyr::filter(cluster == cl) %>% pull(gene), 
      fromType="SYMBOL", 
      toType="ENTREZID", 
      OrgDb=OrgDb)
    enrich.kegg <- clusterProfiler::enrichKEGG(
      gene = entrezid$ENTREZID, 
      organism = organism, 
      pAdjustMethod = pAdjustMethod, 
      pvalueCutoff = 1, 
      qvalueCutoff = 1)
    # enrich.kegg@result[, "p.adjust"] <- -log10(enrich.kegg@result[, "p.adjust"])
    kegg_enrichment_result_list[[cl]] <- enrich.kegg@result %>% dplyr::mutate(group = cl)
  }

  kegg_enrichment_result <- do.call(rbind, kegg_enrichment_result_list)
  return(kegg_enrichment_result)
}


modify_column_name <- function(df, old_name, new_name) {
  new_name <- as.character(new_name)
  colnames(df)[match(old_name, colnames(df))] <- new_name
  return(df)
}


my_permutation_test <- function (sc_utils_obj, cluster_identity = NA, sample_1 = NA,
    sample_2 = NA, sample_identity = "orig.ident", n_permutations = 1000)
{
    meta_data <- data.table::copy(sc_utils_obj@meta_data)
    meta_data <- meta_data[get(sample_identity) %in% c(sample_1,
        sample_2), c(..sample_identity, ..cluster_identity)]
    data.table::setnames(meta_data, old = c(sample_identity, cluster_identity),
        new = c("samples", "clusters"))
    meta_data[, `:=`(clusters, as.character(clusters))]
    cluster_cases <- unique(meta_data[["clusters"]])
    obs_diff <- meta_data[, .(count = .N), by = .(samples, clusters)]
    obs_diff <- obs_diff[data.table::CJ(samples = samples, clusters = cluster_cases,
        unique = TRUE), on = .(samples, clusters)][is.na(count),
        `:=`(count, 0)][]
    obs_diff[, `:=`(fraction, count/sum(count)), by = samples]
    obs_diff <- data.table::dcast(obs_diff, clusters ~ samples, value.var = "fraction")
    obs_diff[, `:=`(obs_log2FD, log2(get(sample_2)) - log2(get(sample_1)))]
    perm_results <- matrix(NA, nrow(obs_diff), n_permutations)
    rownames(perm_results) <- sort(cluster_cases)
    for (i in seq_len(n_permutations)) {
        permuted <- data.table::copy(meta_data)
        permuted[["samples"]] <- sample(permuted[["samples"]])
        permuted <- permuted[, .(count = .N), by = .(samples,
            clusters)]
        permuted <- permuted[CJ(samples = samples, clusters = cluster_cases,
            unique = TRUE), on = .(samples, clusters)][is.na(count),
            `:=`(count, 0)][]
        permuted[, `:=`(fraction, count/sum(count)), by = samples]
        permuted <- data.table::dcast(permuted, clusters ~ samples, value.var = "fraction")
        permuted[, `:=`(perm_log2FD, log2(get(sample_2)) - log2(get(sample_1)))]
        perm_results[, i] <- permuted[["perm_log2FD"]]
    }

    tmp <- apply(perm_results, 2, function(x) obs_diff[["obs_log2FD"]] <= x)
    if (is.null(nrow(tmp))) {
      tmp <- matrix(, nrow=1)
    }

    increased <- rowSums(tmp)
    increased <- (increased + 1)/(n_permutations + 1)
    decreased <- rowSums(tmp)
    decreased <- (decreased + 1)/(n_permutations + 1)
    obs_diff[, `:=`(pval, ifelse(obs_log2FD > 0, increased[.I],
        decreased[.I]))]
    obs_diff[, `:=`(FDR, p.adjust(pval, "fdr"))]
    boot_results <- matrix(NA, nrow(obs_diff), n_permutations)
    rownames(boot_results) <- sort(cluster_cases)
    for (i in seq_len(n_permutations)) {
        booted <- copy(meta_data)
        booted[, `:=`(clusters, sample(clusters, replace = TRUE)),
            by = samples]
        booted <- booted[, .(count = .N), by = .(samples, clusters)]
        booted <- booted[CJ(samples = samples, clusters = cluster_cases,
            unique = TRUE), on = .(samples, clusters)][is.na(count),
            `:=`(count, 0)][]
        booted[, `:=`(fraction, count/sum(count)), by = samples]
        booted <- data.table::dcast(booted, clusters ~ samples, value.var = "fraction")
        booted[, `:=`(boot_log2FD, log2(get(sample_2)) - log2(get(sample_1)))]
        boot_results[, i] <- booted[["boot_log2FD"]]
    }
    boot_results[!is.finite(boot_results)] <- NA
    boot_mean <- rowMeans(boot_results, na.rm = TRUE)
    boot_ci <- t(apply(boot_results, 1, function(x) quantile(x,
        probs = c(0.025, 0.975), na.rm = TRUE)))
    boot_ci <- as.data.table(boot_ci)
    data.table::setnames(boot_ci, old = c(1, 2), new = c("boot_CI_2.5", "boot_CI_97.5"))
    obs_diff[, `:=`(boot_mean_log2FD, boot_mean)]
    obs_diff <- cbind(obs_diff, boot_ci)
    sc_utils_obj@results$permutation <- obs_diff
    return(sc_utils_obj)
}


# Creates a data list column filter for a table with the given ID
dataListFilter <- function(tableId, style = "width: 100%; height: 28px;") {
  function(values, name) {
    dataListId <- sprintf("%s-%s-list", tableId, name)
    tagList(
      tags$input(
        type = "text",
        list = dataListId,
        oninput = sprintf("Reactable.setFilter('%s', '%s', event.target.value || undefined)", tableId, name),
        "aria-label" = sprintf("Filter %s", name),
        style = style
      ),
      tags$datalist(
        id = dataListId,
        lapply(unique(values), function(value) tags$option(value = value))
      )
    )
  }
}


get_binary_attributes <- function(so) {
  if (any(apply(so@meta.data, 2, FUN=function(l){length(unique(l))}) == 2)) {
    binary_attributes <- names(which(apply(so@meta.data, 2, FUN=function(l){length(unique(l))}) == 2))
  } else {
    binary_attributes <- NULL
  }
  return(binary_attributes)
}

get_time_attributes <- function(so, pattern_vec) {
  # time_attributes <- colnames(so@meta.data)[(colnames(so@meta.data) %in% pattern_vec)]
  time_attributes <- find_elements(pattern_vec, table = colnames(so@meta.data))
  return(time_attributes)
}


get_candidate_attributes <- function(so, pattern_vec) {
  attribute_vec <- getCellGroupNames(so)
  # attribute_vec <- union(attribute_vec, intersect(colnames(so@meta.data), pattern_vec))
  attribute_vec <- union(attribute_vec, find_elements(pattern_vec, table = colnames(so@meta.data)))
  return(attribute_vec)
}


get_attributes_picker_content <- function(so, pattern_vec, exclude_vec = NULL) {
  attribute_vec <- get_candidate_attributes(so, pattern_vec)
  important_attributes <- setdiff(attribute_vec[Reduce(union, lapply(pattern_vec, function(x) {which(grepl(x, attribute_vec))}))], exclude_vec) %>% gtools::mixedsort()
  other_attributes <- setdiff(attribute_vec, c(important_attributes, exclude_vec)) %>% gtools::mixedsort()
  if (length(important_attributes) == 1) {important_attributes <- c(important_attributes, "")}
  if (length(other_attributes) == 1) {other_attributes <- c(other_attributes, "")}
  picker_attributes <- list(
    "Important Attributes" = important_attributes, 
    "Other Attributes" = other_attributes
  )
  return(picker_attributes)
}


## main function
StackedVlnPlot <- function(obj, features, cols, pt.size = 0, plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"), ...) {
  ## remove the x-axis text and tick
  ## plot.margin to adjust the white space between each plot.
  ## ... pass any arguments to VlnPlot in Seurat
  modify_vlnplot <- function(obj, feature, pt.size = 0, plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm"), test_sign = NA, label  = "p.signif", ...) {
    p <- Seurat::VlnPlot(obj, features = feature, cols = cols, pt.size = pt.size, ... )  + 
      xlab("") + ylab(feature) + ggtitle("") + 
      theme(legend.position = "none",
            text = element_text(family = "Arial", size = 14), 
            plot.title= element_blank(),
            axis.title.x = element_blank(),
            axis.text.x = element_blank(), 
            axis.ticks.x = element_blank(), 
            axis.title.y = element_text(size = rel(1), angle = 0), 
            axis.text.y = element_text(size = rel(1)), 
            plot.margin = plot.margin)
    return(p)
  }

  ## extract the max value of the y axis
  extract_max <- function(p){
    ymax <- max(ggplot_build(p)$layout$panel_scales_y[[1]]$range$range)
    return(ceiling(ymax))
  }
  
  plot_list <- purrr::map(features, function(x) modify_vlnplot(obj = obj,feature = x, ...))
  
  # Add back x-axis title to bottom plot. patchwork is going to support this?
  plot_list[[length(plot_list)]]<- plot_list[[length(plot_list)]] +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
      axis.ticks.x = element_line(), 
      plot.margin = plot.margin
    )
  
  # change the y-axis tick to only max value 
  ymaxs <- purrr::map_dbl(plot_list, extract_max)
  plot_list <- purrr::map2(plot_list, ymaxs, function(x,y) x + 
                            scale_y_continuous(breaks = c(y)) + 
                            expand_limits(y = y))

  p <- patchwork::wrap_plots(plotlist = plot_list, ncol = 1)
  return(p)
}



#' 自动识别数据框中细胞条形码所在的列或行名
#'
#' @param df 数据框（data.frame）
#' @param min_atcg_len 连续 ATCG 字符的最小长度，默认 10（单细胞 barcode 通常为 16~20）
#' @param threshold 匹配比例阈值，默认 0.5（超过该比例的值符合模式才认为有效）
#' @return 
#'   - 如果某列符合条件，返回该列名（character）；
#'   - 如果行名符合条件，返回字符串 "row name"；
#'   - 否则返回 NA_character_。
#' @export
find_barcode_column <- function(df, min_atcg_len = 6, threshold = 0.3) {
  # 正则：字符串中包含至少 min_atcg_len 个连续 ATCG，可选连字符和数字后缀
  pattern <- sprintf("[ATCG]{%d,}(-\\d+)?", min_atcg_len)
  
  # 辅助函数：计算字符向量的匹配比例
  match_ratio <- function(x) {
    x <- as.character(x)
    x <- x[!is.na(x)]
    if (length(x) == 0) return(0)
    mean(grepl(pattern, x, ignore.case = FALSE))
  }
  
  # 1. 检查每一列
  col_scores <- sapply(df, match_ratio)
  valid_cols <- col_scores >= threshold
  if (any(valid_cols)) {
    return(names(col_scores)[which.max(col_scores)])
  }
  
  # 2. 如果没有列匹配，检查行名
  row_names <- rownames(df)
  if (length(row_names) > 0) {
    row_score <- match_ratio(row_names)
    if (row_score >= threshold) {
      return("row name")
    }
  }
  
  # 3. 均未找到
  warning("未找到符合 barcode 模式的列或行名，请降低 min_atcg_len 或 threshold。")
  return(NA_character_)
}



sample_from_seuratobj <- function(
  so, 
  group.by, 
  prop = 0.2
) {
  df <- so@meta.data; df$cell <- rownames(df)
  tmp <- df %>% dplyr::group_by(!!sym(group.by)) %>% slice_sample(prop = prop) %>% as.data.frame()
  so2 <- so[, tmp$cell]
  return(so2)
}





############### Backend Process ##############
kill_process_tree <- function(pids) {
  # Recursive retrieval of all child process PIDs (excluding themselves)
  # get_child_pids <- function(pid) {
  #   tryCatch({
  #     ph <- ps::ps_handle(pid = pid)
  #     children <- ps::ps_children(ph)
  #     child_pids <- sapply(children, function(p) p$pid)
  #     # Recursive Obtaining Subprocesses
  #     all <- child_pids
  #     for (cp in child_pids) {
  #       all <- c(all, get_child_pids(cp))
  #     }
  #     return(unique(all))
  #   }, error = function(e) return(integer(0)))
  # }

  # Killing from the deepest layer (to avoid the father process dying first causing the child process to become an orphan)
  for (p in rev(pids)) {
    tryCatch({
      ps::ps_kill(ps::ps_handle(pid = p))
    }, error = function(e) {print(e)})
  }

}



delete_nonexistent_process <- function(pids) {
  # Delete nonexistent process
  if (length(pids) > 0) {
    removed_pids <- c()
    for (p in pids) {
      ph <- try(ps::ps_handle(pid = p))
      if (class(ph) == "try-error") {
        removed_pids <- c(removed_pids, p)
        next
      }

      if (ps::ps_is_running(ph) == FALSE) {
        removed_pids <- c(removed_pids, p)
        next
      }
    }
    diff <- setdiff(pids, removed_pids)
    if (length(diff) > 0) {
      pids <- diff
    } else {
      pids <- NULL
    }
  }
  return(pids)
}



# 递归获取进程树中所有 PID（包括主进程和所有后代）
get_all_pids_in_tree <- function(pids) {
  if (length(pids) == 0) return(NULL)
  pids <- delete_nonexistent_process(pids)
  if (length(pids) == 0) return(NULL)
  
  all_pids <- pids  # 确保传入的 PID 始终被包含
  for (pid in pids) {
    ph <- tryCatch(ps::ps_handle(pid = pid), error = function(e) NULL)
    if (is.null(ph)) next
    children <- tryCatch(ps::ps_children(ph, recursive = TRUE), error = function(e) list())
    for (child in children) {
      child_pid <- tryCatch(ps::ps_pid(child), error = function(e) NULL)
      if (!is.null(child_pid)) all_pids <- c(all_pids, child_pid)
    }
  }
  return(unique(all_pids))
}


# 检查进程树中是否还有任何进程存活
is_process_tree_alive <- function(pids) {
  # pids <- tryCatch(get_all_pids_in_tree(pid), error = function(e) integer(0))
  if (length(pids) == 0) return(FALSE)
  for (p in pids) {
    alive <- tryCatch(ps::ps_is_running(ps::ps_handle(pid = p)), error = function(e) FALSE)
    if (alive) return(TRUE)
  }
  return(FALSE)
}

# 获取进程树的总 CPU 时间和累加 RSS（跳过已结束的进程）
get_tree_resources <- function(pids) {
  # pids <- tryCatch(get_all_pids_in_tree(pid), error = function(e) integer(0))
  total_cpu <- 0
  total_mem <- 0
  for (p in pids) {
    tryCatch({
      ph <- ps::ps_handle(pid = p)
      cpu <- ps::ps_cpu_times(ph)
      total_cpu <- total_cpu + sum(cpu[c("user", "system")], na.rm = TRUE)
      mem <- ps::ps_memory_info(ph)
      total_mem <- total_mem + mem["rss"]
    }, error = function(e) {print(e); print(p)})
  }
  return(list(cpu = total_cpu, mem = total_mem))
}





my_perform_gam_analysis <- function (df_melt, x_variable, features, fate_names)
{
  library(mgcv)
  predictions <- data.frame()
  for (gene in features) {
    for (fate in fate_names) {
      subset_df <- df_melt[df_melt$Gene == gene & df_melt$cell_fate == fate, ]

      if (x_variable == "Pseudotime") {
        model <- mgcv::gam(Expression ~ s(Pseudotime), data = subset_df)
        pseudo_seq <- seq(min(subset_df$Pseudotime), max(subset_df$Pseudotime), length.out = 200)
        grid_df <- data.frame(
          Pseudotime = pseudo_seq, 
          Gene = gene,
          cell_fate = fate, 
          Expression = NA)
        grid_df$Predicted <- stats::predict(model, newdata = grid_df)
        predictions <- rbind(predictions, grid_df)
      } else {
        formula_str <- as.formula(glue::glue("Expression ~ s({x_variable})"))
        model <- mgcv::gam(formula_str, data = subset_df)
        x_seq <- seq(min(subset_df[, x_variable]), max(subset_df[, x_variable]), length.out = 200)
        grid_df <- data.frame(
          x = x_seq, 
          Gene = gene,
          cell_fate = fate, 
          Expression = NA)
        colnames(grid_df)[1] <- x_variable
        grid_df$Predicted <- stats::predict(model, newdata = grid_df)
        predictions <- rbind(predictions, grid_df)
      }
      
    }
  }
  predictions$Gene <- factor(predictions$Gene, levels = unique(predictions$Gene))
  return(predictions)
}




SCP_CellDimPlot_2 <- function (srt, group.by, reduction = NULL, dims = c(1, 2), split.by = NULL,
    cells = NULL, show_na = FALSE, show_stat = ifelse(identical(theme_use,
        "theme_blank"), FALSE, TRUE), pt.size = NULL, pt.alpha = 1,
    palette = "Paired", palcolor = NULL, bg_color = "grey80",
    label = FALSE, label.size = 4, label.fg = "white", label.bg = "black",
    label.bg.r = 0.1, label_insitu = FALSE, label_repel = FALSE,
    label_repulsion = 20, label_point_size = 1, label_point_color = "black",
    label_segment_color = "black", cells.highlight = NULL, cols.highlight = "black",
    sizes.highlight = 1, alpha.highlight = 1, stroke.highlight = 0.5,
    add_density = FALSE, density_color = "grey80", density_filled = FALSE,
    density_filled_palette = "Greys", density_filled_palcolor = NULL,
    add_mark = FALSE, mark_type = c("hull", "ellipse", "rect",
        "circle"), mark_expand = unit(3, "mm"), mark_alpha = 0.1,
    mark_linetype = 1, lineages = NULL, lineages_trim = c(0.01,
        0.99), lineages_span = 0.75, lineages_palette = "Dark2",
    lineages_palcolor = NULL, lineages_arrow = arrow(length = unit(0.1,
        "inches")), lineages_linewidth = 1, lineages_line_bg = "white",
    lineages_line_bg_stroke = 0.5, lineages_whiskers = FALSE,
    lineages_whiskers_linewidth = 0.5, lineages_whiskers_alpha = 0.5,
    stat.by = NULL, stat_type = "percent", stat_plot_type = "pie",
    stat_plot_position = c("stack", "dodge"), stat_plot_size = 0.15,
    stat_plot_palette = "Set1", stat_palcolor = NULL, stat_plot_alpha = 1,
    stat_plot_label = FALSE, stat_plot_label_size = 3, graph = NULL,
    edge_size = c(0.05, 0.5), edge_alpha = 0.1, edge_color = "grey40",
    paga = NULL, paga_type = "connectivities", paga_node_size = 4,
    paga_edge_threshold = 0.01, paga_edge_size = c(0.2, 1), paga_edge_color = "grey40",
    paga_edge_alpha = 0.5, paga_transition_threshold = 0.01,
    paga_transition_size = c(0.2, 1), paga_transition_color = "black",
    paga_transition_alpha = 1, paga_show_transition = FALSE,
    velocity = NULL, velocity_plot_type = "raw", velocity_n_neighbors = ceiling(ncol(srt@assays[[1]])/50),
    velocity_density = 1, velocity_smooth = 0.5, velocity_scale = 1,
    velocity_min_mass = 1, velocity_cutoff_perc = 5, velocity_arrow_color = "black",
    velocity_arrow_angle = 20, streamline_L = 5, streamline_minL = 1,
    streamline_res = 1, streamline_n = 15, streamline_width = c(0,
        0.8), streamline_alpha = 1, streamline_color = NULL,
    streamline_palette = "RdYlBu", streamline_palcolor = NULL,
    streamline_bg_color = "white", streamline_bg_stroke = 0.5,
    hex = FALSE, hex.linewidth = 0.5, hex.count = TRUE, hex.bins = 50,
    hex.binwidth = NULL, raster = NULL, raster.dpi = c(512, 512),
    aspect.ratio = 1, title = NULL, subtitle = NULL, xlab = NULL,
    ylab = NULL, legend.position = "right", legend.direction = "vertical",
    theme_use = SCP::theme_scp, theme_args = list(), combine = TRUE,
    nrow = NULL, ncol = NULL, byrow = TRUE, force = FALSE, seed = 11)
{
    set.seed(seed)
    mark_type <- match.arg(mark_type)
    if (is.null(split.by)) {
        split.by <- "All.groups"
        srt@meta.data[[split.by]] <- factor("")
    }
    for (i in unique(c(group.by, split.by))) {
        if (!i %in% colnames(srt@meta.data)) {
            stop(paste0(i, " is not in the meta.data of srt object."))
        }
        if (!is.factor(srt@meta.data[[i]])) {
            srt@meta.data[[i]] <- factor(srt@meta.data[[i]],
                levels = unique(srt@meta.data[[i]]))
        }
        if (isTRUE(show_na) && any(is.na(srt@meta.data[[i]]))) {
            raw_levels <- unique(c(levels(srt@meta.data[[i]]),
                "NA"))
            srt@meta.data[[i]] <- as.character(srt@meta.data[[i]])
            srt@meta.data[[i]][is.na(srt@meta.data[[i]])] <- "NA"
            srt@meta.data[[i]] <- factor(srt@meta.data[[i]],
                levels = raw_levels)
        }
    }
    for (l in lineages) {
        if (!l %in% colnames(srt@meta.data)) {
            stop(paste0(l, " is not in the meta.data of srt object."))
        }
    }
    if (!is.null(graph) && !graph %in% names(srt@graphs)) {
        stop("Graph ", graph, " is not exist in the srt object.")
    }
    if (!is.null(graph)) {
        graph <- srt@graphs[[graph]]
    }
    if (is.null(reduction)) {
        reduction <- SCP::DefaultReduction(srt)
    } else {
        reduction <- SCP::DefaultReduction(srt, pattern = reduction)
    }
    if (!reduction %in% names(srt@reductions)) {
        stop(paste0(reduction, " is not in the srt reduction names."))
    }
    if (!is.null(cells.highlight) && !isTRUE(cells.highlight)) {
        if (!any(cells.highlight %in% colnames(srt@assays[[1]]))) {
            stop("No cells in 'cells.highlight' found in srt.")
        }
        if (!all(cells.highlight %in% colnames(srt@assays[[1]]))) {
            warning("Some cells in 'cells.highlight' not found in srt.",
                immediate. = TRUE)
        }
        cells.highlight <- intersect(cells.highlight, colnames(srt@assays[[1]]))
    }
    dat_meta <- srt@meta.data[, unique(c(group.by, split.by)),
        drop = FALSE]
    nlev <- sapply(dat_meta, nlevels)
    nlev <- nlev[nlev > 100]
    if (length(nlev) > 0 && !isTRUE(force)) {
        warning(paste(names(nlev), sep = ","), " have more than 100 levels.",
            immediate. = TRUE)
        answer <- askYesNo("Are you sure to continue?", default = FALSE)
        if (!isTRUE(answer)) {
            return(invisible(NULL))
        }
    }
    reduction_key <- srt@reductions[[reduction]]@key
    dat_dim <- srt@reductions[[reduction]]@cell.embeddings
    colnames(dat_dim) <- paste0(reduction_key, seq_len(ncol(dat_dim)))
    rownames(dat_dim) <- rownames(dat_dim) %||% colnames(srt@assays[[1]])
    dat_use <- cbind(dat_dim, dat_meta[row.names(dat_dim), ,
        drop = FALSE])
    if (!is.null(cells)) {
        dat_use <- dat_use[intersect(rownames(dat_use), cells),
            , drop = FALSE]
    }
    if (is.null(pt.size)) {
        pt.size <- min(3000/nrow(dat_use), 0.5)
    }
    raster <- raster %||% (nrow(dat_use) > 1e+05)
    if (isTRUE(raster)) {
        check_R("exaexa/scattermore")
    }
    if (!is.null(x = raster.dpi)) {
        if (!is.numeric(x = raster.dpi) || length(x = raster.dpi) !=
            2) {
            stop("'raster.dpi' must be a two-length numeric vector")
        }
    }
    if (!is.null(stat.by)) {
        subplots <- CellStatPlot(srt, cells = cells, stat.by = stat.by,
            group.by = group.by, split.by = split.by, stat_type = stat_type,
            plot_type = stat_plot_type, position = stat_plot_position,
            palette = stat_plot_palette, palcolor = stat_palcolor,
            alpha = stat_plot_alpha, label = stat_plot_label,
            label.size = stat_plot_label_size, legend.position = "bottom",
            legend.direction = legend.direction, theme_use = theme_use,
            theme_args = theme_args, individual = TRUE, combine = FALSE)
    }
    if (!is.null(lineages)) {
        lineages_layers <- SCP::LineagePlot(srt, cells = cells, lineages = lineages,
            reduction = reduction, dims = dims, trim = lineages_trim,
            span = lineages_span, palette = lineages_palette,
            palcolor = lineages_palcolor, lineages_arrow = lineages_arrow,
            linewidth = lineages_linewidth, line_bg = lineages_line_bg,
            line_bg_stroke = lineages_line_bg_stroke, whiskers = lineages_whiskers,
            whiskers_linewidth = lineages_whiskers_linewidth,
            whiskers_alpha = lineages_whiskers_alpha, aspect.ratio = aspect.ratio,
            title = title, subtitle = subtitle, xlab = xlab,
            ylab = ylab, legend.position = "bottom", legend.direction = legend.direction,
            theme_use = theme_use, theme_args = theme_args, return_layer = TRUE)
        lineages_layers <- lineages_layers[!names(lineages_layers) %in%
            c("lab_layer", "theme_layer")]
    }
    if (!is.null(paga)) {
        if (split.by != "All.groups") {
            stop("paga can only plot on the non-split data")
        }
        paga_layers <- SCP::PAGAPlot(srt, cells = cells, paga = paga,
            type = paga_type, reduction = reduction, dims = dims,
            node_palette = palette, node_palcolor = palcolor,
            node_size = paga_node_size, edge_threshold = paga_edge_threshold,
            edge_size = paga_edge_size, edge_color = paga_edge_color,
            edge_alpha = paga_edge_alpha, transition_threshold = paga_transition_threshold,
            transition_size = paga_transition_size, transition_color = paga_transition_color,
            transition_alpha = paga_transition_alpha, show_transition = paga_show_transition,
            aspect.ratio = aspect.ratio, title = title, subtitle = subtitle,
            xlab = xlab, ylab = ylab, legend.position = "bottom",
            legend.direction = legend.direction, theme_use = theme_use,
            theme_args = theme_args, return_layer = TRUE)
        paga_layers <- paga_layers[!names(paga_layers) %in% c("lab_layer",
            "theme_layer")]
    }
    if (!is.null(velocity)) {
        if (split.by != "All.groups") {
            stop("velocity can only plot on the non-split data")
        }
        velocity_layers <- SCP::VelocityPlot(srt, cells = cells, reduction = reduction,
            dims = dims, velocity = velocity, plot_type = velocity_plot_type,
            group_by = group.by, group_palette = palette, group_palcolor = palcolor,
            n_neighbors = velocity_n_neighbors, density = velocity_density,
            smooth = velocity_smooth, scale = velocity_scale,
            min_mass = velocity_min_mass, cutoff_perc = velocity_cutoff_perc,
            arrow_color = velocity_arrow_color, arrow_angle = velocity_arrow_angle,
            streamline_L = streamline_L, streamline_minL = streamline_minL,
            streamline_res = streamline_res, streamline_n = streamline_n,
            streamline_width = streamline_width, streamline_alpha = streamline_alpha,
            streamline_color = streamline_color, streamline_palette = streamline_palette,
            streamline_palcolor = streamline_palcolor, streamline_bg_color = streamline_bg_color,
            streamline_bg_stroke = streamline_bg_stroke, aspect.ratio = aspect.ratio,
            title = title, subtitle = subtitle, xlab = xlab,
            ylab = ylab, legend.position = "bottom", legend.direction = legend.direction,
            theme_use = theme_void, theme_args = theme_args,
            return_layer = TRUE)
        velocity_layers <- velocity_layers[!names(velocity_layers) %in%
            c("lab_layer", "theme_layer")]
    }
    plist <- list()
    xlab <- xlab %||% paste0(reduction_key, dims[1])
    ylab <- ylab %||% paste0(reduction_key, dims[2])
    if (identical(theme_use, "theme_blank")) {
        theme_args[["xlab"]] <- xlab
        theme_args[["ylab"]] <- ylab
    }
    comb <- expand.grid(split = levels(dat_use[[split.by]]),
        group = group.by, stringsAsFactors = FALSE)
    rownames(comb) <- paste0(comb[["split"]], ":", comb[["group"]])
    plist <- lapply(setNames(rownames(comb), rownames(comb)),
        function(i) {
            g <- comb[i, "group"]
            s <- comb[i, "split"]
            colors <- SCP::palette_scp(levels(dat_use[[g]]), palette = palette,
                palcolor = palcolor, NA_keep = TRUE)
            dat <- dat_use
            cells_mask <- dat[[split.by]] != s
            dat[[g]][cells_mask] <- NA
            legend_list <- list()
            labels_tb <- table(dat[[g]])
            labels_tb <- labels_tb[labels_tb != 0]
            cells.highlight_use <- cells.highlight
            if (isTRUE(cells.highlight_use)) {
                cells.highlight_use <- rownames(dat)[!is.na(dat[[g]])]
            }
            if (isTRUE(label_insitu)) {
                if (isTRUE(show_stat)) {
                  label_use <- paste0(names(labels_tb), "(",
                    labels_tb, ")")
                } else {
                  label_use <- paste0(names(labels_tb))
                }
            } else {
                if (isTRUE(label)) {
                  if (isTRUE(show_stat)) {
                    label_use <- paste0(seq_along(labels_tb),
                      ": ", names(labels_tb), "(", labels_tb,
                      ")")
                  } else {
                    label_use <- paste0(seq_along(labels_tb),
                      ": ", names(labels_tb))
                  }
                } else {
                  if (isTRUE(show_stat)) {
                    label_use <- paste0(names(labels_tb), "(",
                      labels_tb, ")")
                  } else {
                    label_use <- paste0(names(labels_tb))
                  }
                }
            }
            dat[["x"]] <- dat[[paste0(reduction_key, dims[1])]]
            dat[["y"]] <- dat[[paste0(reduction_key, dims[2])]]
            dat[["group.by"]] <- dat[[g]]
            dat[, "split.by"] <- s
            dat <- dat[order(dat[, "group.by"], decreasing = FALSE,
                na.last = FALSE), , drop = FALSE]
            naindex <- which(is.na(dat[, "group.by"]))
            naindex <- ifelse(length(naindex) > 0, max(naindex),
                1)
            dat <- dat[c(1:naindex, sample((min(naindex + 1,
                nrow(dat))):nrow(dat))), , drop = FALSE]
            if (isTRUE(show_stat)) {
                subtitle_use <- subtitle %||% paste0(s, " nCells:",
                  sum(!is.na(dat[["group.by"]])))
            } else {
                subtitle_use <- subtitle
            }
            if (isTRUE(add_mark)) {
                mark_fun <- switch(mark_type, ellipse = "geom_mark_ellipse",
                  hull = "geom_mark_hull", rect = "geom_mark_rect",
                  circle = "geom_mark_circle")
                mark <- list(do.call(mark_fun, list(data = dat[!is.na(dat[["group.by"]]),
                  , drop = FALSE], mapping = aes(x = .data[["x"]],
                  y = .data[["y"]], color = .data[["group.by"]],
                  fill = .data[["group.by"]]), expand = mark_expand,
                  alpha = mark_alpha, linetype = mark_linetype,
                  show.legend = FALSE, inherit.aes = FALSE),
                  ), scale_fill_manual(values = colors[names(labels_tb)]),
                  scale_color_manual(values = colors[names(labels_tb)]),
                  new_scale_fill(), ggnewscale::new_scale_color())
            } else {
                mark <- NULL
            }
            if (!is.null(graph)) {
                net_mat <- as_matrix(graph)[rownames(dat), rownames(dat)]
                net_mat[net_mat == 0] <- NA
                net_mat[upper.tri(net_mat)] <- NA
                net_df <- reshape2::melt(net_mat, na.rm = TRUE,
                  stringsAsFactors = FALSE)
                net_df[, "value"] <- as.numeric(net_df[, "value"])
                net_df[, "Var1"] <- as.character(net_df[, "Var1"])
                net_df[, "Var2"] <- as.character(net_df[, "Var2"])
                net_df[, "x"] <- dat[net_df[, "Var1"], "x"]
                net_df[, "y"] <- dat[net_df[, "Var1"], "y"]
                net_df[, "xend"] <- dat[net_df[, "Var2"], "x"]
                net_df[, "yend"] <- dat[net_df[, "Var2"], "y"]
                net <- list(geom_segment(data = net_df, mapping = aes(x = x,
                  y = y, xend = xend, yend = yend, linewidth = value),
                  color = edge_color, alpha = edge_alpha, show.legend = FALSE),
                  scale_linewidth_continuous(range = edge_size))
            } else {
                net <- NULL
            }
            if (isTRUE(add_density)) {
                if (isTRUE(density_filled)) {
                  filled_color <- SCP::palette_scp(palette = density_filled_palette,
                    palcolor = density_filled_palcolor)
                  density <- list(stat_density_2d(geom = "raster",
                    aes(x = .data[["x"]], y = .data[["y"]], fill = after_stat(density)),
                    contour = FALSE, inherit.aes = FALSE, show.legend = FALSE),
                    scale_fill_gradientn(name = "Density", colours = filled_color),
                    new_scale_fill())
                } else {
                  density <- geom_density_2d(aes(x = .data[["x"]],
                    y = .data[["y"]]), color = density_color,
                    inherit.aes = FALSE, show.legend = FALSE)
                }
            } else {
                density <- NULL
            }
            p <- ggplot(dat) + mark + net + density + labs(title = title,
                subtitle = subtitle_use, x = xlab, y = ylab) +
                scale_x_continuous(limits = c(min(dat_dim[, paste0(reduction_key,
                  dims[1])], na.rm = TRUE), max(dat_dim[, paste0(reduction_key,
                  dims[1])], na.rm = TRUE))) + scale_y_continuous(limits = c(min(dat_dim[,
                paste0(reduction_key, dims[2])], na.rm = TRUE),
                max(dat_dim[, paste0(reduction_key, dims[2])],
                  na.rm = TRUE))) + do.call(theme_use, theme_args) +
                theme(aspect.ratio = aspect.ratio, legend.position = legend.position,
                  legend.direction = legend.direction)
            if (split.by != "All.groups") {
                p <- p + facet_grid(. ~ split.by)
            }
            if (isTRUE(raster)) {
                p <- p + scattermore::geom_scattermore(data = dat[is.na(dat[,
                  "group.by"]), , drop = FALSE], mapping = aes(x = .data[["x"]],
                  y = .data[["y"]]), color = bg_color, pointsize = ceiling(pt.size),
                  alpha = pt.alpha, pixels = raster.dpi) + scattermore::geom_scattermore(data = dat[!is.na(dat[,
                  "group.by"]), , drop = FALSE], mapping = aes(x = .data[["x"]],
                  y = .data[["y"]], color = .data[["group.by"]]),
                  pointsize = ceiling(pt.size), alpha = pt.alpha,
                  pixels = raster.dpi)
            } else if (isTRUE(hex)) {
                check_R("hexbin")
                if (isTRUE(hex.count)) {
                  p <- p + geom_hex(mapping = aes(x = .data[["x"]],
                    y = .data[["y"]], fill = .data[["group.by"]],
                    color = .data[["group.by"]], alpha = after_stat(count)),
                    linewidth = hex.linewidth, bins = hex.bins,
                    binwidth = hex.binwidth)
                } else {
                  p <- p + geom_hex(mapping = aes(x = .data[["x"]],
                    y = .data[["y"]], fill = .data[["group.by"]],
                    color = .data[["group.by"]]), linewidth = hex.linewidth,
                    bins = hex.bins, binwidth = hex.binwidth)
                }
            } else {
                p <- p + geom_point(mapping = aes(x = .data[["x"]],
                  y = .data[["y"]], color = .data[["group.by"]]),
                  size = pt.size, alpha = pt.alpha)
            }
            if (!is.null(cells.highlight_use) && !isTRUE(hex)) {
                cell_df <- subset(p$data, rownames(p$data) %in%
                  cells.highlight_use)
                if (nrow(cell_df) > 0) {
                  if (isTRUE(raster)) {
                    p <- p + scattermore::geom_scattermore(data = cell_df,
                      aes(x = .data[["x"]], y = .data[["y"]]),
                      color = cols.highlight, pointsize = floor(sizes.highlight) +
                        stroke.highlight, alpha = alpha.highlight,
                      pixels = raster.dpi) + scattermore::geom_scattermore(data = cell_df,
                      aes(x = .data[["x"]], y = .data[["y"]],
                        color = .data[["group.by"]]), pointsize = floor(sizes.highlight),
                      alpha = alpha.highlight, pixels = raster.dpi)
                  } else {
                    p <- p + geom_point(data = cell_df, aes(x = .data[["x"]],
                      y = .data[["y"]]), color = cols.highlight,
                      size = sizes.highlight + stroke.highlight,
                      alpha = alpha.highlight) + geom_point(data = cell_df,
                      aes(x = .data[["x"]], y = .data[["y"]],
                        color = .data[["group.by"]]), size = sizes.highlight,
                      alpha = alpha.highlight)
                  }
                }
            }
            p <- p + scale_color_manual(name = paste0(g, ":"),
                values = colors[names(labels_tb)], labels = label_use,
                na.value = bg_color, guide = guide_legend(title.hjust = 0,
                  order = 1, override.aes = list(size = 4, alpha = 1))) +
                scale_fill_manual(name = paste0(g, ":"), values = colors[names(labels_tb)],
                  labels = label_use, na.value = bg_color, guide = guide_legend(title.hjust = 0,
                    order = 1))
            p_base <- p
            if (!is.null(stat.by)) {
                coor_df <- aggregate(p$data[, c("x", "y")], by = list(p$data[["group.by"]]),
                  FUN = median)
                colnames(coor_df)[1] <- "group"
                x_range <- diff(layer_scales(p)$x$range$range)
                y_range <- diff(layer_scales(p)$y$range$range)
                stat_plot <- subplots[paste0(g, ":", levels(dat[,
                  "group.by"]), ":", s)]
                names(stat_plot) <- levels(dat[, "group.by"])
                stat_plot_list <- list()
                for (i in seq_len(nrow(coor_df))) {
                  stat_plot_list[[i]] <- annotation_custom(SCP:::as_grob(stat_plot[[coor_df[i,
                    "group"]]] + theme_void() + theme(legend.position = "none")),
                    xmin = coor_df[i, "x"] - x_range * stat_plot_size/2,
                    ymin = coor_df[i, "y"] - y_range * stat_plot_size/2,
                    xmax = coor_df[i, "x"] + x_range * stat_plot_size/2,
                    ymax = coor_df[i, "y"] + y_range * stat_plot_size/2)
                }
                p <- p + stat_plot_list
                legend_list[["stat.by"]] <- cowplot::get_legend(stat_plot[[coor_df[i,
                  "group"]]] + theme(legend.position = "bottom"))
            }
            if (!is.null(lineages)) {
                lineages_layers <- c(list(ggnewscale::new_scale_color()),
                  lineages_layers)
                suppressMessages({
                  legend_list[["lineages"]] <- cowplot::get_legend(ggplot() +
                    lineages_layers + SCP::theme_scp(legend.position = "bottom",
                    legend.direction = legend.direction))
                })
                p <- suppressWarnings({
                  p + lineages_layers + theme(legend.position = "none")
                })
                if (is.null(legend_list[["lineages"]])) {
                  legend_list["lineages"] <- list(NULL)
                }
            }
            if (!is.null(paga)) {
                paga_layers <- c(list(ggnewscale::new_scale_color()), paga_layers)
                if (g != paga$groups) {
                  suppressMessages({
                    legend_list[["paga"]] <- cowplot::get_legend(ggplot() +
                      paga_layers + SCP::theme_scp(legend.position = "bottom",
                      legend.direction = legend.direction))
                  })
                }
                p <- suppressWarnings({
                  p + paga_layers + theme(legend.position = "none")
                })
                if (is.null(legend_list[["paga"]])) {
                  legend_list["paga"] <- list(NULL)
                }
            }
            if (!is.null(velocity)) {
                velocity_layers <- c(list(ggnewscale::new_scale_color()),
                  list(new_scale("size")), velocity_layers)
                if (velocity_plot_type != "raw") {
                  suppressMessages({
                    legend_list[["velocity"]] <- cowplot::get_legend(ggplot() +
                      velocity_layers + SCP::theme_scp(legend.position = "bottom",
                      legend.direction = legend.direction))
                  })
                }
                p <- suppressWarnings({
                  p + velocity_layers + theme(legend.position = "none")
                })
                if (is.null(legend_list[["velocity"]])) {
                  legend_list["velocity"] <- list(NULL)
                }
            }
            if (isTRUE(label)) {
                label_df <- aggregate(p$data[, c("x", "y")],
                  by = list(p$data[["group.by"]]), FUN = median)
                colnames(label_df)[1] <- "label"
                label_df <- label_df[!is.na(label_df[, "label"]),
                  , drop = FALSE]
                if (!isTRUE(label_insitu)) {
                  label_df[, "label"] <- seq_len(nrow(label_df))
                }
                if (isTRUE(label_repel)) {
                  p <- p + geom_point(data = label_df, mapping = aes(x = .data[["x"]],
                    y = .data[["y"]]), color = label_point_color,
                    size = label_point_size) + geom_text_repel(data = label_df,
                    aes(x = .data[["x"]], y = .data[["y"]], label = .data[["label"]]),
                    fontface = "bold", min.segment.length = 0,
                    segment.color = label_segment_color, point.size = label_point_size,
                    max.overlaps = 100, force = label_repulsion,
                    color = label.fg, bg.color = label.bg, bg.r = label.bg.r,
                    size = label.size, inherit.aes = FALSE)
                } else {
                  p <- p + geom_text_repel(data = label_df, aes(x = .data[["x"]],
                    y = .data[["y"]], label = .data[["label"]]),
                    fontface = "bold", min.segment.length = 0,
                    segment.color = label_segment_color, point.size = NA,
                    max.overlaps = 100, force = 0, color = label.fg,
                    bg.color = label.bg, bg.r = label.bg.r, size = label.size,
                    inherit.aes = FALSE)
                }
            }
            if (length(legend_list) > 0) {
                legend_list <- legend_list[!sapply(legend_list,
                  is.null)]
                legend_base <- cowplot::get_legend(p_base + SCP::theme_scp(legend.position = "bottom",
                  legend.direction = legend.direction))
                if (legend.direction == "vertical") {
                  legend <- do.call(cbind, c(list(base = legend_base),
                    legend_list))
                } else {
                  legend <- do.call(rbind, c(list(base = legend_base),
                    legend_list))
                }
                gtable <- SCP:::as_grob(p + theme(legend.position = "none"))
                gtable <- SCP:::add_grob(gtable, legend, legend.position)
                p <- patchwork::wrap_plots(gtable)
            }
            return(p)
        })
    if (isTRUE(combine)) {
        if (length(plist) > 1) {
            plot <- patchwork::wrap_plots(plotlist = plist, nrow = nrow,
                ncol = ncol, byrow = byrow)
        } else {
            plot <- plist[[1]]
        }
        return(plot)
    } else {
        return(plist)
    }
}