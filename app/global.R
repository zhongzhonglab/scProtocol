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

  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
  library(clusterProfiler)
})

app_dir <- normalizePath(getwd(), winslash = "/")

options(scipen = 999)
options(shinyApp.data = NULL)
options(shiny.maxRequestSize = 2*1024^3) # max file size: 2GB

if (capabilities("cairo")) {
  options(bitmapType = "cairo")
}

Sys.setenv(USE_DEEPCELLSEEK_API = "TRUE")
Sys.setenv(TZ = "Asia/Shanghai") # default: Etc/UTC

source("utils/qa.R")
source("utils/basic_analysis.R")
source("utils/DEG.R")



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
# LLM_info_list <- list(
#   "gemini-2.5-flash" = list("Provider" = "Gemini", "label" = "gemini-2.5-flash"), 
#   "doubao-seed-1-6-250615" = list("Provider" = "Doubao", "label" = "doubao"), 
#   "kimi-k2.6" = list("Provider" = "MoonShot", "label" = "kimi"), 
#   "deepseek-flash" = list("Provider" = "DeepSeek", "label" = "deepseek-v4.1-flash"), 
#   "deepseek-v4-pro" = list("Provider" = "DeepSeek", "label" = "deepseek-v4-pro")
# )

.my_map_model_to_deepcellseek <- function (model) {
  model_mapping <- list(
    `gpt-4o` = list(provider = "OpenAI", modelName = "gpt-4o"),
    `gpt-5` = list(provider = "OpenAI", modelName = "gpt-5"),
    `gemini-3.8-flash` = list(provider = "Gemini", modelName = "gemini-3.8-flash"), 
    `claude-sonnet-5.5` = list(provider = "Claude", modelName = "claude-sonnet-5.5"), 
    `doubao-seed-2.0-pro` = list(provider = "DouBao", modelName = "doubao-seed-2.0-pro"), 
    `kimi-k2.6` = list(provider = "Kimi", modelName = "kimi-k2.6"), 
    `deepseek-flash` = list(provider = "DeepSeek", modelName = "deepseek-v4.1-flash"), 
    `deepseek-v4-pro` = list(provider = "DeepSeek", modelName = "deepseek-v4-pro"), 
    `deepseek-v4.1-flash-1017` = list(provider = "DeepSeek", modelName = "deepseek-v4.1-flash-1017"), 
    `deepseek-v4-pro-0813` = list(provider = "DeepSeek", modelName = "deepseek-v4-pro-0813")
  )

    ######################################################################################################

    # `deepseek-reasoner` = list(provider = "DeepSeek", modelName = "deepseek-reasoner"),
    # `deepseek-chat` = list(provider = "DeepSeek", modelName = "deepseek-chat"),
    # `claude-3-7-sonnet-20250219` = list(provider = "Claude", modelName = "claude-3-7-sonnet-20250219"),
    # `claude-opus-4-1-20250805` = list(provider = "Claude", modelName = "claude-opus-4-1-20250805"),
    # `gemini-2.0-flash` = list(provider = "Gemini", modelName = "gemini-2.0-flash"),
    # `gemini-2.5-flash` = list(provider = "Gemini", modelName = "gemini-2.5-flash"),
    # `kimi-k2-turbo-preview` = list(provider = "Kimi", modelName = "kimi-k2-turbo-preview"),
    # `kimi-k2.6` = list(provider = "Kimi", modelName = "kimi-k2.6"),
    # `doubao-seed-1-6-250615` = list(provider = "DouBao", modelName = "doubao-seed-1-6-250615"))

  if (model %in% names(model_mapping)) {
      return(model_mapping[[model]])
  } else {
      cat("\342\232\240\357\270\217 Model", model, "not found in DeepCellSeek mapping\n")
      return(NULL)
  }
}


llm_no_need_api_key <- c(
  "gpt-5", 
  "gpt-4o", 
  # "deepseek-v4.1-flash-1017", 
  # "deepseek-v4-pro-0813", 
  # "claude-sonnet-5.5", 
  "gemini-3.8-flash", 
  'kimi-k2.6'
  # "doubao-seed-2.0-pro"
)



######################### Create directory for figure #######################
# location of figure file
figure_dir <- file.path(getwd(), ".figure")
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)


######################### Create directory for inferCNV outputs #######################
# location of figure file
infercnv_output_dir <- file.path(getwd(), ".infercnv_output_dir")
dir.create(infercnv_output_dir, showWarnings = FALSE, recursive = TRUE)



# Database initialization
init_database <- function(
  dbname = "scprotocol.sqlite"
) {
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
  
  # dbExecute(pool, "PRAGMA page_size = 4096;")
  # dbExecute(pool, "PRAGMA cache_size = -2000;")
  
  return(pool)
}


# Responsive Database Connection (Global)
db_pool <- init_database(dbname = "scprotocol.sqlite")
# When the Shiny application stops, the connection pool should be closed.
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

  # add cell metadata
  if (add_colData) {
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(so[[]], row.names = colnames(so))
  }
  
  # add gene metadata
  # if (add_rowData && !is.null(so[["RNA"]]@meta.features)) {
  #   SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(so[["RNA"]]@meta.features, 
  #                                        row.names = rownames(so))
  # }
  
  # add results of dimensional reduction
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
  
  # Add main experiment metadata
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
  }

  genexcell <- Seurat::GetAssayData(
    object = object[[assay]],
    layer = slot)
    
  if (length(groups) > 1) {
    object <- subset(x = object, idents = groups)
    group_info <- Seurat::Idents(object = object)
  } else {
    if (groups == "all") {
      group_info <- Seurat::Idents(object = object)
    } else {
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
  } else {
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
  # Capitalize the first letter and lowercase the rest.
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
  # Assign an index to all value of a group (for example, each specific celltype in cell type) for drawing. #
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
  if (length(group_values) == 2) {
    group_colors <- setNames(c("#EB4232", "#2DB2EB"), group_values)
  } else {
    group_colors <- SCP::palette_scp(group_values, palette = "Paired", type = "discrete")
  }
  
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


# # Define the GO enrichment analysis function (for each cluster)
# run_go_enrichment_per_cluster <- function(one_cluster_markerData, progress_file, species) {
#   print(progress_file)

#   if (species == "human") {
#     # library(org.Hs.eg.db)
#     OrgDb <- "org.Hs.eg.db"
#   } else if (species == "mouse") {
#     # library(org.Mm.eg.db)
#     OrgDb <- "org.Mm.eg.db"
#   }
  
#   l <- list()
#   for (ont in c("BP", "MF", "CC")) {
#     enrich.go <- clusterProfiler::enrichGO(
#       gene = one_cluster_markerData %>% pull(gene), 
#       OrgDb = OrgDb, 
#       keyType = "SYMBOL", 
#       ont = ont, 
#       pAdjustMethod = "BH", 
#       pvalueCutoff = 1, 
#       qvalueCutoff = 1
#     )
#     tmp_res_df <- enrich.go@result
#     tmp_res_df <- tmp_res_df %>% dplyr::mutate(ONTOLOGY = ont)
#     rownames(tmp_res_df) <- 1:nrow(tmp_res_df)
#     l[[ont]] <- tmp_res_df
#     rm(tmp_res_df)
#   }

#   # 借助临时文件读取并行分析进度
#   # 子进程独立打开文件并写入
#   con <- file(progress_file, open = "a")
#   writeLines("ok", con)
#   flush(con)  # 确保缓冲区内容写入磁盘
#   close(con)

#   res <- dplyr::bind_rows(l)
#   return(res)
# }


# # 定义主函数（并行分析）
# run_go_analysis_parallel <- function(all_cluster_markerData_list, progress_file, species) {
#   total_tasks <- length(all_cluster_markerData_list)

#   # 清空文件内容（如果存在）
#   if (file.exists(progress_file)) {
#     unlink(progress_file)
#   }
  
#   results <- mclapply(seq_along(all_cluster_markerData_list), function(i) {
#     run_go_enrichment_per_cluster(all_cluster_markerData_list[i], progress_file, species = species)
#   }, mc.cores = detectCores() - 1, mc.preschedule = FALSE)
  
#   return(results)

# }


# myKEGGenrichment <- function(
#   final_markers_df, 
#   species = "human", 
#   pAdjustMethod = "BH"
# ) {
#   if (species == "human") {
#     OrgDb <- "org.Hs.eg.db"
#     organism <- "hsa"
#   } else if (species == "mouse") {
#     OrgDb <- "org.Mm.eg.db"
#     organism <- "mmu"
#   }

#   kegg_enrichment_result_list <- list()
#   for (cl in unique(final_markers_df$cluster)) {
#     # print(cl)
#     entrezid <- clusterProfiler::bitr(final_markers_df %>% dplyr::filter(cluster == cl) %>% pull(gene), 
#       fromType="SYMBOL", 
#       toType="ENTREZID", 
#       OrgDb=OrgDb)
#     enrich.kegg <- clusterProfiler::enrichKEGG(
#       gene = entrezid$ENTREZID, 
#       organism = organism, 
#       pAdjustMethod = pAdjustMethod, 
#       pvalueCutoff = 1, 
#       qvalueCutoff = 1)
#     # enrich.kegg@result[, "p.adjust"] <- -log10(enrich.kegg@result[, "p.adjust"])
#     kegg_enrichment_result_list[[cl]] <- enrich.kegg@result %>% dplyr::mutate(group = cl)
#   }

#   kegg_enrichment_result <- do.call(rbind, kegg_enrichment_result_list)
#   return(kegg_enrichment_result)
# }


modify_column_name <- function(df, old_name, new_name) {
  new_name <- as.character(new_name)
  colnames(df)[match(old_name, colnames(df))] <- new_name
  return(df)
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



#' Automatically identify the column or row name of the cell barcode in the data frame.
#'
#' @param df data.frame
#' @param min_atcg_len Minimum length of continuous ATCG characters, default is 10 (single cell barcode is usually 16~20).
#' @param threshold Matching proportion threshold, 0.5 by default (the value exceeding this proportion is considered valid only if it conforms to the pattern).
#' @return 
#'   - If a column meets the criteria, return the column name.（character）；
#'   - Returns a string if the row name meets the criteria. "row name"；
#'   - otherwise returns NA_character_。
#' @export
find_barcode_column <- function(df, min_atcg_len = 6, threshold = 0.3) {
  # Regular expression: the string contains at least min_ATCG_len consecutive atcgs, optional hyphens and numerical suffixes.
  pattern <- sprintf("[ATCG]{%d,}(-\\d+)?", min_atcg_len)
  
  # Auxiliary function: calculate the matching ratio of character vectors.
  match_ratio <- function(x) {
    x <- as.character(x)
    x <- x[!is.na(x)]
    if (length(x) == 0) return(0)
    mean(grepl(pattern, x, ignore.case = FALSE))
  }
  
  # 1. Check each column
  col_scores <- sapply(df, match_ratio)
  valid_cols <- col_scores >= threshold
  if (any(valid_cols)) {
    return(names(col_scores)[which.max(col_scores)])
  }
  
  # 2. If no columns match, check the row name.
  row_names <- rownames(df)
  if (length(row_names) > 0) {
    row_score <- match_ratio(row_names)
    if (row_score >= threshold) {
      return("row name")
    }
  }
  
  # 3. None were found.
  warning("No column or row names matching the barcode pattern were found, please lower the parameter min_atcg_len or threshold.")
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



# Recursively obtain all PIDs in the process tree (including the main process and all descendants)
get_all_pids_in_tree <- function(pids) {
  if (length(pids) == 0) return(NULL)
  pids <- delete_nonexistent_process(pids)
  if (length(pids) == 0) return(NULL)
  
  all_pids <- pids  # Ensure that the incoming PID is always included.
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


# Check if any processes are still alive in the process tree
is_process_tree_alive <- function(pids) {
  # pids <- tryCatch(get_all_pids_in_tree(pid), error = function(e) integer(0))
  if (length(pids) == 0) return(FALSE)
  for (p in pids) {
    alive <- tryCatch(ps::ps_is_running(ps::ps_handle(pid = p)), error = function(e) FALSE)
    if (alive) return(TRUE)
  }
  return(FALSE)
}

# Get the total CPU time and cumulative RSS of the process tree (skipping ended processes)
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

