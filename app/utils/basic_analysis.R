# Seurat Object V5 to V4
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


# Seurat Object V4 to V5
convert_seurat_v4_to_v5 <- function(so, use_bpcells = FALSE, bpcells_outdir, project_name) {
  so2 <- scCustomize::Convert_Assay(so, convert_to = "V5")
  so2 <- SeuratObject::JoinLayers(so2)

  if (use_bpcells) {
    if (nchar(project_name) == 0) {stop("project_name can not be empty.")}

    bpcells_dir <- file.path(bpcells_outdir, basename(project_name))
    if (dir.exists(bpcells_dir)) {
      stop("BPCells directory is existed. Please use another one.")
    } else if (dir.exists(bpcells_dir) == FALSE) {
      # counts
      counts <- Seurat::GetAssayData(so, layer = "counts")
      BPCells::write_matrix_dir(mat = counts, dir = bpcells_dir)
      counts <- BPCells::open_matrix_dir(dir = bpcells_dir)
      so2@assays$RNA@layers$counts <- counts

      # data
      data <- Seurat::GetAssayData(so, layer = "data")
      BPCells::write_matrix_dir(mat = counts, dir = bpcells_dir)
      data <- BPCells::open_matrix_dir(dir = bpcells_dir)
      so2@assays$RNA@layers$data <- data
    }
    
  }

  return(so2)
}



# BPCells Seurat Object to normal Seurat Object
convert_bpcells_so_to_normal <- function(so) {
  so2 <- SeuratObject::JoinLayers(so)

  if (class(so2@assays$RNA@layers$counts)[1] %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    counts <- as(so2@assays$RNA@layers$counts, "dgCMatrix")
    rownames(counts) <- rownames(so2)
    colnames(counts) <- colnames(so2)
    so2@assays$RNA@layers$counts <- counts
  }

  if (class(so2@assays$RNA@layers$data)[1] %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    data <- as(so2@assays$RNA@layers$data, "dgCMatrix")
    rownames(data) <- rownames(so2)
    colnames(data) <- colnames(so2)
    so2@assays$RNA@layers$data <- data
  }

  if (class(so2@assays$RNA@layers$scale.data)[1] %in% c("RenameDims", "IterableMatrix", "ColBindMatrices")) {
    scale.data <- as(so2@assays$RNA@layers$scale.data, "matrix")
    so2@assays$RNA@layers$scale.data <- scale.data
  }

  return(so2)
}



read_h5ad <- function(h5ad_file) {
  reticulate::use_python("/root/miniforge3/bin/python3")
  so <- sceasy::convertFormat(h5ad_file, from = "anndata", to = "seurat")
  return(so)
}



save_h5ad <- function(so, file) {
  reticulate::use_python("/root/miniforge3/bin/python3")

  if (get_seurat_version(so) == "V5") {
    so <- SeuratObject::JoinLayers(so)
    layer_vec <- names(so[["RNA"]]@layers)
  } else {
    layer_vec <- methods::slotNames(so[["RNA"]])
  }

  so <- convert_bpcells_so_to_normal(so)

  file_path <- dirname(file)
  file_name <- basename(file)
  
  if ("data" %in% layer_vec) {
    main_layer <- "data"
    other_layers <- "counts"
  } else {
    main_layer <- "counts"
    other_layers <- NULL
  }

  scCustomize::as.anndata(
    x = so,
    file_path = file_path,
    file_name = file_name, 
    assay = "RNA", 
    main_layer = main_layer, 
    other_layers = other_layers, 
    transer_dimreduc = TRUE, 
    verbose = TRUE
  )
}



# Define a function to determine species
determine_species <- function(gene_raw) {
  ENS_pattern <- "^ENS[A-Z]{0,4}[A-Z]{1}\\d{11}(\\.\\d+)?$"
  is_ens <- grepl(ENS_pattern, gene_raw)
  if (sum(is_ens) > 10) { # The original gene format is ENSEMBL ID
    ens_id <- which(is_ens)
    ens_raw <- gene_raw[ens_id]
    if (sum(grepl("ENSMUSG", ens_raw)) < sum(grepl("ENSG", ens_raw))) {
      res <- "Human"
    } else {
      res <- "Mouse"
    }
  } else {
    # Randomly sample 100 genes (to improve efficiency)
    set.seed(123) # Guaranteed repeatability
    sampled_genes <- sample(gene_raw, size = 100)
    
    # Convert to mouse gene naming style (first letter capitalized)
    mouse_formatted <- sapply(sampled_genes, function(x) {
      paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
    })
    
    # Checking the number of human gene matches (original format)
    human_count <- sum(sampled_genes %in% keys(org.Hs.eg.db, "SYMBOL"))
    
    # Check the number of mouse gene matches (converted format)
    mouse_count <- sum(mouse_formatted %in% keys(org.Mm.eg.db, "SYMBOL"))
    
    # Add mitochondrial genes to assist judgment
    mt_human <- sum(grepl("^MT-", gene_raw, ignore.case = FALSE))
    mt_mouse <- sum(grepl("^mt-", gene_raw, ignore.case = FALSE))
    
    # Comprehensive judgment
    if (mt_human > 0) human_count <- human_count + mt_human*5 # 增加线粒体基因权重
    if (mt_mouse > 0) mouse_count <- mouse_count + mt_mouse*5
    
    # output
    if (human_count > mouse_count) {
      res <- "Human"
    } else if (mouse_count > human_count) {
      res <- "Mouse"
    } else {
      res <- "Undetermined - Consider manual verification"
    }
  }

  return(res)
}


sum_genes <- function(expr_matrix) {
  # This function handles expression matrices containing repeated gene names
  # Required to enter data.frame, the first column is the gene name (characters)
  # Return the merged and summed data.frame
  if (!is.data.frame(expr_matrix)) {
    expr_matrix <- as.data.frame(expr_matrix, stringsAsFactors = FALSE)
  }
  gene_col <- expr_matrix[, 1]
  expr_data <- expr_matrix[, -1]
  
  # Make sure numeric columns are all numeric
  expr_data <- as.data.frame(lapply(expr_data, as.numeric))
  
  # Use rowsum to quickly sum
  summed <- rowsum(expr_data, group = gene_col)

  result <- as(as.matrix(summed), "dgCMatrix")
  return(result)
}


ConvertEnsembleToSymbol <- function (mat, species = c("human", "mouse"), mirror = "www") {
  ### The valid options of mirror here are 'www', 'useast', 'asia'.

  species <- match.arg(arg = species)
  if (species == "human") {
      database <- "hsapiens_gene_ensembl"
      symbol <- "hgnc_symbol"
  }
  else if (species == "mouse") {
      database <- "mmusculus_gene_ensembl"
      symbol <- "mgi_symbol"
  }
  else {
      stop("species name not found")
  }
  library("biomaRt")
  library("dplyr")
  name_df <- data.frame(gene_id = c(rownames(mat)))
  name_df$orig.id <- name_df$gene_id
  name_df$gene_id <- as.character(name_df$gene_id)
  name_df$gene_id <- sub("[.][0-9]*", "", name_df$gene_id)
  # mart <- useDataset(dataset = database, useMart("ensembl"))
  mart <- useEnsembl(biomart = "genes", dataset = database, mirror = mirror)
  genes <- name_df$gene_id
  gene_IDs <- getBM(
    filters = "ensembl_gene_id", 
    attributes = c("ensembl_gene_id", symbol), 
    values = genes, 
    mart = mart)
  gene.df <- left_join(name_df, gene_IDs, by = c(gene_id = "ensembl_gene_id"))
  rownames(gene.df) <- make.unique(gene.df$orig.id)
  gene.df <- gene.df[rownames(mat), ]
  gene.df <- gene.df[gene.df[, symbol] != "", ]
  gene.df <- gene.df[!is.na(gene.df$orig.id), ]
  mat.filter <- mat[gene.df$orig.id, ]
  rownames(mat.filter) <- make.unique(gene.df[, symbol])
  return(mat.filter)
}


ConvertEnsembleToSymbol2 <- function(count_mat, species) {
  # If the input is dgCMatrix, convert it to an ordinary matrix for processing
  if (inherits(count_mat, "dgCMatrix")) {
    count_mat <- as.matrix(count_mat)
  }
  
  ensembl_ids <- rownames(count_mat)

  # get mapping_df
  if (species == "human") {
    mapping_df <- read.csv("extdata/human_genes_info.csv", header=T, check.names=F)
  } else if (species == "mouse") {
    mapping_df <- read.csv("extdata/mouse_genes_info.csv", header=T, check.names=F)
  }

  idx <- match(ensembl_ids, mapping_df[, "Gene stable ID"])
  gene_names <- mapping_df[, "Gene name"][idx]
  
  # Missing processing: If the gene name is NA or an empty string, the original Ensembl ID is retained; otherwise, the gene name is used
  group <- ifelse(is.na(gene_names) | gene_names == "", ensembl_ids, gene_names)
  
  # sum by group
  new_mat <- rowsum(count_mat, group = group, reorder = TRUE)
  new_mat <- as(new_mat, "dgCMatrix")
  return(new_mat)
}



load_10x_mtx_with_bpcells <- function(
  dir_10x_mtx, 
  progress_callback = NULL
) {
  # dir_10x_mtx <- "/home/huangjl/ShinyApp/scProtocol/app/example_data/10x"
  # sample_i <- "GSM8554026_WT1"
  run_ENS_to_SYMBOL_flag <- FALSE

  sample_dirs <- list.dirs(dir_10x_mtx)[-1]
  l <- list()
  for (i in 1:length(sample_dirs)) {
    sample_i <- sample_dirs[i]
    if (dir.exists(file.path(".cache/bpcells", basename(sample_i)))) {
      bpcells_matrix <- BPCells::open_matrix_dir(
        dir = file.path(".cache/bpcells", basename(sample_i))
      )
    } else {
      bpcells_matrix <- BPCells::import_matrix_market_10x(
        mtx_dir = file.path(dir_10x_mtx, basename(sample_i)),
        outdir = file.path(".cache/bpcells", basename(sample_i))
      )
    }

    # species
    if (i == 1) {
      # gene_raw <- rownames(bpcells_matrix)

      counts <- Seurat::Read10X(sample_dirs[1])
      gene_raw <- rownames(counts)

      # If ensemble id, convert ENSEMBL ID to SYMBOL
      ENS_pattern <- "^ENS[A-Z]{0,4}[A-Z]{1}\\d{11}(\\.\\d+)?$"
      is_ens <- grepl(ENS_pattern, gene_raw)
      if (sum(is_ens) > 10) { # The original gene format is ENSEMBL ID, which needs to be converted to SYMBOL.
        run_ENS_to_SYMBOL_flag <- TRUE
        ens_id <- which(is_ens)
        ens_raw <- gene_raw[ens_id]
        if (sum(grepl("ENSMUSG", ens_raw)) < sum(grepl("ENSG", ens_raw))) {
          species <- "Human"
        } else {
          species <- "Mouse"
        }
      } else {
        species <- determine_species(rownames(bpcells_matrix))
      }
    }
    print(species)

    if (run_ENS_to_SYMBOL_flag) {
      while_flag <- TRUE
      while (while_flag) {
        bpcells_matrix <- try(ConvertEnsembleToSymbol(bpcells_matrix, species = tolower(species), mirror = "asia"))
        if (class(bpcells_matrix) != "try-error") {while_flag <- FALSE}
      }
    }
    

    if (species %in% c("Human", "human")) {
      mitochondrial_gene_pattern <- "^MT-"
      hemoglobin_gene_pattern <- "^HB[^(P|E|S)]"
      ribosomal_gene_pattern <- "^RP[SL]"
    } else if (species %in% c("Mouse", "mouse")) {
      mitochondrial_gene_pattern <- "^mt-"
      hemoglobin_gene_pattern <- "^Hb[^(p|e|s)]"
      ribosomal_gene_pattern <- "^Rp[sl]"
    }

    #create seuart obj
    so <- Seurat::CreateSeuratObject(counts = bpcells_matrix, project = basename(sample_i))
    so[["percent.mt"]] <- Seurat::PercentageFeatureSet(so, pattern = mitochondrial_gene_pattern) ## access % of mitochondrial genes in each cell
    so[["percent.hb"]] <- Seurat::PercentageFeatureSet(so, pattern = hemoglobin_gene_pattern)
    so[["percent.ribo"]] <- Seurat::PercentageFeatureSet(so, pattern = ribosomal_gene_pattern)
    so <- subset(so, subset = nCount_RNA >= 200 & percent.mt <= 15)

    l[[i]] <- so
    # print(rownames(so)[1:5])
    # print(so@assays$RNA@layers$counts)
    if (is.function(progress_callback)) {
      progress_callback(current = i, total = length(sample_dirs), current_item = basename(sample_i))
    }
  }
  so_raw <- merge(l[[1]], l[2:length(l)])
  rm(so)
  rm(bpcells_matrix)
  rm(counts)
  res <- list(species = species, seurat_object = so_raw)

  return(res)
}


compute_source_fingerprint <- function(sample_dir) {
  files <- list.files(sample_dir, full.names = TRUE, recursive = TRUE)
  files <- files[!dir.exists(files)]
  files <- sort(files)

  if (length(files) == 0) {
    return("EMPTY_DIR")
  }

  md5  <- tools::md5sum(files)
  size <- file.info(files)$size

  paste0(
    basename(files),
    "=",
    unname(md5),
    ":",
    format(size, scientific = FALSE, trim = TRUE),
    collapse = "|"
  )
}


load_data_dir <- function(
  dir_data, 
  use_bpcells = FALSE, 
  progress_callback = NULL, 
  force_refresh = FALSE   # When TRUE, the fingerprint judgment is skipped and the cache is forcibly rebuilt.
) {
  run_ENS_to_SYMBOL_flag <- FALSE

  sample_dirs <- list.dirs(dir_data, recursive = FALSE)
  if (length(sample_dirs) == 0) {  # input dir is a sample
    sample_dirs <- dir_data
  }

  # if (length(sample_dirs) == 0) {
  #   stop(glue::glue("No sample sub-directories found under: {dir_data}"))
  # }

  l <- list()
  for (i in 1:length(sample_dirs)) {
    sample_i <- sample_dirs[i]

    if (is.function(progress_callback)) {
      progress_callback(current = i, total = length(sample_dirs), current_item = basename(sample_i))
    }

    file <- list.files(sample_i, full.names = TRUE)[1]
    file_extension <- tools::file_ext(file)

    if (file_extension == "csv") {
      counts <- read.csv(file, header=TRUE, stringsAsFactors=FALSE)
      counts <- sum_genes(counts)
    } else if (file_extension == "h5") {
      counts <- Seurat::Read10X_h5(file)
    } else {
      counts <- Seurat::Read10X(data.dir = sample_i) # import data
    }

    print(glue::glue("dim of counts: {paste(dim(counts), collapse = ' x ')}"))
    
    # species
    if (i == 1) {
      gene_raw <- rownames(counts)

      # If ensemble id, convert ENSEMBL ID to SYMBOL
      ENS_pattern <- "^ENS[A-Z]{0,4}[A-Z]{1}\\d{11}(\\.\\d+)?$"
      is_ens <- grepl(ENS_pattern, gene_raw)
      if (sum(is_ens) > 10) { # The original gene format is ENSEMBL ID, which needs to be converted to SYMBOL.
        run_ENS_to_SYMBOL_flag <- TRUE
        ens_id <- which(is_ens)
        ens_raw <- gene_raw[ens_id]
        if (sum(grepl("ENSMUSG", ens_raw)) < sum(grepl("ENSG", ens_raw))) {
          species <- "Human"
        } else {
          species <- "Mouse"
        }
      } else {
        species <- determine_species(rownames(counts))
      }
    }

    if (run_ENS_to_SYMBOL_flag) {
      counts <- ConvertEnsembleToSymbol2(counts, species = tolower(species))
    }

    if (species %in% c("Human", "human")) {
      mitochondrial_gene_pattern <- "^MT-"
      hemoglobin_gene_pattern <- "^HB[^(P|E|S)]"
      ribosomal_gene_pattern <- "^RP[SL]"
    } else if (species %in% c("Mouse", "mouse")) {
      mitochondrial_gene_pattern <- "^mt-"
      hemoglobin_gene_pattern <- "^Hb[^(p|e|s)]"
      ribosomal_gene_pattern <- "^Rp[sl]"
    }

    if (use_bpcells) {
      # bpcells_dir <- file.path(".cache/bpcells", basename(dir_data), basename(sample_i))
      # if (dir.exists(bpcells_dir) == FALSE) {
      #   BPCells::write_matrix_dir(mat = counts, dir = bpcells_dir)
      # }
      cache_root <- file.path(".cache/bpcells", basename(dir_data))
      bpcells_dir <- file.path(cache_root, basename(sample_i))
      fp_file     <- file.path(cache_root, paste0(basename(sample_i), ".fingerprint"))

      fp_now <- compute_source_fingerprint(sample_i)
      fp_old <- if (file.exists(fp_file)) readLines(fp_file, warn = FALSE) else NULL

      cache_valid <- dir.exists(bpcells_dir) &&
                     identical(as.character(fp_now), as.character(fp_old)) &&
                     !isTRUE(force_refresh)

      if (!cache_valid) {
        if (dir.exists(bpcells_dir)) unlink(bpcells_dir, recursive = TRUE)
        dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
        BPCells::write_matrix_dir(mat = counts, dir = bpcells_dir)
        writeLines(fp_now, fp_file)
        message(glue::glue("[BPCells] cache (re)built for: {basename(sample_i)}"))
      }
      counts <- BPCells::open_matrix_dir(dir = bpcells_dir)
    }

    so <- Seurat::CreateSeuratObject(counts = counts, project = basename(sample_i))
    so[["percent.mt"]] <- Seurat::PercentageFeatureSet(so, pattern = mitochondrial_gene_pattern) ## access % of mitochondrial genes in each cell
    so[["percent.hb"]] <- Seurat::PercentageFeatureSet(so, pattern = hemoglobin_gene_pattern)
    so[["percent.ribo"]] <- Seurat::PercentageFeatureSet(so, pattern = ribosomal_gene_pattern)
    # so <- subset(so, subset = nCount_RNA >= 200 & percent.mt <= 15)

    l[[i]] <- so
    # print(rownames(so)[1:5])
    # print(so@assays$RNA@layers$counts)
    
  }

  if (length(l) > 1) {
    so_raw <- merge(l[[1]], l[2:length(l)])
  } else if (length(l) == 1) {
    so_raw <- l[[1]]
  }
  
  res <- list(species = species, seurat_object = so_raw)
  print(object.size(so_raw), unit = "MB")
  rm(so)
  rm(so_raw)
  rm(counts)
  rm(l)
  return(res)
}


qc <- function(
  so_raw, 
  coef_of_mad = 5, 
  min_nCount = 0, 
  min_nFeature = 0, 
  min_percent_mt = 0) {
  so_raw$sample <- so_raw$orig.ident
  cells <- so_raw@meta.data

  # for seurat v5:
  so_tmp <- SeuratObject::JoinLayers(so_raw)
  cells[, "expressed_genes"] <- colSums(so_tmp@assays$RNA@layers$counts > 0)
  rm(so_tmp)

  median_nCount <- median(cells$nCount_RNA)
  mad_nCount <- mad(cells$nCount_RNA)
  median_nFeature <- median(cells$nFeature_RNA)
  mad_nFeature <- mad(cells$nFeature_RNA)
  median_percent_MT <- median(cells$percent.mt)
  mad_percent_MT <- mad(cells$percent.mt)
  thresholds_nCount <- c(min_nCount, median_nCount + coef_of_mad*mad_nCount)
  thresholds_nFeature <- c(min_nFeature, median_nFeature + coef_of_mad*mad_nFeature)
  thresholds_percent_mt <- c(min_percent_mt, median_percent_MT + coef_of_mad*mad_percent_MT)

  ##############################
  ### Plot metrics before qc ###
  ##############################
  {
    plot_violin_nCount_before_qc_list <- list()
    plot_violin_nFeature_before_qc_list <- list()
    plot_violin_percent_mt_before_qc_list <- list()

    sample_vec <- gtools::mixedsort(unique(so_raw$sample))
    for (i in 1:length(sample_vec)) {
      plotData <- cells %>% dplyr::filter(sample == sample_vec[i])

      p_violin_nCount <- ggplot(plotData, aes(x = sample, y = nCount_RNA, fill = sample)) + 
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
      plot_violin_nCount_before_qc_list[[sample_vec[i]]] <- p_violin_nCount

      p_violin_nFeature <- ggplot(plotData, aes(x = sample, y = nFeature_RNA, fill = sample)) + 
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
      plot_violin_nFeature_before_qc_list[[sample_vec[i]]] <- p_violin_nCount

      p_violin_percent_mt <- ggplot(plotData, aes(x = sample, y = percent.mt, fill = sample)) + 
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
      plot_violin_percent_mt_before_qc_list[[sample_vec[i]]] <- p_violin_percent_mt
    }
  }


  #####################
  ### Find doublets ###
  #####################
  sce <- so2sce(so_raw)
  sce <- scDblFinder::scDblFinder(sce)
  cells$multiplet_class <- SummarizedExperiment::colData(sce)$scDblFinder.class
  # Update so_raw@meta.data
  so_raw@meta.data <- cells



  ##########
  ### QC ###
  ##########
  {
    so_list <- list()
    sample_vec <- gtools::mixedsort(unique(so_raw$sample))
    Seurat::Idents(so_raw) <- "sample"

    ################ Filter genes ###########
    num_expressed_cells <- config$input_settings$qc$num_expressed_cells

    # v4
    # count_mat <- so_raw@assays$RNA@counts
    # v5
    so_tmp <- SeuratObject::JoinLayers(so_raw)
    count_mat <- so_tmp@assays$RNA@layers$counts
    rm(so_tmp)

    genes <- tibble(
      gene = rownames(so_raw),
      count = Matrix::rowSums(count_mat),
      cells = Matrix::rowSums(count_mat != 0)
    )
    genes_filtered <- genes %>% dplyr::filter(cells >= num_expressed_cells)
    genes_to_keep <- genes_filtered %>% dplyr::pull(gene)

    for (i in 1:length(sample_vec)) {
      print(glue::glue("Processing {sample_vec[i]} ({i}/{length(sample_vec)}) ..."))
      # Fiter cells
      num_expressed_genes <- config$input_settings$qc$num_expressed_genes
      cells_filtered <- cells %>%
        dplyr::filter(
          nCount_RNA >= thresholds_nCount[1],
          nCount_RNA <= thresholds_nCount[2],
          nFeature_RNA >= thresholds_nFeature[1],
          nFeature_RNA <= thresholds_nFeature[2],
          percent.mt >= thresholds_percent_mt[1],
          percent.mt <= thresholds_percent_mt[2], 
          multiplet_class == 'singlet', 
          expressed_genes >= num_expressed_genes
        )
      cells_to_keep <- rownames(cells_filtered)


      so_tmp <- subset(x = so_raw, idents = sample_vec[i], invert=FALSE)
      so_list[[sample_vec[i]]] <- so_tmp[genes_to_keep, cells_to_keep]
    }

    so_filter <- merge(so_list[[1]], so_list[2:length(so_list)])
    # SeuratObject::Layers(so_filter) <- SeuratObject::Layers(so_raw)
    rm(so_tmp)
    rm(so_list)
    rm(count_mat)

  } # End QC

  return(so_filter)

}


get_qc_stats <- function(so_pre, so_post, group.by = "orig.ident") {
  
  # Extract metadata and add status labels
  meta_pre <- so_pre@meta.data
  meta_pre$Status <- "Pre"
  
  meta_post <- so_post@meta.data
  meta_post$Status <- "Post"
  
  # Merge (used for grouping statistics by sample)
  common_columns <- intersect(colnames(meta_pre), colnames(meta_post))
  combined <- rbind(meta_pre[, common_columns], meta_post[, common_columns])
  
  # Statistics are calculated by grouping samples and states.
  stats <- combined %>%
    dplyr::group_by(!!sym(group.by), Status) %>%
    dplyr::summarise(
      NumCells = dplyr::n(),
      nCount_mean = mean(nCount_RNA),
      nCount_median = median(nCount_RNA),
      nFeature_mean = mean(nFeature_RNA),
      nFeature_median = median(nFeature_RNA),
      percent.mt_mean = mean(percent.mt),
      percent.mt_median = median(percent.mt),
      .groups = "drop"
    )
  
  # Convert to wide format: one line per sample, with Pre/Post columns side by side.
  wide_stats <- stats %>%
    tidyr::pivot_wider(
      id_cols = all_of(group.by),
      names_from = Status,
      values_from = c(NumCells, nCount_mean, nCount_median,
                      nFeature_mean, nFeature_median,
                      percent.mt_mean, percent.mt_median)
    )
  
  # Rename columns for clarity.
  # colnames(wide_stats) <- gsub("NumCells_Pre", "Pre_NumCells", colnames(wide_stats))
  # colnames(wide_stats) <- gsub("NumCells_Post", "Post_NumCells", colnames(wide_stats))
  colnames(wide_stats) <- gsub("_Pre", "_Pre", colnames(wide_stats))
  colnames(wide_stats) <- gsub("_Post", "_Post", colnames(wide_stats))
  
  # Sort by sample name
  wide_stats <- wide_stats[order(wide_stats[[group.by]]), ]
  
  return(wide_stats)
}


plot_sample_qc <- function(so_pre, so_post, sample_id, group.by = "orig.ident") {
  
  # Extract the metadata of the specified sample
  meta_pre <- so_pre@meta.data[so_pre@meta.data[[group.by]] == sample_id, ]
  meta_post <- so_post@meta.data[so_post@meta.data[[group.by]] == sample_id, ]
  
  # Check whether the sample exists.
  if (nrow(meta_pre) == 0) {
    stop("The specified sample does not exist in the object before filtering.")
  }
  if (nrow(meta_post) == 0) {
    warning("The specified sample has no cells in the filtered object, and only the data before filtering will be displayed.")
  }
  
  # Add state label
  meta_pre$Status <- "Pre"
  meta_post$Status <- "Post"
  
  # Merge and select the required indicators.
  common_columns <- intersect(colnames(meta_pre), colnames(meta_post))
  combined <- rbind(meta_pre[, common_columns], meta_post[, common_columns])
  combined <- combined[, c(group.by, "Status", "nCount_RNA", "nFeature_RNA", "percent.mt")]
  
  # Convert growth format to facilitate cover drawing.
  df_long <- combined %>%
    tidyr::pivot_longer(
      cols = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    # Beautification index label
    dplyr::mutate(
      Metric = dplyr::case_when(
        Metric == "nCount_RNA" ~ "nCount",
        Metric == "nFeature_RNA" ~ "nFeature",
        Metric == "percent.mt" ~ "Percent Mito"
      )
    )
  
  # Plot
  p <- ggplot(df_long, aes(x = Status, y = Value, fill = Status)) +
    geom_violin(scale = "width", trim = FALSE, alpha = 0.7) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
    scale_fill_manual(values = c("Pre" = "#4dafc4", "Post" = "#e41a1c")) +
    facet_wrap(~ Metric, scales = "free_y", ncol = 3) +
    labs(
      title = paste("QC Metrics for Sample:", sample_id),
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      text = element_text(family = "Arial", size = 14), 
      legend.position = "none",
      strip.background = element_rect(fill = "lightgray"),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 0, hjust = 0.5)
    )
  
  # If there are no cells after filtration, add a hint.
  if (nrow(meta_post) == 0) {
    p <- p + annotate("text", x = 1.5, y = Inf, 
                      label = "Post-filter: no cells", 
                      vjust = 1.5, hjust = 0.5, color = "red", size = 4)
  }
  
  return(p)
}


dimensional_reduction <- function(
  so, 
  species, 
  dim_for_umap = 20
) {
  #############################
  ####### Normalization #######
  #############################
  {
    so <- Seurat::NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 10000)
  } # End Normalization


  #############################
  ########### PCA #############
  #############################
  {
    so <- Seurat::FindVariableFeatures(so, selection.method = "vst", nfeatures = 3000)
    # top10 <- head(VariableFeatures(so), 10)
    # all.genes <- rownames(so)

    if (species %in% c("Mouse", "mouse")) {
      s_genes <- convertHumanSymbol2Mouse(cc.genes$s.genes)
      g2m_genes <- convertHumanSymbol2Mouse(cc.genes$g2m.genes)
    } else if (species %in% c("Human", "human")) {
      s_genes <- cc.genes$s.genes
      g2m_genes <- cc.genes$g2m.genes
    }
    so <- Seurat::CellCycleScoring(so, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)

    so <- Seurat::ScaleData(so, vars.to.regress = c("S.Score", "G2M.Score"), features = Seurat::VariableFeatures(so))  # very long time
    # so <- ScaleData(so, features = VariableFeatures(so))

    so <- Seurat::RunPCA(so, features = Seurat::VariableFeatures(object = so))
  } # End PCA


  ##############################
  ########### UMAP #############
  ##############################
  {
    so <- Seurat::RunUMAP(
      so,
      reduction.name = "umap",
      reduction = "pca",
      dims = 1:dim_for_umap,
      n.components = 2
    )
  }

  return(so)
}



data_integration <- function(
  so, 
  key_sample, 
  reduction.use = "pca", 
  reduction.save = "harmony"
) {
  so <- harmony:::RunHarmony.Seurat(
    object = so,
    group.by.vars = key_sample,
    reduction.use = reduction.use,
    dims.use = NULL,
    reduction.save = reduction.save,
    project.dim = TRUE)
  return(so)
}


clustering <- function(
  so, 
  reduction.use, 
  clustering.method = "Louvain", 
  dim_for_clustering = 20, 
  resolution = 0.5
) {
  if (clustering.method == "Louvain") {
    algo <- 1
  } else if (clustering.method == "Leiden") {
    reticulate::use_python("/root/miniforge3/bin/python3")
    algo <- 4
  }

  cluster_ident <- glue::glue("{reduction.use}_res.{resolution}")
  so <- Seurat::FindNeighbors(so, reduction = reduction.use, dims = 1:dim_for_clustering) 
  so <- Seurat::FindClusters(so, resolution = resolution, algorithm = algo, cluster.name = cluster_ident)  # 1=Louvain
}


my_cosg <- function(object, groups = "all", assay = "RNA", layer = "data",
    mu = 1, remove_lowly_expressed = TRUE, expressed_pct = 0.1,
    n_genes_user = 100)
{
  ######### huangjl modify
  if (class(object[[assay]]) == "Assay5") {
    object <- SeuratObject::JoinLayers(object)
  }

  genexcell <- Seurat::GetAssayData(
    object = object[[assay]],
    layer = layer)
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

  ##### huangjl modify
  genexcell2 <- as(genexcell, "dgCMatrix")
  rownames(genexcell2) <- rownames(genexcell)
  colnames(genexcell2) <- colnames(genexcell)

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


find_markers <- function(
  so, 
  cluster_ident, 
  assay = "RNA", 
  layer = "data", 
  n_genes = 200
) {
  Seurat::Idents(so) <- cluster_ident
  cosg_res <- my_cosg(
    so, 
    groups="all", 
    assay=assay, 
    layer=layer, 
    mu=1, 
    n_genes_user=n_genes)

  final_markers_df <- data.frame()
  for (cluster in colnames(cosg_res$scores)) {
    cosg_cluster_scores_df <- data.frame(
      gene = cosg_res$names[, cluster], 
      cosgScore = round(cosg_res$scores[, cluster], 3), 
      cluster = cluster
    ) %>% 
    dplyr::mutate(resolution = resolution)

    rownames(cosg_cluster_scores_df) <- NULL

    cosg_cluster_scores_df <- cosg_cluster_scores_df %>%
      dplyr::mutate(rank_in_cluster = 1:nrow(cosg_cluster_scores_df))

    final_markers_df <- rbind(final_markers_df, cosg_cluster_scores_df)
  }
  final_markers_df$cluster <- factor(final_markers_df$cluster, levels = gtools::mixedsort(unique(as.character(final_markers_df$cluster))) %>% as.numeric())

  return(final_markers_df)
}



.map_model_to_deepcellseek <- function (model)
{
    model_mapping <- list(
      `gpt-4o` = list(provider = "OpenAI",
        modelName = "gpt-4o"), 
      `gpt-5` = list(provider = "OpenAI",
        modelName = "gpt-5"), 
      `deepseek-reasoner` = list(provider = "DeepSeek",
        modelName = "deepseek-reasoner"), 
      `deepseek-chat` = list(provider = "DeepSeek",
        modelName = "deepseek-chat"), 
      `claude-3-7-sonnet-20250219` = list(provider = "Claude",
        modelName = "claude-3-7-sonnet-20250219"), 
      `claude-opus-4-1-20250805` = list(provider = "Claude",
        modelName = "claude-opus-4-1-20250805"), 
      `gemini-2.0-flash` = list(provider = "Gemini",
        modelName = "gemini-2.0-flash"), 
      `gemini-2.5-flash` = list(provider = "Gemini",
        modelName = "gemini-2.5-flash"), 
      `kimi-k2-turbo-preview` = list(provider = "Kimi",
        modelName = "kimi-k2-turbo-preview"), 
      `kimi-k2.6` = list(provider = "Kimi",
        modelName = "kimi-k2.6"), 
      `doubao-seed-1-6-250615` = list(provider = "DouBao",
        modelName = "doubao-seed-1-6-250615"))
    if (model %in% names(model_mapping)) {
        return(model_mapping[[model]])
    }
    else {
        cat("\342\232\240\357\270\217 Model", model, "not found in DeepCellSeek mapping\n")
        return(NULL)
    }
}


my_deepcellseek_celltype <- function(
  marker_df, 
  tissuename, 
  species = "Human", 
  model = "gemini-2.0-flash",
  topgenenumber = 10, 
  timeout_seconds = 300)
{
  Sys.setenv(USE_DEEPCELLSEEK_API = "TRUE")
  
  marker_df <- marker_df %>% 
    dplyr::group_by(cluster) %>% 
    dplyr::slice_head(n = topgenenumber) %>% 
    as.data.frame()
  processed_input <- tapply(
    marker_df$gene, 
    list(marker_df$cluster),
    function(i) paste0(i, collapse = ","))

  formatted_clusters <- DeepCellSeek:::format_clusters_for_deepcellseek(processed_input)
  # cat(formatted_clusters)
  model_mapping <- .my_map_model_to_deepcellseek(model)
  if (is.null(model_mapping)) {
      stop("❌ Model not supported: ", model)
  }
  result <- DeepCellSeek:::call_deepcellseek_predict(clusters = formatted_clusters,
      species = species, tissueName = tissuename, model_provider = model_mapping$provider,
      model_name = model_mapping$modelName, annotation_type = 0,
      timeout_seconds = timeout_seconds)
  if (is.null(result)) {
      stop("❌ DeepCellSeek API call failed")
  }
  cat("✅ Cell type annotation completed\n")
  cat("📝 Note: It is recommended to check results for potential AI hallucinations before downstream analysis\n")
  result <- gsub(",$", "", unlist(result))
  result <- sub("^[^a-zA-Z]*([a-zA-Z].*)", "\\1", result)
  if (length(result) == length(processed_input)) {
      names(result) <- names(processed_input)
  }
  return(result)
}


my_deepcellseek_subcelltype <- function(
  marker_df, 
  tissuename, 
  celltypename, 
  species = "Human", 
  model = "gemini-2.0-flash",
  topgenenumber = 10, 
  timeout_seconds = 300)
{
  marker_df <- marker_df %>% 
    dplyr::group_by(cluster) %>% 
    dplyr::slice_head(n = topgenenumber) %>% 
    as.data.frame()
  processed_input <- tapply(
    marker_df$gene, 
    list(marker_df$cluster),
    function(i) paste0(i, collapse = ","))

  formatted_clusters <- DeepCellSeek:::format_clusters_for_deepcellseek(processed_input)
  # cat(formatted_clusters)
  model_mapping <- .map_model_to_deepcellseek(model)
  if (is.null(model_mapping)) {
      stop("❌ Model not supported: ", model)
  }
  result <- DeepCellSeek:::call_deepcellseek_predict(clusters = formatted_clusters,
      species = species, tissueName = tissuename, model_provider = model_mapping$provider,
      model_name = model_mapping$modelName, annotation_type = 1, parent_cell_type = celltypename, 
      timeout_seconds = timeout_seconds)
  if (is.null(result)) {
      stop("❌ DeepCellSeek API call failed")
  }
  cat("✅ Cell type annotation completed\n")
  cat("📝 Note: It is recommended to check results for potential AI hallucinations before downstream analysis\n")
  result <- gsub(",$", "", unlist(result))
  result <- sub("^[^a-zA-Z]*([a-zA-Z].*)", "\\1", result)
  if (length(result) == length(processed_input)) {
      names(result) <- names(processed_input)
  }
  return(result)
}


my_deepcellseek_llm_celltype <- function(
  marker_df, 
  tissuename = NULL, 
  species = "Human", 
  model = "deepseek-reasoner",
  topgenenumber = 10, 
  api_key = NULL)
{
    if (!requireNamespace("glue", quietly = TRUE)) {
        stop("Package 'glue' is required. Please install it with: install.packages('glue')")
    }
    if (!DeepCellSeek:::is_model_supported(model)) {
        stop("\342\235\214 Model not supported: ", model, "\nSupported models: ",
            paste(unlist(DeepCellSeek:::get_supported_models()), collapse = ", "))
    }
    config <- DeepCellSeek:::get_model_config(model)
    if (is.null(api_key)) {
        api_key <- Sys.getenv(config$env_var)
        if (api_key == "") {
            cat("\360\237\223\235 Note:", config$provider, "API key not found: returning the prompt itself.\n")
            API.flag <- 0
        } else {
            cat("\360\237\224\221 Note:", config$provider, "API key found: proceeding with annotation.\n")
            API.flag <- 1
        }
    } else {
        API.flag <- 1
    }


    pv_names <- find_elements(c("pval", "pvalue", "p_val", "p.value", "p.val", "padj", "p_val_adj"), names(marker_df))
    if (length(pv_names) == 0) {  # no pvalue in marker result table
      marker_df <- marker_df %>% 
        dplyr::group_by(cluster) %>% 
        dplyr::slice_head(n = topgenenumber) %>% 
        as.data.frame()
      processed_input <- tapply(
        marker_df$gene, 
        list(marker_df$cluster),
        function(i) paste0(i, collapse = ","))
    } else {
      processed_input <- DeepCellSeek::process_input_data(marker_df, topgenenumber)
    }
    
    
    if (!API.flag) {
        marker_data <- paste0(names(processed_input), ":", unlist(processed_input),
            collapse = "\n")
        message <- glue::glue("Identify cell types of {species} {tissuename} cells using the following markers separately for each row.\nYou MUST use standardized cell type names from the Cell Ontology (CL). If no exact CL term exists, use the most specific CL term available and add descriptive modifiers.\nOnly provide the cell type name. Do not include any numbers or extra annotations before the name. Do not include any explanatory text, introductory phrases, or descriptions.\nIMPORTANT: Return exactly {num_clusters} lines, one for each row.\nSome can be a mixture of multiple cell types.\n\n{marker_data}",
            species = species, tissuename = tissuename, num_clusters = length(processed_input),
            marker_data = marker_data)
        return(message)
    }
    cutnum <- ceiling(length(processed_input)/30)
    if (cutnum > 1) {
        cid <- as.numeric(cut(1:length(processed_input), cutnum))
    } else {
        cid <- rep(1, length(processed_input))
    }
    allres <- sapply(1:cutnum, function(i) {
        id <- which(cid == i)
        retry_count <- 0
        max_retries <- 3
        while (retry_count < max_retries) {
            marker_data <- paste(names(processed_input)[id],
                ":", processed_input[id], collapse = "\n")
            prompt <- glue::glue("Identify cell types of {species} {tissuename} cells using the following markers separately for each row.\nYou MUST use standardized cell type names from the Cell Ontology (CL). If no exact CL term exists, use the most specific CL term available and add descriptive modifiers.\nOnly provide the cell type name. Do not include any numbers or extra annotations before the name. Do not include any explanatory text, introductory phrases, or descriptions.\nIMPORTANT: Return exactly {num_clusters} lines, one for each row.\nSome can be a mixture of multiple cell types.\n\n{marker_data}",
                species = species, tissuename = tissuename, num_clusters = length(id),
                marker_data = marker_data)
            result <- DeepCellSeek:::call_llm_api(model, prompt, temperature = NULL,
                timeout_seconds = 300, api_key = api_key)
            if (!is.null(result)) {
                res <- trimws(unlist(strsplit(result, "\n")))
                res <- res[nzchar(res)]
                if (length(res) == length(id)) {
                  names(res) <- names(processed_input)[id]
                  return(res)
                } else {
                  cat("\342\232\240\357\270\217 Response length mismatch for batch",
                    i, ". Expected:", length(id), "Got:", length(res),
                    "\n")
                  if (retry_count >= max_retries - 1) {
                    valid_results <- min(length(res), length(id))
                    final_res <- rep("Failed to annotate", length(id))
                    if (valid_results > 0) {
                      final_res[1:valid_results] <- res[1:valid_results]
                    }
                    names(final_res) <- names(processed_input)[id]
                    return(final_res)
                  }
                }
            }
            retry_count <- retry_count + 1
            cat("\360\237\224\204 Retrying batch", i, "(attempt",
                retry_count + 1, ")\n")
            Sys.sleep(2)
        }
        cat("\342\235\214 Failed to get proper response for batch",
            i, "after", max_retries, "retries\n")
        res <- rep("Failed to annotate", length(id))
        names(res) <- names(processed_input)[id]
        return(res)
    }, simplify = FALSE)
    cat("\342\234\205 Cell type annotation completed\n")
    cat("\360\237\223\235 Note: It is recommended to check results for potential AI hallucinations before downstream analysis\n")
    result <- gsub(",$", "", unlist(allres))
    result <- sub("^[^a-zA-Z]*([a-zA-Z].*)", "\\1", result)
    return(result)
}







my_deepcellseek_llm_subcelltype <- function(
  marker_df, 
  tissuename = NULL, 
  species = "Human", 
  celltypename = NULL,
  model = "deepseek-reasoner", 
  topgenenumber = 10, 
  api_key = NULL)
{
    if (!requireNamespace("glue", quietly = TRUE)) {
        stop("Package 'glue' is required. Please install it with: install.packages('glue')")
    }
    if (!DeepCellSeek:::is_model_supported(model)) {
        stop("\342\235\214 Model not supported: ", model, "\nSupported models: ",
            paste(unlist(DeepCellSeek:::get_supported_models()), collapse = ", "))
    }
    config <- DeepCellSeek:::get_model_config(model)
    if (is.null(api_key)) {
        api_key <- Sys.getenv(config$env_var)
        if (api_key == "") {
            cat("\360\237\223\235 Note:", config$provider, "API key not found: returning the prompt itself.\n")
            API.flag <- 0
        } else {
            cat("\360\237\224\221 Note:", config$provider, "API key found: proceeding with annotation.\n")
            API.flag <- 1
        }
    } else {
        API.flag <- 1
    }


    pv_names <- find_elements(c("pval", "pvalue", "p_val", "p.value", "p.val", "padj", "p_val_adj"), names(marker_df))
    if (length(pv_names) == 0) {  # no pvalue in marker result table
      marker_df <- marker_df %>% 
        dplyr::group_by(cluster) %>% 
        dplyr::slice_head(n = topgenenumber) %>% 
        as.data.frame()
      processed_input <- tapply(
        marker_df$gene, 
        list(marker_df$cluster),
        function(i) paste0(i, collapse = ","))
    } else {
      processed_input <- DeepCellSeek::process_input_data(marker_df, topgenenumber)
    }


    if (!API.flag) {
        marker_data <- paste0(names(processed_input), ":", unlist(processed_input),
            collapse = "\n")
        message <- glue::glue("Identify detailed cell subtypes for {celltypename} in {species} {tissuename} cells using the following markers, provided separately for each row.\nYou MUST use standardized cell subtype names from the Cell Ontology (CL). If no exact CL term exists, use the most specific CL term available and add descriptive modifiers.\nOnly output the cell subtype name. Do not include any numbers or extra annotations before the name. Do not include any explanatory text, introductory phrases, or descriptions.\nIMPORTANT: Return exactly {num_clusters} lines, one for each row.\nNote: Some rows may represent a mixture of multiple subtypes.\n\n{marker_data}",
            celltypename = celltypename, species = species, tissuename = tissuename,
            num_clusters = length(processed_input), marker_data = marker_data)
        return(message)
    }
    cutnum <- ceiling(length(processed_input)/30)
    if (cutnum > 1) {
        cid <- as.numeric(cut(1:length(processed_input), cutnum))
    } else {
        cid <- rep(1, length(processed_input))
    }
    allres <- sapply(1:cutnum, function(i) {
        id <- which(cid == i)
        retry_count <- 0
        max_retries <- 3
        while (retry_count < max_retries) {
            marker_data <- paste(names(processed_input)[id],
                ":", processed_input[id], collapse = "\n")
            prompt <- glue::glue("Identify detailed cell subtypes for {celltypename} in {species} {tissuename} cells using the following markers, provided separately for each row.\nYou MUST use standardized cell subtype names from the Cell Ontology (CL). If no exact CL term exists, use the most specific CL term available and add descriptive modifiers.\nOnly output the cell subtype name. Do not include any numbers or extra annotations before the name. Do not include any explanatory text, introductory phrases, or descriptions.\nIMPORTANT: Return exactly {num_clusters} lines, one for each row.\nNote: Some rows may represent a mixture of multiple subtypes.\n\n{marker_data}",
                celltypename = celltypename, species = species,
                tissuename = tissuename, num_clusters = length(id),
                marker_data = marker_data)
            result <- DeepCellSeek:::call_llm_api(model, prompt, temperature = NULL,
                timeout_seconds = 300, api_key = api_key)
            if (!is.null(result)) {
                res <- trimws(unlist(strsplit(result, "\n")))
                res <- res[nzchar(res)]
                if (length(res) == length(id)) {
                  names(res) <- names(processed_input)[id]
                  return(res)
                } else {
                  cat("\342\232\240\357\270\217 Response length mismatch for batch",
                    i, ". Expected:", length(id), "Got:", length(res),
                    "\n")
                  if (retry_count >= max_retries - 1) {
                    valid_results <- min(length(res), length(id))
                    final_res <- rep("Failed to annotate", length(id))
                    if (valid_results > 0) {
                      final_res[1:valid_results] <- res[1:valid_results]
                    }
                    names(final_res) <- names(processed_input)[id]
                    return(final_res)
                  }
                }
            }
            retry_count <- retry_count + 1
            cat("\360\237\224\204 Retrying batch", i, "(attempt",
                retry_count + 1, ")\n")
            Sys.sleep(2)
        }
        cat("\342\235\214 Failed to get proper response for batch",
            i, "after", max_retries, "retries\n")
        res <- rep("Failed to annotate", length(id))
        names(res) <- names(processed_input)[id]
        return(res)
    }, simplify = FALSE)
    cat("\342\234\205 Cell subtype annotation completed\n")
    cat("\360\237\223\235 Note: It is recommended to check results for potential AI hallucinations before downstream analysis\n")
    result <- gsub(",$", "", unlist(allres))
    result <- sub("^[^a-zA-Z]*([a-zA-Z].*)", "\\1", result)
    return(result)
}
