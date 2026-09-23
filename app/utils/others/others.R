# 定义判断物种的函数
determine_species <- function(gene_names) {
  # 随机采样100个基因（提高效率）
  set.seed(123) # 保证可重复性
  sampled_genes <- sample(gene_names, size = 100)
  
  # 转换为小鼠基因命名风格（首字母大写）
  mouse_formatted <- sapply(sampled_genes, function(x) {
    paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
  })
  
  # 检查人类基因匹配数（原始格式）
  human_count <- sum(sampled_genes %in% keys(org.Hs.eg.db, "SYMBOL"))
  
  # 检查小鼠基因匹配数（转换后格式）
  mouse_count <- sum(mouse_formatted %in% keys(org.Mm.eg.db, "SYMBOL"))
  
  # 添加线粒体基因辅助判断
  mt_human <- sum(grepl("^MT-", gene_names, ignore.case = FALSE))
  mt_mouse <- sum(grepl("^mt-", gene_names, ignore.case = FALSE))
  
  # 综合判断
  if (mt_human > 0) human_count <- human_count + mt_human*5 # 增加线粒体基因权重
  if (mt_mouse > 0) mouse_count <- mouse_count + mt_mouse*5
  
  # 输出结果
  if (human_count > mouse_count) {
    res <- "Human"
  } else if (mouse_count > human_count) {
    res <- "Mouse"
  } else {
    res <- "Undetermined - Consider manual verification"
  }
  return(res)
}


AnnotationDbi::select(
  org.Mm.eg.db, 
  keys = rownames(mat_10x_mm), 
  columns = c("SYMBOL"), 
  keytype = "ENSEMBL")

clusterProfiler::bitr(c("ENSMUSG00000095019", "ENSMUSG00000095041"), 
  fromType = "ENSEMBL", 
  toType = "SYMBOL", 
  OrgDb = 'org.Mm.eg.db')


calGeneAverageExpression <- function(
  so, 
  gene, 
  group.by, 
  assay = "RNA"
) {
  Seurat::DefaultAssay(so) <- assay
  tmp <- cbind(so@meta.data, Seurat::FetchData(so, vars = c(gene), layer = "data"))
  res <- tmp %>% dplyr::group_by(!!sym(group.by)) %>% dplyr::summarize(exp_mean = mean(!!sym(gene)), exp_median = median(!!sym(gene)))
  return(res)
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
