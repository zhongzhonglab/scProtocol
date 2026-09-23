# https://github.com/saezlab/scell_hfpef/blob/main/analysis/functional_interpretation/differntial_cell_proportions.R

run_proportion_test_permutation <- function(
  so, 
  t, 
  sample_key, 
  group_key, 
  cluster_key, 
  group1_name = "Case", 
  group2_name = "Control") {

  get_null_correct = function(
    t=500, 
    x, 
    clust_col="cellstate", 
    group_col="group", 
    sample_col="orig.ident", 
    seed=4, 
    group1_name = "Case", 
    group2_name = "Control") {

    set.seed(seed)
    
    pb <- txtProgressBar(min = 0, max = t, style = 3)
    res = lapply(1:t, function(i){
      # 1. 复制数据
      x_perm = x
      
      # 2. 关键步骤：随机重排细胞类型标签
      # 这打破了细胞类型与样本/分组的关系
      x_perm[[clust_col]] = sample(x_perm[[clust_col]], replace=FALSE)
      
      # 3. 使用真实的组别和样本ID计算比例差异
      # 注意：这里用的是原始的group_col和sample_col，不是置换的！
      prop = calc_mean_proportions_per_group(
        x_perm, 
        cluster.col = clust_col,
        group.col = group_col,  # 用真实的分组列
        sample.col = sample_col  # 用真实的样本ID列
      )

      # 4. 计算组间差异
      # 假设prop$groupwise包含group、cluster.col、mean.percent列

      df <- prop$samplewise %>%
        # mutate(group= str_replace_all(.data[[colname2]], "[:digit:]", "")) %>%
        # dplyr::group_by(.data[[clust_col]], group) %>%
        dplyr::group_by(.data[[cluster_key]], .data[[group_key]]) %>% 
        dplyr::mutate(m.p = mean(props)) %>%
        dplyr::distinct(.data[[cluster_key]], .data[[group_key]], m.p) %>%
        pivot_wider(names_from = .data[[group_key]], values_from= m.p) %>%
        dplyr::mutate(delta.p = .data[[group1_name]]-.data[[group2_name]])

      setTxtProgressBar(pb, i)

      return(df)

    }) %>% bind_rows()
    
    close(pb)
    return(res)
  }


  get_empirical_p= function(real_props, nulls, clust_col= "cellstate"){

    cells = unique(real_props[[clust_col]])

    pvalue = sapply(cells, function(x){

      # print(x)
      null.cell= nulls %>% dplyr::filter(.data[[clust_col]]==x)

      null.cell= null.cell %>%
        dplyr::summarise(
          mean= mean(delta.p),
          sd= sd(delta.p))

      effect.size = real_props %>% dplyr::filter(.data[[clust_col]]==x) %>% pull(delta.p)
      # print(effect.size)
      #
      # p_emp_inc= length(null.cell$delta.p[null.cell$delta.p>effect.size]) /
      #   length((null.cell$delta.p))
      #
      # p_emp_dec= length(null.cell$delta.p[null.cell$delta.p<effect.size]) /
      #   length((null.cell$delta.p))
      #
      # p= c(p_emp_dec, p_emp_inc)
      # names(p)= c("dec", "inc")
      #
      # return(p)
      #
      # prop.table(table(null.cell$delta.p>effect.size))[2]
      #
      # p_emp_dec= prop.table(table(null.cell$delta.p<effect.size))

      p_1= pnorm(q = abs(effect.size),
                mean = null.cell$mean,
                sd= null.cell$sd,
                lower.tail = F
                )

      p_2= pnorm(q = abs(effect.size),
                mean = null.cell$mean,
                sd= null.cell$sd,
                lower.tail = T
                )
      # print(c(p_1, p_2))
      return(min(c(p_1, p_2)))
    })

    pvalue <- format(pvalue, scientific = TRUE, digits = 6)
    names(pvalue) = cells
    return(data.frame(pvalue))
    # enframe(res, name = "celltype", value= "p.val") %>%
    #   mutate(p.val= unlist(p.val))
  }

  calc_mean_proportions_per_group= function(seu.meta,
                                            cluster.col= "opt_state",
                                            group.col= "group" ,
                                            sample.col= "orig.ident"){

    #get total cell count to scale on:
    total.counts = seu.meta %>% 
      # dplyr::distinct(.data[[sample.col]]) %>% 
      dplyr::group_by(.data[[cluster.col]],
               .data[[sample.col]]) %>%
      dplyr::summarise(n = n(), .groups = "drop")

    total.counts.sample = seu.meta %>% 
      # dplyr::distinct(.data[[sample.col]]) %>% 
      dplyr::group_by( .data[[sample.col]]) %>%
      dplyr::summarise(n.sample = n(), .groups = "drop")

    merged.counts = total.counts %>% 
      left_join(total.counts.sample) %>%
      dplyr::mutate(props = n/n.sample) %>%
      left_join(seu.meta %>% dplyr::distinct(.data[[group.col]],
                                      .data[[sample.col]]))


    merged.counts.sum= merged.counts %>%
      dplyr::group_by( .data[[group.col]],
                .data[[cluster.col]],) %>%
      dplyr::summarise(mean.percent = mean(props),
                median.percent = median(props), .groups = "drop")


    return(list("samplewise"= merged.counts,
                "groupwise"= merged.counts.sum))
  }


  calc_median_proportions_per_group= function(seu.meta,
                                            cluster.col= "opt_state",
                                            group.col= "group" ,
                                            sample.col= "orig.ident"){

    #get total cell count to scale on:
    total.counts= seu.meta%>%
      dplyr::group_by(.data[[cluster.col]],
               .data[[sample.col]]) %>%
      dplyr::summarise(n = n())

    total.counts.sample= seu.meta%>%
      dplyr::group_by( .data[[sample.col]]) %>%
      dplyr::summarise(n.sample = n())

    merged.counts= total.counts %>% left_join(total.counts.sample) %>%
      mutate(props= n/n.sample) %>%
      left_join(seu.meta %>% distinct(.data[[group.col]],
                                      .data[[sample.col]]))


    merged.counts.sum= merged.counts %>%
      dplyr::group_by( .data[[group.col]],
                .data[[cluster.col]],) %>%
      dplyr::summarise(median.percent = median(props))


    return(list("samplewise"= merged.counts,
                "groupwise"= merged.counts.sum))
  }


  test_normality= function(nulls, cluster_key){
    nulls <- as.data.frame(nulls)
    celltype = unique(nulls$cluster_key)
    ps = map(celltype, function(x){
      df = nulls%>% dplyr::filter(cluster_key==x)
      test.r = shapiro.test(df$delta.p)
      test.r$p.value
    })
    if(all(ps>0.05)){
      message("all nulls passed")
    }else{
      message("some distributions are not normal")
      return(ps)
      }
  }


  meta_seu <- so@meta.data

  # sample_key <- "sample"
  # group_key <- "Condition"
  # cluster_key <- "celltype_harmony_predicted_markers"

  nulls = get_null_correct(
    t = t, 
    x = meta_seu, 
    clust_col=cluster_key, 
    group_col=group_key, 
    sample_col=sample_key, 
    seed=4, 
    group1_name=group1_name, 
    group2_name=group2_name)

  ## get real observed proportions
  real_prop = calc_mean_proportions_per_group(meta_seu, cluster.col=cluster_key, group.col=group_key, sample.col=sample_key)

  real_prop2 = real_prop$groupwise %>%
    dplyr::distinct(.data[[cluster_key]], .data[[group_key]], mean.percent) %>%
    pivot_wider(names_from = .data[[group_key]], values_from = mean.percent) %>%
    dplyr::mutate(delta.p = .data[[group1_name]] - .data[[group2_name]])

  ## calculate p-val per cell type
  test_normality(nulls)
  ps = get_empirical_p(real_prop = real_prop2, nulls = nulls, clust_col = cluster_key)

  res <- real_prop2 %>% as.data.frame() %>% dplyr::mutate(pvalue = as.numeric(ps$pvalue))
  return(res)
}


plot_proportion_test_permutation <- function(
  proportion_test_res, 
  group_name = "Group", 
  group1_color = "#E15759", 
  group2_color = "#4E79A7") {
  celltype_key <- colnames(proportion_test_res)[1]
  group_vec <- colnames(proportion_test_res)[2:3]
  mycolor <- setNames(c(group1_color, group2_color), group_vec)
  plotData <- reshape2::melt(
    proportion_test_res, 
    id.vars = colnames(proportion_test_res), 
    measure.vars = group_vec, 
    variable.name = group_name, 
    value.name = "mean_percent")

  # 添加星号
  plotData$p_label <- ifelse(plotData$pvalue < 0.001, "*", "")
  # plotData$p_label <- ifelse(plotData$pvalue < 0.001, "***",
  #                               ifelse(plotData$pvalue < 0.01, "**",
  #                                      ifelse(plotData$pvalue < 0.05, "*", "")))
  # plotData$p_label <- ifelse(plotData$pvalue > 0 & plotData$pvalue < 0.001, "***",
  #                               ifelse(plotData$pvalue > 0 & plotData$pvalue < 0.01, "**",
  #                                      ifelse(plotData$pvalue > 0 & plotData$pvalue < 0.05, "*", "")))

  # 确定每个细胞类型的最大y值用于放置星号
  max_vals <- plotData %>%
    dplyr::group_by(!!sym(celltype_key)) %>%
    dplyr::summarise(max_y = max(mean_percent)) %>%
    # 添加p_label（每个细胞类型只需要一个）
    left_join(
      plotData %>% 
        dplyr::select(!!sym(celltype_key), p_label) %>% 
        dplyr::distinct(),
      by = celltype_key
    )

  # 绘制图形
  p <- ggplot(plotData, aes(x = !!sym(celltype_key), y = mean_percent, fill = !!sym(group_name))) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    # 添加显著性标记
    geom_text(data = max_vals, 
              aes(x = !!sym(celltype_key), y = max_y + 0.010, label = p_label),
              inherit.aes = FALSE,  # 关键参数：不继承主图层的aes
              size = 4, vjust = 0) +
    scale_fill_manual(values = mycolor) +
    labs(
      title = glue::glue("Cell Type Proportions in {group_vec[1]} vs {group_vec[2]}"),
      x = NULL,
      y = "Mean Proportion",
      fill = group_name
    ) +
    theme_bw() +
    theme(
      plot.margin = unit(c(1,1,1,1), "cm"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "right"
    )
  return(p)
}