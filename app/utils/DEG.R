
plot_DEG_1 <- function(
  deg_df, 
  p_val_threshold = 0.05, 
  logFC_threshold = 1, 
  point_size = 2, 
  point_size_label = 3, 
  # label大小
  label_size = 4, 
  #自定义颜色：
  up_color = "#EB4232", 
  down_color = "#2DB2EB", 
  n_up_label = 5, 
  n_down_label = 5, 
  xlabel = "log2(FC)", 
  ylabel = "Percentage Difference", 
  title = ""
) {
  #根据阈值添加上下调分组标签：
  deg_df$group <- dplyr::case_when(
    deg_df$avg_log2FC > logFC_threshold & deg_df$p_val < p_val_threshold ~ "up",
    deg_df$avg_log2FC < -logFC_threshold & deg_df$p_val < p_val_threshold ~ "down",
    TRUE ~ 'non-sig'
  )
  
  #转换为因子，指定绘图顺序；
  deg_df[, "-log10p"] <- -log10(deg_df$p_val) #新增-log10p列
  deg_df$group <- factor(deg_df$group, levels = c("up","down","non-sig"))
  
  #增加百分比差值的列
  deg_df[, "pct_diff"] <- deg_df[, 3] - deg_df[, 4]
  
  
  #自定义主题：
  mycol <- c(up_color, down_color,"#d8d8d8")
  mytheme <- ggplot2::theme_classic() +
    theme(
      text = element_text(family = "Arial"), 
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.margin = margin(15,5.5,5.5,5.5), 
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  deg_df <- deg_df %>% tibble::rownames_to_column(var = "gene")
  up <- dplyr::filter(deg_df, deg_df$avg_log2FC > logFC_threshold & pct_diff > 0 & p_val < p_val_threshold) %>% 
    dplyr::distinct(gene, .keep_all = T) %>% 
    dplyr::arrange(desc(pct_diff)) %>% 
    dplyr::slice_max(n = n_up_label, pct_diff)
  
  down <- dplyr::filter(deg_df, deg_df$avg_log2FC < -logFC_threshold & pct_diff < 0 & p_val < p_val_threshold) %>% 
    dplyr::distinct(gene, .keep_all = T) %>% 
    dplyr::arrange(pct_diff) %>% 
    dplyr::slice_min(n = n_down_label, pct_diff)


  if (nrow(up) == 0 || nrow(down) == 0) {
    stop("No up-regulated or down-regulated genes. Recommend to adjust parameters (such as logFC_threshold).")
  }
  
  deg_df[, "group2"] <- dplyr::case_when(
    deg_df[, "gene"] %in% up[, "gene"] ~ "up",
    deg_df[, "gene"] %in% down[, "gene"] ~ "down", 
    TRUE ~ "other"
  )
  deg_df[, "group2"] <- factor(deg_df[, "group2"], levels = c("up","down","other"))
  
  xlimit_right_label <- ceiling(max(up$avg_log2FC))
  xlimit_left_label <- floor(min(down$avg_log2FC))
  offset_value <- 1
  
  p1 <- ggplot(data = deg_df,
    aes(x = avg_log2FC, y = pct_diff, color = group2)) + #建立映射
    geom_point(size = point_size) + #绘制散点
    scale_colour_manual(name = "", values = alpha(mycol, 0.7)) + #自定义散点颜色
    scale_x_continuous(
      limits = c(xlimit_left_label - offset_value, xlimit_right_label + offset_value), 
      breaks = seq(xlimit_left_label - offset_value, xlimit_right_label + offset_value, by = 2)) + #x轴限制
    # scale_y_continuous(
    #   expand = expansion(add = c(1, 0)), 
    #   limits = c(0, ceiling(max(df[, "-log10p"]))), 
    #   breaks = seq(0, ceiling(max(df[, "-log10p"])), by = 10)) + #y轴限制
    # geom_hline(yintercept = -log10(p_val_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #水平阈值线
    geom_vline(xintercept = c(-logFC_threshold, logFC_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #垂直阈值线
    mytheme
    #个性化调整：对齐目标标签
  p2 <- p1 +
    geom_point(data = up,
    aes(x = avg_log2FC, y = pct_diff), color = up_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = up,
      aes(x = avg_log2FC, y = pct_diff, label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_right_label - up$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 0 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p2 + 
    geom_point(data = down,
    aes(x = avg_log2FC, y = pct_diff), color = down_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = down,
      aes(x = avg_log2FC, y = pct_diff, label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_left_label - down$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 1 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p + xlab(xlabel) + ylab(ylabel) + ggtitle(title)
  
  return(p)
}


plot_DEG_1_pseudobulk <- function(
  deg_df, 
  p_val_threshold = 0.05, 
  logFC_threshold = 1, 
  point_size = 2, 
  point_size_label = 3, 
  # label大小
  label_size = 4, 
  #自定义颜色：
  up_color = "#EB4232", 
  down_color = "#2DB2EB", 
  n_up_label = 5, 
  n_down_label = 5, 
  xlabel = "log2(FC)", 
  ylabel = "P Value", 
  title = ""
) {
  #根据阈值添加上下调分组标签：
  deg_df$group <- dplyr::case_when(
    deg_df$avg_log2FC > logFC_threshold & deg_df$p_val < p_val_threshold ~ "up",
    deg_df$avg_log2FC < -logFC_threshold & deg_df$p_val < p_val_threshold ~ "down",
    TRUE ~ 'non-sig'
  )
  
  #转换为因子，指定绘图顺序；
  deg_df[, "-log10p"] <- -log10(deg_df$p_val) #新增-log10p列
  deg_df$group <- factor(deg_df$group, levels = c("up","down","non-sig"))
  
  
  #自定义主题：
  mycol <- c(up_color, down_color,"#d8d8d8")
  mytheme <- ggplot2::theme_classic() +
    theme(
      text = element_text(family = "Arial"), 
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.margin = margin(15,5.5,5.5,5.5), 
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  deg_df <- deg_df %>% tibble::rownames_to_column(var = "gene")
  up <- dplyr::filter(deg_df, deg_df$avg_log2FC > logFC_threshold & p_val < p_val_threshold) %>% 
    dplyr::distinct(gene, .keep_all = T) %>%
    dplyr::slice_min(n = n_up_label, p_val)
  
  down <- dplyr::filter(deg_df, deg_df$avg_log2FC < -logFC_threshold & p_val < p_val_threshold) %>% 
    dplyr::distinct(gene, .keep_all = T) %>%
    dplyr::slice_min(n = n_down_label, p_val)


  if (nrow(up) == 0 || nrow(down) == 0) {
    stop("No up-regulated or down-regulated genes. Recommend to adjust parameters (such as logFC_threshold).")
  }
  
  deg_df[, "group2"] <- dplyr::case_when(
    deg_df[, "gene"] %in% up[, "gene"] ~ "up",
    deg_df[, "gene"] %in% down[, "gene"] ~ "down", 
    TRUE ~ "other"
  )
  deg_df[, "group2"] <- factor(deg_df[, "group2"], levels = c("up","down","other"))
  
  xlimit_right_label <- ceiling(max(up$avg_log2FC))
  xlimit_left_label <- floor(min(down$avg_log2FC))
  offset_value <- 1
  
  p1 <- ggplot(data = deg_df,
    aes(x = avg_log2FC, y = p_val, color = group2)) + #建立映射
    geom_point(size = point_size) + #绘制散点
    scale_colour_manual(name = "", values = alpha(mycol, 0.7)) + #自定义散点颜色
    scale_x_continuous(
      limits = c(xlimit_left_label - offset_value, xlimit_right_label + offset_value), 
      breaks = seq(xlimit_left_label - offset_value, xlimit_right_label + offset_value, by = 2)) + #x轴限制
    # scale_y_continuous(
    #   expand = expansion(add = c(1, 0)), 
    #   limits = c(0, ceiling(max(df[, "-log10p"]))), 
    #   breaks = seq(0, ceiling(max(df[, "-log10p"])), by = 10)) + #y轴限制
    # geom_hline(yintercept = -log10(p_val_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #水平阈值线
    geom_vline(xintercept = c(-logFC_threshold, logFC_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #垂直阈值线
    mytheme
    #个性化调整：对齐目标标签
  p2 <- p1 +
    geom_point(data = up,
    aes(x = avg_log2FC, y = p_val), color = up_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = up,
      aes(x = avg_log2FC, y = p_val, label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_right_label - up$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 0 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p2 + 
    geom_point(data = down,
    aes(x = avg_log2FC, y = p_val), color = down_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = down,
      aes(x = avg_log2FC, y = p_val, label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_left_label - down$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 1 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p + xlab(xlabel) + ylab(ylabel) + ggtitle(title)
  
  return(p)
}



plot_DEG_1_test <- function(
  deg_df, 
  gene_vec, 
  p_val_threshold = 0.05, 
  logFC_threshold = 1, 
  group1_name = "pct.1", 
  group2_name = "pct.2", 
  point_size = 2, 
  point_size_label = 3, 
  # label大小
  label_size = 4, 
  #自定义颜色：
  up_color = "#EB4232", 
  down_color = "#2DB2EB", 
  n_up_label = 5, 
  n_down_label = 5, 
  xlabel = "log2(FC)", 
  ylabel = "Percentage Difference"
) {
  #根据阈值添加上下调分组标签：
  deg_df$group <- dplyr::case_when(
    deg_df$avg_log2FC > logFC_threshold & deg_df$p_val < p_val_threshold ~ "up",
    deg_df$avg_log2FC < -logFC_threshold & deg_df$p_val < p_val_threshold ~ "down",
    TRUE ~ 'non-sig'
  )
  
  #转换为因子，指定绘图顺序；
  deg_df[, "-log10p"] <- -log10(deg_df$p_val) #新增-log10p列
  deg_df$group <- factor(deg_df$group, levels = c("up","down","non-sig"))
  
  #增加百分比差值的列
  deg_df[, "pct_diff"] <- deg_df[, group1_name] - deg_df[, group2_name]
  
  
  #自定义主题：
  mycol <- c(up_color, down_color, "#d8d8d8")
  mytheme <- ggplot2::theme_classic() +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.margin = margin(15,5.5,5.5,5.5)
    )
  
  deg_df <- deg_df %>% tibble::rownames_to_column(var = "gene")

  offset_value <- 1
  
  p1 <- ggplot(data = deg_df,
    aes(x = avg_log2FC, y = pct_diff, color = group)) + #建立映射
    geom_point(size = point_size) + #绘制散点
    scale_colour_manual(name = "", values = alpha(mycol, 0.7)) + #自定义散点颜色
    # scale_x_continuous(
    #   limits = c(xlimit_left_label - offset_value, xlimit_right_label + offset_value), 
    #   breaks = seq(xlimit_left_label - offset_value, xlimit_right_label + offset_value, by = 2)) + #x轴限制
    # scale_y_continuous(
    #   expand = expansion(add = c(1, 0)), 
    #   limits = c(0, ceiling(max(df[, "-log10p"]))), 
    #   breaks = seq(0, ceiling(max(df[, "-log10p"])), by = 10)) + #y轴限制
    # geom_hline(yintercept = -log10(p_val_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #水平阈值线
    geom_vline(xintercept = c(-logFC_threshold, logFC_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #垂直阈值线
    mytheme
    #个性化调整：对齐目标标签

  
  focus_df <- deg_df %>% dplyr::filter(gene %in% gene_vec)
  focus_df[, "color"] <- dplyr::case_when(
    focus_df[, "group"] == "up" ~ up_color,
    focus_df[, "group"] == "down" ~ down_color, 
    TRUE ~ "#d8d8d8"
  )

  up <- focus_df %>% dplyr::filter(group == "up")
  down <- focus_df %>% dplyr::filter(group == "down")

  if (nrow(up) > 0) {
    color <- up_color
    xlimit_right_label <- ceiling(max(deg_df$avg_log2FC))
    p1 <- p1 +
      geom_point(
        data = up,
        aes(x = avg_log2FC, y = pct_diff), 
        color = color, 
        size = point_size_label, 
        alpha = 0.2) +
      ggrepel::geom_text_repel(
        data = up,
        aes(x = avg_log2FC, y = pct_diff, label = gene),
        seed = 233,
        size = label_size,
        color = 'black',
        min.segment.length = 0,
        force = 2,
        force_pull = 2,
        box.padding = 0.1,
        max.overlaps = Inf,
        segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
        segment.color = 'black', #线段颜色
        segment.alpha = 0.5, #线段不透明度
        nudge_x = xlimit_right_label - up$avg_log2FC, #标签x轴起始位置调整
        direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
        hjust = 0 #对齐标签：0右对齐，1左对齐，0.5居中
      )
  }

  if (nrow(down) > 0) {
    color <- down_color
    xlimit_left_label <- floor(min(deg_df$avg_log2FC))
    p1 <- p1 +
      geom_point(
        data = down,
        aes(x = avg_log2FC, y = pct_diff), 
        color = color, 
        size = point_size_label, 
        alpha = 0.2) +
      ggrepel::geom_text_repel(
        data = down,
        aes(x = avg_log2FC, y = pct_diff, label = gene),
        seed = 233,
        size = label_size,
        color = 'black',
        min.segment.length = 0,
        force = 2,
        force_pull = 2,
        box.padding = 0.1,
        max.overlaps = Inf,
        segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
        segment.color = 'black', #线段颜色
        segment.alpha = 0.5, #线段不透明度
        nudge_x = xlimit_left_label - down$avg_log2FC, #标签x轴起始位置调整
        direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
        hjust = 0 #对齐标签：0右对齐，1左对齐，0.5居中
      )
  }

  p <- p1 + xlab(xlabel) + ylab(ylabel) + 
    theme(
      plot.margin = unit(c(1,1,1,1), "cm")
    )
  
  return(p)
}







plot_DEG_2 <- function(
  deg_df, 
  p_val_threshold = 0.05, 
  logFC_threshold = 1, 
  point_size = 2, 
  point_size_label = 3, 
  # label大小
  label_size = 4, 
  #自定义颜色：
  up_color = "#EB4232", 
  down_color = "#2DB2EB", 
  n_up_label = 5, 
  n_down_label = 5, 
  xlabel = "log2(FC)", 
  ylabel = "-log10(P)"
) {
  #根据阈值添加上下调分组标签：
  deg_df$group <- dplyr::case_when(
    deg_df$avg_log2FC > logFC_threshold & deg_df$p_val < p_val_threshold ~ "up",
    deg_df$avg_log2FC < -logFC_threshold & deg_df$p_val < p_val_threshold ~ "down",
    TRUE ~ 'non-sig'
  )
  
  #转换为因子，指定绘图顺序；
  deg_df[, "-log10p"] <- -log10(deg_df$p_val) #新增-log10p列
  deg_df$group <- factor(deg_df$group, levels = c("up","down","non-sig"))

  # 把Inf改为-log10(1e-400)
  deg_df[, "-log10p"][is.infinite(deg_df[, "-log10p"])] <- -log10(1e-323)
  
  #增加百分比差值的列
  # deg_df[, "pct_diff"] <- deg_df[, "pct.1"] - deg_df[, "pct.2"]
  
  
  #自定义主题：
  mycol <- c(up_color, down_color,"#d8d8d8")
  mytheme <- ggplot2::theme_classic() +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.margin = margin(15,5.5,5.5,5.5)
    )
  
  deg_df2 <- deg_df %>% tibble::rownames_to_column(var = "gene")
  up <- dplyr::filter(deg_df2, group %in% c("up")) %>% 
    dplyr::distinct(gene, .keep_all = T) %>% 
    dplyr::arrange(desc(!!sym("-log10p")), desc(avg_log2FC)) %>% 
    head(n_up_label)
    # dplyr::slice_max(n = n_up_label, !!sym("-log10p"))
  
  down <- dplyr::filter(deg_df2, group %in% c("down")) %>% 
    dplyr::distinct(gene, .keep_all = T) %>% 
    dplyr::arrange(desc(!!sym("-log10p")), avg_log2FC) %>% 
    head(n_down_label)
    # dplyr::slice_max(n = n_down_label, !!sym("-log10p"))

  print(up)
  print(down)

  if (nrow(up) == 0 || nrow(down) == 0) {
    stop("No up-regulated or down-regulated genes. Recommend to adjust parameters (such as logFC_threshold).")
  }
  
  deg_df2[, "group2"] <- dplyr::case_when(
    deg_df2[, "gene"] %in% up[, "gene"] ~ "up",
    deg_df2[, "gene"] %in% down[, "gene"] ~ "down", 
    TRUE ~ "non-sig"
  )
  deg_df2[, "group2"] <- factor(deg_df2[, "group2"], levels = c("up","down","non-sig"))
  
  xlimit_right_label <- ceiling(max(up$avg_log2FC))
  xlimit_left_label <- floor(min(down$avg_log2FC))
  offset_value <- 1
  
  p1 <- ggplot(data = deg_df2,
    aes(x = avg_log2FC, y = !!sym("-log10p"), color = group2)) + #建立映射
    geom_point(size = point_size) + #绘制散点
    scale_colour_manual(name = "", values = alpha(mycol, 0.7)) + #自定义散点颜色
    scale_x_continuous(
      limits = c(xlimit_left_label - offset_value, xlimit_right_label + offset_value), 
      breaks = seq(xlimit_left_label - offset_value, xlimit_right_label + offset_value, by = 2)) + #x轴限制
    # scale_y_continuous(
    #   expand = expansion(add = c(1, 0)), 
    #   limits = c(0, ceiling(max(df[, "-log10p"]))), 
    #   breaks = seq(0, ceiling(max(df[, "-log10p"])), by = 10)) + #y轴限制
    geom_hline(yintercept = -log10(p_val_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #水平阈值线
    geom_vline(xintercept = c(-logFC_threshold, logFC_threshold),linewidth = 0.7,color = "black",lty = "dashed") + #垂直阈值线
    mytheme
    #个性化调整：对齐目标标签
  p2 <- p1 +
    geom_point(data = up,
    aes(x = avg_log2FC, y = !!sym("-log10p")), color = up_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = up,
      aes(x = avg_log2FC, y = !!sym("-log10p"), label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_right_label - up$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 0 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p2 + 
    geom_point(data = down,
    aes(x = avg_log2FC, y = !!sym("-log10p")), color = down_color, size = point_size_label, alpha = 0.2) +
    ggrepel::geom_text_repel(
      data = down,
      aes(x = avg_log2FC, y = !!sym("-log10p"), label = gene),
      seed = 233,
      size = label_size,
      color = 'black',
      min.segment.length = 0,
      force = 2,
      force_pull = 2,
      box.padding = 0.1,
      max.overlaps = Inf,
      segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
      segment.color = 'black', #线段颜色
      segment.alpha = 0.5, #线段不透明度
      nudge_x = xlimit_left_label - down$avg_log2FC, #标签x轴起始位置调整
      direction = "y", #按y轴调整标签位置方向，若想水平对齐则为x
      hjust = 1 #对齐标签：0右对齐，1左对齐，0.5居中
    )
  p <- p + xlab(xlabel) + ylab(ylabel)
  
  return(p)
}












my_read_gmt <- function(gmtfile) {
  x <- readLines(gmtfile)
  y <- strsplit(x, "\t")
  names(y) <- vapply(y, function(y) y[1], character(1))

  res_gene <- lapply(y, "[", -c(1:2))
  ont2gene <- stack(res_gene)
  ont2gene <- ont2gene[, c("ind", "values")]
  colnames(ont2gene) <- c("term", "gene")

  res_name <- lapply(y, "[", c(2))
  ont2name <- stack(res_name)
  ont2name <- ont2name[, c("ind", "values")]
  colnames(ont2name) <- c("term", "name")

  return(list(ont2gene = ont2gene, ont2name = ont2name))
}


my_read_gmt_kegg <- function(gmtfile) {
  x <- readLines(gmtfile)
  y <- strsplit(x, "\t") # list

  for (i in 1:length(y)) {
    v <- y[[i]]
    s <- v[1]
    pathway_id <- stringr::str_split(s, pattern = "_")[[1]][1]
    pathway_name <- stringr::str_split(s, pattern = "_")[[1]][-1] %>% paste0(collapse = " ")
    v[1] <- pathway_id
    v[2] <- pathway_name
    y[[i]] <- v
  }

  names(y) <- vapply(y, function(y) y[1], character(1))

  res_gene <- lapply(y, "[", -c(1:2))
  ont2gene <- stack(res_gene)
  ont2gene <- ont2gene[, c("ind", "values")]
  colnames(ont2gene) <- c("term", "gene")

  res_name <- lapply(y, "[", c(2))
  ont2name <- stack(res_name)
  ont2name <- ont2name[, c("ind", "values")]
  colnames(ont2name) <- c("term", "name")

  return(list(ont2gene = ont2gene, ont2name = ont2name))
}


run_GO_1_offline <- function(
  gene_vec, 
  species = "human", 
  ont = "ALL", 
  pAdjustMethod = "BH", 
  pvalueCutoff = 1, 
  qvalueCutoff = 1
) {

  if (species %in% c("human", "Human")) {
    organism <- "hsapiens"
  } else if (species %in% c("mouse", "Mouse")) {
    organism <- "mmusculus"
  }

  tmp_list <- list()
  if (ont == "ALL") {
    gmt <- my_read_gmt(gmtfile = glue::glue("extdata/gprofiler/{organism}.GO_BP.name.gmt"))
    enricher_res <- clusterProfiler::enricher(
      gene = gene_vec, 
      TERM2GENE = gmt$ont2gene, 
      TERM2NAME = gmt$ont2name, 
      pAdjustMethod = pAdjustMethod, 
      pvalueCutoff = pvalueCutoff, 
      qvalueCutoff = qvalueCutoff
    )
    if (is.null(enricher_res)) {
      tmp_list[["BP"]] <- NULL
    } else {
      enricher_res@result <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = "BP")
      tmp_list[["BP"]] <- enricher_res
    }

    gmt <- my_read_gmt(gmtfile = glue::glue("extdata/gprofiler/{organism}.GO_CC.name.gmt"))
    enricher_res <- clusterProfiler::enricher(
      gene = gene_vec, 
      TERM2GENE = gmt$ont2gene, 
      TERM2NAME = gmt$ont2name, 
      pAdjustMethod = pAdjustMethod, 
      pvalueCutoff = pvalueCutoff, 
      qvalueCutoff = qvalueCutoff
    )
    if (is.null(enricher_res)) {
      tmp_list[["CC"]] <- NULL
    } else {
      enricher_res@result <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = "CC")
      tmp_list[["CC"]] <- enricher_res
    }

    gmt <- my_read_gmt(gmtfile = glue::glue("extdata/gprofiler/{organism}.GO_MF.name.gmt"))
    enricher_res <- clusterProfiler::enricher(
      gene = gene_vec, 
      TERM2GENE = gmt$ont2gene, 
      TERM2NAME = gmt$ont2name, 
      pAdjustMethod = pAdjustMethod, 
      pvalueCutoff = pvalueCutoff, 
      qvalueCutoff = qvalueCutoff
    )
    if (is.null(enricher_res)) {
      tmp_list[["MF"]] <- NULL
    } else {
      enricher_res@result <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = "MF")
      tmp_list[["MF"]] <- enricher_res
    }

    if (length(tmp_list) == 0) {
      final_go <- NULL
    } else {
      final_go <- clusterProfiler::merge_result(tmp_list)
    }
  } else {
    gmt <- my_read_gmt(gmtfile = glue::glue("extdata/gprofiler/{organism}.GO_{ont}.name.gmt"))
    enricher_res <- clusterProfiler::enricher(
      gene = gene_vec, 
      TERM2GENE = gmt$ont2gene, 
      TERM2NAME = gmt$ont2name, 
      pAdjustMethod = pAdjustMethod, 
      pvalueCutoff = pvalueCutoff, 
      qvalueCutoff = qvalueCutoff
    )
    # if (is.null(enricher_res@result)) {
    #   tmp_list[[ont]] <- NULL
    # } else {
    #   tmp_list[[ont]] <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = ont)
    # }
    final_go <- enricher_res
  }
  
  # go_res <- dplyr::bind_rows(tmp_list)

  return(final_go)
}


run_KEGG_1_offline <- function(
  gene_vec, 
  species = "human", 
  pAdjustMethod = "BH", 
  pvalueCutoff = 1, 
  qvalueCutoff = 1
) {
  
  if (species %in% c("human", "Human")) {
    OrgDb <- "org.Hs.eg.db"
  } else if (species %in% c("mouse", "Mouse")) {
    OrgDb <- "org.Mm.eg.db"
  }

  entrezid <- try(clusterProfiler::bitr(
    gene_vec, 
    fromType="SYMBOL", 
    toType="ENTREZID", 
    OrgDb=OrgDb))

  if (class(entrezid) == "try-error") {
    return(NULL)
  }

  # enrich.kegg <- clusterProfiler::enrichKEGG(
  #   gene = entrezid$ENTREZID, 
  #   organism = organism, 
  #   pAdjustMethod = pAdjustMethod, 
  #   pvalueCutoff = 1, 
  #   qvalueCutoff = 1)

  gmt <- my_read_gmt_kegg(gmtfile = glue::glue("extdata/EnrichmentBrowser/{tolower(species)}_KEGG_geneset.gmt"))
  kegg_res <- clusterProfiler::enricher(
    gene = entrezid$ENTREZID, 
    TERM2GENE = gmt$ont2gene, 
    TERM2NAME = gmt$ont2name, 
    pAdjustMethod = pAdjustMethod, 
    pvalueCutoff = pvalueCutoff, 
    qvalueCutoff = qvalueCutoff
  )

  if (is.null(kegg_res)) {
    return(kegg_res)
  }
  
  kegg_res <- clusterProfiler::setReadable(kegg_res, OrgDb = OrgDb, keyType = "ENTREZID")
  return(kegg_res)
}


plot_GO_2 <- function(
  go_res, 
  # species = "human", 
  go_type = "BP",   # BP, CC, MF
  # p_val_threshold = 0.05, 
  # top_k_degs = 300, 
  # logFC_threshold = 0.5, 
  n_term_to_show = 8, 
  axis_text_size = 16, 
  group1_name = "g1", 
  group2_name = "g2", 
  group1_color = "#EB4232", 
  group2_color = "#2DB2EB"
) {

  plotData <- go_res %>% 
    dplyr::filter(ONTOLOGY %in% go_type) %>% 
    dplyr::group_by(group) %>% 
    dplyr::slice_head(n = n_term_to_show) %>% 
    as.data.frame()
  plotData[, "id"] <- 1:nrow(plotData) %>% as.character()
  plotData <- plotData[rev(seq_len(nrow(plotData))), ]   # 反转行顺序
  plotData$id <- factor(plotData$id, levels = plotData$id)   # 按新行序设置水平
  # plotData <- plotData %>% dplyr::filter(id %in% setdiff(plotData$ID, plotData$ID[duplicated(plotData$ID)]))
  # plotData[, "Description"] <- factor(plotData[, "Description"], levels = plotData[, "Description"])
  # print(plotData)

  # Plot
  mytheme = theme(
    text = element_text(family = "Arial"),
    axis.text.x = element_text(hjust = 0.5, size = axis_text_size), 
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = axis_text_size), 
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.line = element_line(linewidth = 1),
    plot.margin = unit(c(1,1,1,1), "cm"),
    plot.title = element_text(hjust = 0.5,size =  22),
    legend.title = element_text(size = 22), 
    legend.text = element_text(size = 22), 
    legend.position = "right",
    legend.background = element_rect(fill = 'transparent')
  )

  p <- ggplot(data = plotData, aes(x = id, y = pvalue10, fill = group)) +
    geom_col() + 
    scale_x_discrete(labels = plotData[, "Description"]) + 
    coord_flip() +
    scale_fill_manual(
      name="", 
      labels = c(group1_name, group2_name), 
      values = setNames(c(group1_color, group2_color), c(group1_name, group2_name))) +
    labs(x = NULL, y = bquote("-"~Log[10]~"(P value)"), title = paste0(glue::glue("GO({go_type}) Enrichment"))) + 
    mytheme

  return(p)
}



plot_KEGG_2 <- function(
  kegg_res, 
  n_term_to_show = 8, 
  axis_text_size = 16, 
  group1_name = "g1", 
  group2_name = "g2", 
  group1_color = "#EB4232", 
  group2_color = "#2DB2EB"
) {

  plotData <- kegg_res %>% 
    dplyr::group_by(group) %>% 
    dplyr::slice_head(n = n_term_to_show) %>% 
    as.data.frame()
  plotData[, "id"] <- 1:nrow(plotData) %>% as.character()
  plotData <- plotData[rev(seq_len(nrow(plotData))), ]   # 反转行顺序
  plotData$id <- factor(plotData$id, levels = plotData$id)   # 按新行序设置水平
  # plotData <- plotData %>% dplyr::filter(id %in% setdiff(plotData$ID, plotData$ID[duplicated(plotData$ID)]))
  # plotData[, "Description"] <- factor(plotData[, "Description"], levels = plotData[, "Description"])
  # print(plotData)

  # Plot
  mytheme = theme(
    text = element_text(family = "Arial"), 
    axis.text.x = element_text(hjust = 0.5, size = axis_text_size), 
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = axis_text_size), 
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.line = element_line(linewidth = 1),
    plot.margin = unit(c(1,1,1,1), "cm"),
    plot.title = element_text(hjust = 0.5,size =  22),
    legend.title = element_text(size = 22), 
    legend.text = element_text(size = 22), 
    legend.position = "right",
    legend.background = element_rect(fill = 'transparent'))

  p <- ggplot(data = plotData, aes(x = id, y = pvalue10, fill = group)) +
    geom_col() + 
    scale_x_discrete(labels = plotData[, "Description"]) + 
    coord_flip() +
    scale_fill_manual(
      name="", 
      labels = c(group1_name, group2_name), 
      values = setNames(c(group1_color, group2_color), c(group1_name, group2_name))) +
    labs(x = NULL, y = bquote("-"~Log[10]~"(P value)"), title = paste0(glue::glue("KEGG Enrichment"))) + 
    mytheme

  return(p)
}