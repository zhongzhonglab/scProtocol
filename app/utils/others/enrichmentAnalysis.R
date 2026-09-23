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
		if (is.null(enricher_res@result)) {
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
		if (is.null(enricher_res@result)) {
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
		if (is.null(enricher_res@result)) {
  		tmp_list[["MF"]] <- NULL
  	} else {
  		enricher_res@result <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = "MF")
  		tmp_list[["MF"]] <- enricher_res
  	}

  	final_go <- clusterProfiler::merge_result(tmp_list)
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
  	# 	tmp_list[[ont]] <- NULL
  	# } else {
  	# 	tmp_list[[ont]] <- enricher_res@result %>% dplyr::mutate(ONTOLOGY = ont)
  	# }
  	final_go <- enricher_res
  }
  
  # go_res <- dplyr::bind_rows(tmp_list)

  return(final_go)
}


run_GO_clusters <- function(
  markers_df, 
  species = "human", 
  ont = "ALL", 
  p_val_threshold = 0.05, 
  pAdjustMethod = "BH", 
  top_k_markers = 300
) {
  myPrint <- function(txt) {
    message(
      glue::glue(
        paste0("\n\n{format(Sys.time(), '[%Y-%m-%d %H:%M:%S]')} ", txt, "\n")
      )
    )
  }

  if (species == "human" || species == "Human") {
    OrgDb <- "org.Hs.eg.db"
    organism <- "Homo sapiens"
  } else if (species == "mouse" || species == "Mouse") {
    OrgDb <- "org.Mm.eg.db"
    organism <- "Mus musculus"
  }

  go_enrichment_result_list <- list()
  cluster_vec <- markers_df %>% pull(cluster) %>% unique()
  for (cl in cluster_vec) {
    myPrint(cl)
    # enrich.go <- clusterProfiler::enrichGO(
    #   gene = markers_df %>% 
    #    dplyr::filter(cluster == cl) %>% 
    #    # dplyr::filter(p_val_adj < p_val_threshold) %>% 
    #    head(top_k_markers) %>% 
    #    pull(gene), 
    #   OrgDb = OrgDb, 
    #   keyType = "SYMBOL", 
    #   ont = "ALL", 
    #   pAdjustMethod = pAdjustMethod, 
    #   pvalueCutoff = 1, 
    #   qvalueCutoff = 1
    # )
    gene_vec <- markers_df %>% 
       dplyr::filter(cluster == cl) %>% 
       # dplyr::filter(p_val_adj < p_val_threshold) %>% 
       head(top_k_markers) %>% 
       pull(gene)
    enrich.go <- run_GO_1_offline(
    	gene_vec = gene_vec, 
    	species = species, 
    	ont = ont, 
    	pAdjustMethod = pAdjustMethod, 
    	pvalueCutoff = 1, 
	    qvalueCutoff = 1
    )
    if (is.null(enrich.go)) {
    	go_enrichment_result_list[[as.character(cl)]] <- "NULL"
    } else {
    	go_enrichment_result_list[[as.character(cl)]] <- enrich.go
    	# go_enrichment_result_list[[as.character(cl)]] <- enrich.go@result %>% dplyr::mutate(celltype = cl)
    }
  }

  return(go_enrichment_result_list)
}


plot_GO_clusters_dotplot <- function(
  go_res_list, 
	n_term_to_show = 5
) {
	go_enrichment_dotplot_list <- list()
	for (i in 1:length(go_res_list)) {
		cl <- names(go_res_list)[i]
		enrich.go <- go_res_list[[as.character(cl)]]
		# print(enrich.go %>% class())
		if (identical(enrich.go, "NULL")) {
			go_enrichment_dotplot_list[[as.character(cl)]] <- "NULL"
		} else {
			p <- enrichplot::dotplot(
		    enrich.go, 
		    x = "GeneRatio", 
		    color = "p.adjust", #默认参数（x和color可以根据eG里面的内容更改）
		    showCategory = n_term_to_show, 
		    split="ONTOLOGY"
		  ) + 
		  facet_grid(ONTOLOGY~., scale='free')
		  go_enrichment_dotplot_list[[as.character(cl)]] <- p
		}
	}
  return(go_enrichment_dotplot_list)
}


plot_GO_clusters_barplot <- function(
  go_res_list, 
  p_val_threshold = 0.05, 
	n_term_to_show = 5, 
	plot_scheme = 1
) {
	cluster_colors <- custom_colors_list$discrete[1:length(go_res_list)]
	cluster_vec <- gtools::mixedsort(names(go_res_list))

	go_enrichment_barplot_list <- list()
	for (i in 1:length(go_res_list)) {
		cl <- cluster_vec[i]

		if (identical(go_res_list[[as.character(cl)]], "NULL")) {
			go_enrichment_barplot_list[[as.character(cl)]] <- "NULL"
			next
		}

		go_res_table_one_cluster <- go_res_list[[as.character(cl)]]@compareClusterResult
		# print(go_res_table_one_cluster %>% head())
		go_enrichment_barplot_list[[as.character(cl)]] <- list()
		for (ontology in c("BP", "CC", "MF")) {
			plotData <- go_res_table_one_cluster %>% 
		    dplyr::filter(p.adjust < p_val_threshold) %>% 
		    dplyr::filter(ONTOLOGY == ontology) %>% 
		    slice_head(n = n_term_to_show) %>% 
		    dplyr::mutate(cluster = cl) %>% 
		    dplyr::mutate(log10padj = -log10(p.adjust))

		  if (nrow(plotData) == 0) {
	    	go_enrichment_barplot_list[[as.character(cl)]][[ontology]] <- "NULL"
	    	next
	    }

		  plotData[, "Description"] <- factor(plotData[, "Description"], levels = unique(plotData[, "Description"]))

		  if (plot_scheme == 1) {
		  	x_text_size <- 10
		  	y_text_size <- 12
		  	p <- ggplot(plotData, aes(x = log10padj, y = Description)) +
			    # geom_bar(stat = "identity") +
			    geom_col(fill = cluster_colors[match(cl, cluster_vec)]) + 
			    scale_y_discrete(limits = rev) + 
			    labs(
			      x = bquote("-"~Log[10]~"(P value)"), 
			      y = NULL,
			      fill = "",
			      title = glue::glue("{cl}")
			    ) + 
			    theme_bw() + 
			    theme(
					  axis.title.y = element_blank(), 
					  axis.text.x = element_text(angle = 0, hjust = 0.5, size = x_text_size), 
					  axis.text.y = element_text(size = y_text_size),
					  panel.grid.major = element_blank(), 
					  panel.grid.minor = element_blank(), 
					  panel.border = element_blank(), 
					  axis.line = element_line(linewidth = 1),
					  plot.margin = unit(c(1,1,1,1), "cm")
					)

		  } else if (plot_scheme == 2) {
		  	p <- ggplot(plotData, aes(x = Count, y = Description)) +
			    # geom_bar(stat = "identity") +
			    geom_col(fill = cluster_colors[match(cl, cluster_vec)]) + 
			    geom_text(aes(x = 0.0, 
			                  label = Description), 
			                  hjust = -0.005, # 左对齐！
			                  size = 5, 
			                  vjust = 0.5) + 
			    # scale_fill_manual(values = cluster_colors) +
			    labs(
			      x = "Count",
			      y = NULL,
			      fill = "",
			      title = glue::glue("Up-regulated GO_{ontology} Terms of {cl}")
			    ) +
			    theme_bw() +
			    theme(
			      plot.title = element_text(hjust = 0.5, face = "bold"), 
			      axis.text.y = element_blank(),
			      axis.title.y = element_blank(),
			      axis.ticks.y = element_blank(),
			      panel.grid.major = element_blank(),
			      panel.grid.minor = element_blank(), 
			      legend.title = element_blank(),
			      legend.position = "none", 
			      strip.text.x = element_text(
			        size = 12, color = "black", face = "bold"), 
			      strip.text.y = element_text(
			        size = 12, color = "black", face = "bold"), 
			      strip.background.y = element_rect(
			       color="black", fill="white", linewidth=1.5, linetype="solid")
			    ) + 
			    ggplot2::facet_grid(cluster~., switch = "y", scales = "free_y")
		  }
		  
		  go_enrichment_barplot_list[[as.character(cl)]][[ontology]] <- p
		}
	}

	return(go_enrichment_barplot_list)
}

marker_df <- myFindAllMarkers(so, idents = "celltype_manual_harmony_res.0.5", method = "COSG", n_markers_each_cluster = 200)
go_res_list <- run_GO_clusters(marker_df, species = "human", top_k_markers = 50)
plot_list <- plot_GO_clusters_barplot(go_res_list, n_term_to_show = 5)

ont_plot <- "BP"
tmp_plot_list <- list()
cl_vec <- gtools::mixedsort(names(plot_list))
for (i in 1:length(cl_vec)) {
	cl <- cl_vec[i]
	tmp_plot_list[[cl]] <- plot_list[[cl]][[ont_plot]]
}

p <- patchwork::wrap_plots(plotlist = tmp_plot_list, ncol = 3)
ggsave(
  "./Rplots.pdf",
  p,
  height = 6,
  width = 18, 
  dpi = 600
)

















## GO enrichment
{
  p_val_threshold <- 0.05
  top_k_degs <- 100
  abs_log2FC_threshold <- 0.5

  case_degs <- de_genes %>% 
    dplyr::filter(avg_log2FC > abs_log2FC_threshold) %>% 
    dplyr::filter(p_val < p_val_threshold) %>% 
    head(top_k_degs) %>% 
    rownames() # up regulate
  control_degs <- de_genes %>% 
    dplyr::filter(avg_log2FC < -abs_log2FC_threshold) %>% 
    dplyr::filter(p_val < p_val_threshold) %>% 
    head(top_k_degs) %>% 
    rownames() # down regulate

  library(clusterProfiler)
  OrgDb <- "org.Hs.eg.db"
  pAdjustMethod <- "BH"

  enrich.go.case <- run_GO_1_offline(
	  case_degs, 
	  species = "human", 
	  ont = "ALL", 
	  pAdjustMethod = "BH", 
	  pvalueCutoff = 1, 
		qvalueCutoff = 1
	)

	enrich.go.control <- run_GO_1_offline(
	  control_degs, 
	  species = "human", 
	  ont = "ALL", 
	  pAdjustMethod = "BH", 
	  pvalueCutoff = 1, 
		qvalueCutoff = 1
	)



  # enrich.go.case <- enrichGO(
  #   gene = case_degs, 
  #   OrgDb = OrgDb, 
  #   keyType = "SYMBOL", 
  #   ont = "ALL", 
  #   pAdjustMethod = pAdjustMethod, 
  #   pvalueCutoff = 1, 
  #   qvalueCutoff = 1
  # )
  # enrich.go.control <- enrichGO(
  #   gene = control_degs, 
  #   OrgDb = OrgDb, 
  #   keyType = "SYMBOL", 
  #   ont = "ALL", 
  #   pAdjustMethod = pAdjustMethod, 
  #   pvalueCutoff = 1, 
  #   qvalueCutoff = 1
  # )

  ## plot
  {
    go_type <- "BP"  # BP, CC, MF
    case_go_res <- enrich.go.case@compareClusterResult %>% dplyr::filter(ONTOLOGY %in% go_type)
    control_go_res <- enrich.go.control@compareClusterResult %>% dplyr::filter(ONTOLOGY %in% go_type)
    case_go_res <- case_go_res[order(case_go_res$pvalue),]
    control_go_res <- control_go_res[order(control_go_res$pvalue),]
    case_go_res <- head(case_go_res, 8)
    case_go_res$group = 1
    control_go_res <- head(control_go_res, 8)
    control_go_res$group = -1
    dat <- rbind(case_go_res, control_go_res)
    dat$pvalue <- -log10(dat$pvalue)
    dat$pvalue <- dat$pvalue * dat$group
    dat <- dat[order(dat$pvalue, decreasing = F),];
    dat$threshold <- ifelse(dat$pvalue > 0, 'case', 'control')
    dat$Description <- stringr::str_wrap(dat$Description, width = 40)
    dat$Description <- factor(dat$Description, levels = unique(dat$Description))
    #Plot
    mytheme = theme(axis.text.x = element_text(hjust = 0.5,size = 20), 
                    axis.ticks.y = element_blank(),
                    axis.text.y = element_text(size = 20), 
                    axis.title.x = element_text(size = 20), 
                    axis.title.y = element_text(size = 20), 
                    axis.line = element_line(linewidth = 1),
                    plot.margin = unit(c(1,1,1,1), "cm"),
                    plot.title = element_text(hjust = 0.5,size = 22),
                    legend.title = element_text(size = 22), 
                    legend.text = element_text(size = 22), 
                    legend.position = "right",
                    legend.background = element_rect(fill = 'transparent'))
    up_pathway <- length(which(dat$pvalue > 0))
    down_pathway <- length(which(dat$pvalue < 0))
    high <- nrow(dat)

    y_axis_limits <- c(-40, 40)
    y_axis_break <- seq(y_axis_limits[1], y_axis_limits[2], 10)
    # dat$Description <- stringr::str_wrap(dat$Description, width = 40)
    p <- ggplot(data = dat,aes(x = Description,y = pvalue, fill = threshold)) +
          geom_col() +
          #geom_hline(yintercept = c(-2,2),color = 'grey',size = 2,lty = 'dashed') + 
          coord_flip() +
          #geom_text(aes(label = GeneRatio),size =6) + 
          scale_fill_manual(values = c('case' = '#A71981', 'control'='#77C1EC')) +
          labs(x = NULL, y = bquote("-"~Log[10]~"(P value)"), title = paste0("GO Term Enrichment (", go_type, ")")) +
          geom_text(data = dat[1:up_pathway,],aes(x = Description,y = 0.1,label = Description),
					         hjust = 0,color = 'black', size = 3) +
					geom_text(data = dat[(down_pathway +1):high,],aes(x = Description,y = -0.1,label = Description),
					         hjust = 1,color = 'black', size = 3) +
					scale_x_discrete(labels = NULL) +
					scale_y_continuous(expand = expansion(add = c(0.1, 0.1)),
					                  limits = y_axis_limits, 
					                  breaks = y_axis_break, 
					                  labels = abs(y_axis_break)) +
					theme_bw() + mytheme + 
					theme(legend.title = element_blank(),
					     axis.line.y = element_blank(),
					     panel.grid.major = element_blank(),
					     panel.grid.minor = element_blank(),
					     panel.border = element_blank())

    
    # p <- p + geom_text(data = dat[1:up_pathway,],aes(x = Description,y = 0.1,label = Description),
    #                hjust = 0,color = 'black',size = 6) +
    #      geom_text(data = dat[(down_pathway +1):high,],aes(x = Description,y = -0.1,label = Description),
    #                hjust = 1,color = 'black',size = 6) +
    #      scale_x_discrete(labels = NULL) +
    #      scale_y_continuous(expand = expansion(add = c(0.1, 0.1)),
    #                         limits = y_axis_limits, 
    #                         breaks = y_axis_break, 
    #                         labels = abs(y_axis_break)) +
    #      theme_bw() + mytheme + 
    #      theme(legend.title = element_blank(),
    #            axis.line.y = element_blank(),
    #            panel.grid.major = element_blank(),
    #            panel.grid.minor = element_blank(),
    #            panel.border = element_blank())
  }
}

pdf("/home/Rplots2.pdf", width = 14); p; dev.off()