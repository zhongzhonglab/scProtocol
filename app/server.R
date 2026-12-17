shinyServer(function(input, output, session) {
	obj <- reactiveValues() # we work with this data!

	rv_db_version <- reactiveVal(0)

	obj[["input_data_path"]] <- NULL
	obj[["so_raw"]] <- NULL
	obj[["so_filter"]] <- NULL
	obj[["species"]] <- NULL

	initinalize_obj <- function(obj) {
		obj[["df_add_new_attribute"]] <- NULL
		obj[["plot_object_qc_metrics"]] <- NULL
		obj[["df_qc_stat"]] <- NULL
		obj[["so_qc"]] <- NULL
		
		obj[["nonlinear_dimensional_reduction_selected"]] <- NULL
		obj[["num_dims_selected_ndr"]] <- NULL

		obj[["df_markers_list"]] <- list()
		obj[["plot_object_cell_dimplot_clustering"]] <- NULL
		obj[["plot_object_cluster_markers_list"]] <- list()
		obj[["plot_object_marker_dotplot"]] <- NULL
		obj[["df_cluster_markers_celltype"]] <- list()
		obj[["plot_object_gene_expression_violinplot"]] <- NULL
		obj[["plot_object_gene_expression_featureplot"]] <- NULL

		obj[["so_deg"]] <- NULL
		obj[["so_pseudobulk"]] <- NULL
		obj[["deg_method_selected"]] <- NULL
		obj[["deg_df"]] <- NULL
		obj[["run_deg_flag"]] <- FALSE
		obj[["run_Enrichment_flag"]] <- FALSE
		obj[["plot_object_deg_scatter_plot"]] <- NULL
		obj[["plot_object_deg_violin_plot"]] <- NULL
		obj[["deg_go_res_list"]] <- NULL
		obj[["deg_kegg_res_list"]] <- NULL
		obj[["df_deg_go_enrichment"]] <- NULL
		obj[["df_deg_kegg_enrichment"]] <- NULL
		obj[["plot_object_deg_enrichment_plot_go"]] <- NULL
		obj[["plot_object_deg_enrichment_plot_kegg"]] <- NULL

		obj[["infercnv_output_file"]] <- NULL
	}
	
	initinalize_obj(obj)
	source("./server/basic_analysis.R", local = TRUE)
	source("./server/gene_expression.R", local = TRUE)
	source("./server/deg.R", local = TRUE)
	source("./server/infercnv.R", local = TRUE)

})