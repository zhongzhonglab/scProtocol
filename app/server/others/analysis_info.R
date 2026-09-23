output[["ui_analysis_info"]] <- renderUI({
	out <- fluidRow(column(12, div(strongTitleHTML("Analysis Information")), align = "center"))
	out <- list(
		out, 
		hr(), 
		fluidRow(
			column(12, 
				uiOutput("general_info")
			), 
			column(12, 
				uiOutput("gene_lists_info")
			)
		)
	)
	
	return(out)
})


output[["general_info"]] <- renderUI({
	txt <- paste0(
		"<strong><u>General</u></strong>", 
		"<ul>", 
		paste0("<li><b>Date of analysis:</b> ", obj[["date_of_analysis"]]), 
		"</ul>", 
		"<ul>", 
		paste0("<li><b>Species:</b> ", obj[["species"]]), 
		"</ul>"
	)
	return(p(HTML(txt)))
})


output[["gene_lists_info"]] <- renderUI({
	txt <- paste0(
		"<strong><u>Gene lists</u></strong>", 
		"<ul>", 
		paste0("<li><b>User input:</b> ", paste0(obj[["genes_user_input"]], collapse = ", ")), 
		"</ul>"
	)
	return(p(HTML(txt)))
})