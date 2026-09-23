output[["ui_about"]] <- renderUI({
	out <- fluidRow(column(12, div(strongTitleHTML("About CBD-SingleCell")), align = "center"))
	out <- list(
		out, 
		hr(), 
		fluidRow(
			column(12, 
			  # myBox(
				#   title = "Info of CBD-SingleCell", 
				#   closable = FALSE, 
				#   status = "primary", 
				#   solidHeader = FALSE, 
				#   width = 12, 
				#   height = NULL, 
				#   collapsible = FALSE,
				#   collapsed = FALSE, 
				#   sidebar = NULL, 
				#   content = "This is some text!"
				# ), 
				# br(), 
				myBox(
				  title = "Contact Us", 
				  closable = FALSE, 
				  status = "primary", 
				  solidHeader = FALSE, 
				  width = 12, 
				  height = NULL, 
				  collapsible = FALSE,
				  collapsed = FALSE, 
				  sidebar = NULL, 
				  content = fluidRow(
		      	column(6, 
		      		p(HTML("<strong>We are committed to maintaining and strengthening this website to ensure continuous data updating and functional stability. 
		      			If you have any questions or suggestions, please feel free to contact us. Your comments are valuable to us.</strong>"), style = "font-size: 16px;"), 
		      		br(), 
		      		p(icon("user"), HTML("<strong>Contact:</strong> Dr. Jielong Huang, Dr. Zhongzhong Chen")), 
		      		br(), 
		      		p(icon("envelope"), HTML("<strong>Email:</strong> 793259242@qq.com, zhongzhongchen@aliyun.com")), 
		      		br(), 
		      		p(icon("map-marker-alt"), HTML("<strong>Address:</strong> No.293 Zengcheng Avenue, Qingyan Community, Lihu Street, Zengcheng District, Guangzhou, China"))
		      	), 
		      	column(6, 
		      		img(src = "images/map.png", width = "100%")
		      	)
		      )
				)
			)
		)
	)

	return(out)
	
})