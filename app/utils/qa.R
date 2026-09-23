

# ---- Reading Q&A from folder ----
read_faq_dir <- function(dir = "faq") {
  files <- list.files(dir, pattern = "\\.md$", full.names = TRUE)
  if (length(files) == 0) return(list())

  # Sort by numerical prefix in file name (01-, 02-, ...)
  prefix <- as.numeric(sub("^([0-9]+)-.*\\.md$", "\\1", basename(files)))
  ord <- order(prefix, na.last = TRUE)
  files <- files[ord]

  lapply(seq_along(files), function(i) {
    f <- files[i]
    list(
      question = enc2utf8(
        paste0(i, ". ", sub("^[0-9]+-", "", tools::file_path_sans_ext(basename(f))), "?")
      ),
      answer = paste(readLines(f, encoding = "UTF-8", warn = FALSE),
                     collapse = "\n")
    )
  })
}

qa_list <- read_faq_dir("faq")

# ---- Generate a folded card ----
build_faq <- function(qa_list, open_index = 1) {
  items <- lapply(seq_along(qa_list), function(i) {
    qa <- qa_list[[i]]
    html <- markdown::markdownToHTML(
      text = qa$answer,
      fragment.only = TRUE
    )
    html <- gsub(
      "<table>",
      "<table class=\"table table-sm table-bordered table-striped\">",
      html, fixed = TRUE
    )
    bslib::accordion_panel(
      title = qa$question,
      value = paste0("qa_", i), 
      htmltools::HTML(html)
    )
  })

  open <- if (is.null(open_index)) FALSE else paste0("qa_", open_index)
  do.call(bslib::accordion, c(list(open = open), items))
  
}