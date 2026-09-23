# /usr/local/bin/Rscript
library(dplyr)

argv <- commandArgs(trailingOnly = TRUE)
so_path <- argv[1]
group.by <- argv[2] # Specifies the metadata column in the Seurat object used to define groups or clusters for trajectory analysis
start.clus <- argv[3]
reduction <- argv[4]
output_dir <- argv[5]

get_seurat_version <- function(so) {
  version <- so@version %>% as.character()
  version_num <- stringr::str_sub(version, 1, 1)
  if ("layers" %in% slotNames(so@assays$RNA)) {
    return("V5")
  } else {
    return("V4")
  }
}

so <- qs2::qs_read(so_path)
Seurat::Idents(so) <- group.by
if (start.clus %in% c("NULL", "Null", "null")) {
	start.clus <- NULL
}


if (get_seurat_version(so) == "V5") {
	so <- SeuratObject::JoinLayers(so)
}

print(so)
so <- SeuratExtend::RunSlingshot(
	so, 
	group.by = group.by, 
	start.clus = start.clus, 
	reducedDim = toupper(reduction))
sling_df <- so@misc$slingshot[[toupper(reduction)]]$SlingPseudotime

qs2::qs_save(so, file = file.path(output_dir, "so_pseudotime_output.qs2"))
qs2::qs_save(sling_df, file = file.path(output_dir, "pseudotime_df.qs2"))