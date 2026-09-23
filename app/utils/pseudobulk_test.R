library(Seurat)
library(dplyr)
library(ggplot2)


wd <- "/home/data/zzlab_jielong/ShinyApp/CBD-SingleCell/app/"
data_path <- file.path(wd, "datasets/AllData/Biological_System/Urogenital_System/Hypospadias/so_mouse_hypospadias_Nr5a1.qs")

so <- qs::qread(data_path)

# Seurat::Idents(so) <- "celltype_manual_harmony_res.0.5"
# so_sub <- subset(so, idents = "Glanular Mesenchyme (proximal)", invert = FALSE)
# Seurat::Idents(so_sub) <- "Condition"
# markers <- Seurat::FindMarkers(so_sub, ident.1 = "Case", ident.2 = "Control")
# # view results
# head(markers)


test_celltype <- "Preputial Mesenchyme (general)"

# ---------------------------------- Not Pseudobulk --------------------------------------- #

so$celltype.condition <- paste(so$celltype_manual_harmony_res.0.5, so$Condition, sep = "_")
Seurat::Idents(so) <- "celltype.condition"
marker_df <- Seurat::FindMarkers(
	so, 
	ident.1 = glue::glue("{test_celltype}_Case"), 
  ident.2 = glue::glue("{test_celltype}_Control"), 
	verbose = FALSE)
head(marker_df, n = 20)





# ------------------------------ Pseudobulk --------------------------------- #
# pseudobulk the counts based on donor-condition-celltype
so_pseudo <- Seurat::AggregateExpression(so, assays = "RNA", return.seurat = T, group.by = c("Condition", "orig.ident", "celltype_manual_harmony_res.0.5"))

# each 'cell' is a donor-condition-celltype pseudobulk profile
# tail(SeuratObject::Cells(so_pseudo))


so_pseudo$celltype.condition <- paste(so_pseudo$celltype_manual_harmony_res.0.5, so_pseudo$Condition, sep = "_")
Seurat::Idents(so_pseudo) <- "celltype.condition"


marker_bulk_df <- Seurat::FindMarkers(object = so_pseudo, 
                         ident.1 = glue::glue("{test_celltype}_Case"), 
                         ident.2 = glue::glue("{test_celltype}_Control"),
                         test.use = "DESeq2", 
                         min.cells.group = 2)
head(marker_bulk_df, n = 20)


