library(data.table)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(ggplot2)
library(ggrepel)
library(remotes)
library(scTenifoldKnk)


run_scTenifoldKnk <- function(
	so, 
	nfeatures = 3000, 
	gene_KO
) {
	count <- Seurat::GetAssayData(so, layer = "counts")
	x <- Seurat::VariableFeatures(so, nfeatures = nfeatures)
	

	if ((gene_KO %in% x) == FALSE) {
		print(glue::glue("{gene_KO} is not in variable features."))
		x <- c(gene_KO, x)
	}

  count <- count[x, ]
	result <- scTenifoldKnk::scTenifoldKnk(
	  countMatrix = count, 
	  gKO = gene_KO, #需要敲除的基因
	  qc_mtThreshold = 0.1, 
	  qc_minLSize = 1000, 
	  nc_lambda = 0, 
	  nc_nNet = 10, 
	  nc_nCells = 500, 
	  nc_nComp = 3, 
	  nc_scaleScores = TRUE, 
	  nc_symmetric = FALSE, 
	  nc_q = 0.9, 
	  td_K = 3, 
	  td_maxIter = 1000, 
	  td_maxError = 1e-05, 
	  td_nDecimal = 3, 
	  ma_nDim = 2)
	return(result)
}


##### Main ######
so_chondrocytes <- qs::qread("~/data/human_mandible/so_human_mandible_chondrocytes_3v3.qs")
Seurat::Idents(so_chondrocytes) <- "Condition"
so_chondrocytes_control <- subset(so_chondrocytes, idents = c("Control"), invert = FALSE)

gene_KO <- "CEBPD"
nfeatures <- 3000

result <- run_scTenifoldKnk(so_chondrocytes_control, nfeatures=nfeatures, gene_KO = gene_KO)

save(result, file = glue::glue("~/huangjl/Projects/HumanMandible/outputs/allSample/VirtualKO/{gene_KO}_KOresult.RData"))

print("Finished.")


######################################### Plot ##########################################
top_genes <- head(result$diffRegulation[order(-result$diffRegulation$FC), ], 20)
top_genes = top_genes[-1,]

p <- top_genes %>% 
  mutate(gene = fct_reorder(gene, FC)) %>% # 按 FC 排序
  ggplot(aes(x = gene, y = FC, fill = FC)) + 
  geom_col(width = 0.7, show.legend = FALSE) + # 柱状图，柱宽0.7
  coord_flip() + 
  geom_text(aes(label = round(FC, 1)), hjust = -0.15, size = 3.6, color = "grey20") + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + 
  scale_fill_gradient(low = "#9ecae1", high = "#08519c") + 
  labs(
  	title = "Top 20 Differentially Regulated Genes", 
  	subtitle = paste0("Ranked by fold change (n = ", nrow(top_genes), ")"), 
  	x = NULL, 
  	y = "Fold Change (FC)"  ) + 
  theme_minimal(base_size = 13) + 
  theme(
  	panel.grid.minor = element_blank(), 
  	panel.grid.major.y = element_blank(), 
  	axis.text.y = element_text(face = "bold"), 
  	plot.title = element_text(face = "bold", size = 16), 
  	plot.subtitle = element_text(color = "grey40"))
p





so <- so_chondrocytes_control
count <- Seurat::GetAssayData(so, layer = "counts")
x <- Seurat::VariableFeatures(so, nfeatures = nfeatures)
count <- count[x, ]
countMatrix = count 
gKO = gene_KO #需要敲除的基因
qc_mtThreshold = 0.1 
qc_minLSize = 1000 
nc_lambda = 0 
nc_nNet = 10 
nc_nCells = 500 
nc_nComp = 3 
nc_scaleScores = TRUE 
nc_symmetric = FALSE 
nc_q = 0.9 
td_K = 3 
td_maxIter = 1000 
td_maxError = 1e-05 
td_nDecimal = 3 
ma_nDim = 2



> scTenifoldKnk::scTenifoldKnk
function (countMatrix, gKO = NULL, qc_mtThreshold = 0.1, qc_minLSize = 1000,
    nc_lambda = 0, nc_nNet = 10, nc_nCells = 500, nc_nComp = 3,
    nc_scaleScores = TRUE, nc_symmetric = FALSE, nc_q = 0.9,
    td_K = 3, td_maxIter = 1000, td_maxError = 1e-05, td_nDecimal = 3,
    ma_nDim = 2)
{
    countMatrix <- scTenifoldKnk:::scQC(countMatrix, mtThreshold = qc_mtThreshold,
        minLSize = qc_minLSize)
    if (ncol(countMatrix) > 500) {
        countMatrix <- countMatrix[rowMeans(countMatrix != 0) >=
            0.05, ]
    } else {
        countMatrix[rowSums(countMatrix != 0) >= 25, ]
    }
    WT <- scTenifoldNet::makeNetworks(X = countMatrix, q = nc_q,
        nNet = nc_nNet, nCells = nc_nCells, scaleScores = nc_scaleScores,
        symmetric = nc_symmetric, nComp = nc_nComp)
    WT <- scTenifoldNet::tensorDecomposition(xList = WT, K = td_K,
        maxError = td_maxError, maxIter = td_maxIter, nDecimal = td_nDecimal)
    WT <- WT$X
    WT <- scTenifoldKnk:::strictDirection(WT, lambda = nc_lambda)
    WT <- as.matrix(WT)
    diag(WT) <- 0
    WT <- t(WT)
    KO <- WT
    KO[gKO, ] <- 0
    MA <- scTenifoldKnk:::manifoldAlignment(WT, KO, d = ma_nDim)
    DR <- scTenifoldKnk:::dRegulation(MA, gKO)
    outputList <- list()
    outputList$tensorNetworks$WT <- Matrix(WT)
    outputList$tensorNetworks$KO <- Matrix(KO)
    outputList$manifoldAlignment <- MA
    outputList$diffRegulation <- DR
    return(outputList)
}
