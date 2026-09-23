#!/usr/bin/env Rscript
# Pseudobulk DE -> per-sample expression bar plot (mean +/- SD + jitter + p-value bracket)
suppressMessages({
  library(Seurat)
  library(edgeR)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
gene <- if (length(args) >= 1) args[1] else "Fkbp5"

ds_path <- "/home/data/zzlab_jielong/ShinyApp/CBD-SingleCell/app/datasets/AllData/Biological_System/Urogenital_System/Hypospadias/so_mouse_hypospadias_Nr5a1.qs"
ct      <- "Glanular Mesenchyme (proximal)"

cat("[1/4] Loading data ...\n")
so <- qs::qread(ds_path)

cat("[2/4] Pseudobulk aggregation ...\n")
so_p <- Seurat::AggregateExpression(so, assays = "RNA", return.seurat = TRUE,
                                    group.by = c("Condition", "orig.ident", "celltype_manual_harmony_res.0.5"))

sub    <- so_p[, so_p$celltype_manual_harmony_res.0.5 == ct]
counts <- as.matrix(GetAssayData(sub, assay = "RNA", layer = "counts"))
cond   <- sub$Condition

lib_size <- colSums(counts)
cpm      <- t(t(counts) / lib_size) * 1e6

if (!(gene %in% rownames(cpm))) stop("Gene ", gene, " not in rownames(counts)")
pb <- cpm[gene, ]
df <- data.frame(Sample = names(pb),
                Condition = factor(ifelse(cond == "Case", "Case", "Control"),
                                   levels = c("Case", "Control")),
                Expression = as.numeric(pb))
cat("\nPseudobulk CPM values:\n"); print(df, row.names = FALSE)

grp <- factor(cond, levels = c("Control", "Case"))
y   <- DGEList(counts = counts, group = grp)
y   <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
y   <- calcNormFactors(y)
y   <- estimateDisp(y, model.matrix(~ grp))
et  <- exactTest(y)
res <- topTags(et, n = Inf)$table
if (!(gene %in% rownames(res))) stop("Gene ", gene, " dropped by filterByExpr")
pval <- res[gene, "PValue"]; fdr <- res[gene, "FDR"]; lfc <- res[gene, "logFC"]
cat(sprintf("\n%s  p=%.4g  FDR=%.4g  logFC=%.3f\n", gene, pval, fdr, lfc))

write.csv(df,  "/tmp/pseudobulk/expression_Fkbp5.csv", row.names = FALSE)
write.csv(res, "/tmp/pseudobulk/edger_results.csv")

# Mean +/- SD per group (manual to avoid Hmisc dependency)
df_sum <- do.call(rbind, lapply(levels(df$Condition), function(cond) {
  vals <- df$Expression[df$Condition == cond]
  data.frame(Condition = factor(cond, levels = levels(df$Condition)),
             mean = mean(vals), sd = sd(vals))
}))
cat("\nGroup summary:\n"); print(df_sum, row.names = FALSE)

cat("[3/4] Plotting ...\n")
set.seed(1)
y_top_err <- max(df_sum$mean + df_sum$sd)
y_brk <- y_top_err * 1.10
y_top <- y_top_err * 1.20

p <- ggplot() +
  geom_col(data = df_sum,
           aes(x = Condition, y = mean, fill = Condition),
           width = 0.6, color = "black", linewidth = 0.4) +
  geom_errorbar(data = df_sum,
                aes(x = Condition, ymin = mean - sd, ymax = mean + sd),
                width = 0.15, linewidth = 0.4) +
  geom_point(data = df, aes(x = Condition, y = Expression),
             position = position_jitter(width = 0.12, seed = 1),
             size = 2.8, shape = 21, fill = "white",
             color = "black", stroke = 0.4) +
  scale_fill_manual(values = c("Case" = "gray70", "Control" = "darkgreen")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  annotate("segment", x = 1, xend = 2, y = y_brk, yend = y_brk, linewidth = 0.4) +
  annotate("segment", x = 1, xend = 1, y = y_brk, yend = y_brk - y_top_err * 0.04, linewidth = 0.4) +
  annotate("segment", x = 2, xend = 2, y = y_brk, yend = y_brk - y_top_err * 0.04, linewidth = 0.4) +
  annotate("text", x = 1.5, y = y_top, label = if (pval < 1e-4) sprintf("p = %.2e", pval) else sprintf("p = %.4f", pval), size = 5) +
  labs(x = NULL, y = "Expression (CPM)", title = gene) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "italic"),
        axis.line = element_line(linewidth = 0.5, color = "black"),
        axis.ticks = element_line(linewidth = 0.5, color = "black"))

cat("[4/4] Saving outputs ...\n")
ggsave("/tmp/pseudobulk/plot_Fkbp5.png", p, width = 4, height = 5, dpi = 200)
ggsave("/tmp/pseudobulk/plot_Fkbp5.pdf", p, width = 4, height = 5)
cat("Done.\n")
