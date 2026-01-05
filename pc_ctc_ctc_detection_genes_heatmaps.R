library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(gridExtra)
library(pheatmap)
library(org.Hs.eg.db)
library(clusterProfiler)
library(UCell)
library(msigdbr)
library(ComplexHeatmap)
library(circlize)

load("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/RDATA/ctc_pcctc_normalized_expression.RData")

literature_epi_genes <- unlist(intersect(literature_epi_genes, rownames(combined_ctc_pc_ctc_expression_list)))
literature_mezyn_genes <- unlist(intersect(literature_mezyn_genes, rownames(combined_ctc_pc_ctc_expression_list)))

oc_specififc_genes = c("CD44", "ALDH1", "SOX2", "ERCC1",
                       "NANOG4", "OCT4", "PIK3A",
                       "IL6", "CXCL1", "CCL20")
oc_specififc_genes <- unlist(intersect(oc_specififc_genes, rownames(combined_ctc_pc_ctc_expression_list)))

pc_ctc_genes <- c("VEGFB", "MYC", "IL33", "TGFB2", "PTGER2", "VEGFA", 
                  "FGF2", "GP1BA", "MMP2", "F2", "PPBP", "ITGB3", "PF4",
                  "GP9", "ITGA2B", "CD63", "SELP","CCL5", "CCL2",
                  "MMP7", "MMP9", "TGFB1",  "PECAM1", "ADGRE5", "SERPINH1")
pc_ctc_genes <- intersect(pc_ctc_genes, rownames(combined_ctc_pc_ctc_expression_list))

gene_used_for_classification <- c(pc_ctc_genes, literature_mezyn_genes,
                                  literature_epi_genes, oc_specififc_genes)

annotation_df$Sample <- ifelse(grepl("hgsoc", annotation_df$Sample), "Ovarian Cancer", "Breast Cancer")
names(annotation_df)[names(annotation_df) == "Sample"] <- "Cancer Type"
annotation_colors$`Cancer Type` <- c("Ovarian Cancer" = "coral",
                                     "Breast Cancer" = "lightskyblue")
annotation_colors$`Platelets Score` <- colorRamp2(c(0,1), c("white", "brown"))

gene_type = data.frame(row.names = gene_used_for_classification)
for(gene in gene_used_for_classification)
{
  if(gene %in% pc_ctc_genes)
  {
    gene_type[gene,"Gene Type"] = "Platelets"
  }
  if(gene %in% oc_specififc_genes)
  {
    gene_type[gene,"Gene Type"] = "OC Specific"
  }
  if(gene %in% literature_epi_genes)
  {
    gene_type[gene,"Gene Type"] = "Epithelial"
  }
  if(gene %in% literature_mezyn_genes)
  {
    gene_type[gene,"Gene Type"] = "Mesenchymal"
  }
}
gene_colors <- list(
  `Gene Type` = c("Mesenchymal" = "deeppink3",
                  "Epithelial" = "lightgreen",
                  "OC Specific" = "orange3",
                  "Platelets" = "brown")
)

ha_row <- rowAnnotation(
  `Gene Type` = gene_type$`Gene Type`,
  col = gene_colors
)

ha_col <- HeatmapAnnotation(
  df = annotation_df,
  col = annotation_colors
)

width_cm <- 36
height_cm <- 18
width_in <- width_cm / 2.54
height_in <- height_cm / 2.54

col_expr <- colorRamp2(c(0, 3, 6), c("royalblue", "#FFFACD", "firebrick3"))

ht_all_classification_genes <- Heatmap(
  combined_ctc_pc_ctc_expression_list[gene_used_for_classification,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  left_annotation = ha_row,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/all_classification_genes_ctc__pc_ctc_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_all_classification_genes)
dev.off()



