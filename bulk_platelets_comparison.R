library(ComplexHeatmap)
library(circlize)


load("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/RDATA/ctc_pcctc_normalized_expression.RData")
load("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_kod/dgeGenesEnsembl75.RData")

bulk_platelets_data <- read.csv("/home/michal_sieczczynski/GUMED/Cancer_Cell_Data/countsAll_fixed_07_07_23.csv", sep="\t")
bulk_platelets_data <- t(bulk_platelets_data)
rownames(bulk_platelets_data) <- gsub("\\.", "-", rownames(bulk_platelets_data))
bulk_platelets_sample_info <- read.csv("/home/michal_sieczczynski/GUMED/Cancer_Cell_Data/SampleInfo_fixed_08_07_23.csv", sep="\t")
rownames(bulk_platelets_sample_info) <- bulk_platelets_sample_info$id

symbol_genes <- genes[genes$ensembl_gene_id %in% colnames(bulk_platelets_data),"hgnc_symbol"]
colnames(bulk_platelets_data) <- symbol_genes

bulk_platelets_oc_bc_data <- bulk_platelets_data[bulk_platelets_sample_info$GroupAlternative %in% c("Ovarian cancer",
                                                                                                    "Breast cancer"),]
gene_means <- colMeans(bulk_platelets_oc_bc_data)

top30_genes <- names(sort(gene_means, decreasing = TRUE)[1:30])

annotation_df$Sample <- ifelse(grepl("hgsoc", annotation_df$Sample), "Ovarian Cancer", "Breast Cancer")
names(annotation_df)[names(annotation_df) == "Sample"] <- "Cancer Type"
annotation_colors$`Cancer Type` <- c("Ovarian Cancer" = "coral",
                                     "Breast Cancer" = "lightskyblue")
annotation_colors$`Platelets Score` <- colorRamp2(c(0,1), c("white", "brown"))
ha_col <- HeatmapAnnotation(
  df = annotation_df,
  col = annotation_colors
)


width_cm <- 36
height_cm <- 18
width_in <- width_cm / 2.54
height_in <- height_cm / 2.54

col_expr <- colorRamp2(c(0, 3, 6), c("royalblue", "#FFFACD", "firebrick3"))

ht_pc_ctc_top_30 <- Heatmap(
  combined_ctc_pc_ctc_expression_list[top30_genes,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/highest_bulk_platelets_genes.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_top_30)
dev.off()

bottom30_genes <- names(sort(gene_means, decreasing = FALSE)[1:30])
bottom30_genes <- intersect(bottom30_genes, rownames(combined_ctc_pc_ctc_expression_list))

ht_pc_ctc_bottom_30 <- Heatmap(
  combined_ctc_pc_ctc_expression_list[bottom30_genes,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/lowest_bulk_platelets_genes.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_bottom_30)
dev.off()