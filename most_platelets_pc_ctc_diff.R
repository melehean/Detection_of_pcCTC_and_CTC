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

combined_pc_ctc_expression_list <- combined_ctc_pc_ctc_expression_list[,c("brca_pcCTC_2",
                                                                          "hgsoc_pcCTC_1")]
combined_ctc_expression_list <- combined_ctc_pc_ctc_expression_list[,c("hgsoc_CTC_1",
                                                                       "hgsoc_CTC_2",
                                                                       "hgsoc_CTC_3",
                                                                       "hgsoc_CTC_4",
                                                                       "hgsoc_CTC_5")]

ctc_means = apply(combined_ctc_expression_list, 1, mean)
pc_ctc_means = apply(combined_pc_ctc_expression_list, 1, mean)
mean_diff <- abs(ctc_means - pc_ctc_means)
top30_indices <- order(mean_diff, decreasing = TRUE)[1:30]
top30_rows <- names(mean_diff[top30_indices])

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

Heatmap(
  combined_ctc_pc_ctc_expression_list[top30_rows,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

platelets_df <- read.csv("/home/michal_sieczczynski/GUMED/SingleCells_Kamil/merged_platelet_matrix_single_cell_corrected.csv",
                         sep="\t")
rownames(platelets_df) <- platelets_df$Gene_Name

platelets_seurat <- CreateSeuratObject(counts = platelets_df)
platelets_seurat[["percent.mt"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^MT-")
platelets_seurat[["percent.er"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^HB|^GYPC")
platelets_seurat[["percent.leu"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^LYZ|^CD3D|^CD14|^CD19|^CD56|^IGHM|^PTPRC")

platelets_seurat <- subset(platelets_seurat, subset = percent.er == 0 & percent.leu == 0 & nFeature_RNA > 250 &
                             nCount_RNA > 1000 & percent.mt < 10)
platelets_seurat <- NormalizeData(platelets_seurat, normalization.method = "LogNormalize")
platelets_seurat <- FindVariableFeatures(platelets_seurat,
                                         selection.method = "vst",
                                         nfeatures = 2000)
platelets_df <- as.data.frame(platelets_seurat@assays$RNA$data)
common_genes <- intersect(rownames(platelets_df), rownames((combined_ctc_pc_ctc_expression_list)))
platelets_df <- platelets_df[common_genes,]
combined_ctc_pc_ctc_expression_list <- combined_ctc_pc_ctc_expression_list[common_genes,]
combined_pc_ctc_expression_list <- combined_pc_ctc_expression_list[common_genes,]

cancer_platelets_df <- platelets_df[ , grep("OC|BrCa", colnames(platelets_df))] 
control_platelets_df <- platelets_df[ , grep("Ctrl", colnames(platelets_df))]


annotation_cancer_platelets_df <- data.frame(row.names = colnames(cancer_platelets_df))
annotation_cancer_platelets_df$`Cancer Type` <- unlist(lapply(colnames(cancer_platelets_df), function(x){strsplit(x, "_")[[1]][1]}))
annotation_cancer_platelets_df <- annotation_cancer_platelets_df %>%
  mutate(`Cancer Type` = recode(`Cancer Type`,
                                "OC" = "Ovarian Cancer",
                                "BrCa" = "Breast Cancer"))
annotation_cancer_platelets_color <- list(
  `Cancer Type` = c("Ovarian Cancer" = "coral",
                    "Breast Cancer" = "lightskyblue"))

ha_col_platelets <- HeatmapAnnotation(
  df = annotation_cancer_platelets_df,
  col = annotation_cancer_platelets_color
)

pc_ctc_means = apply(combined_pc_ctc_expression_list, 1, mean)
cancer_platelets_means = apply(cancer_platelets_df, 1, mean)
mean_diff <- abs(cancer_platelets_means - pc_ctc_means)
top30_indices <- order(mean_diff, decreasing = TRUE)[1:30]
top30_rows_cancer_platelets <- names(mean_diff[top30_indices])

ht_cancer_platelets_diff <- Heatmap(
  combined_ctc_pc_ctc_expression_list[top30_rows_cancer_platelets,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)
draw(ht_cancer_platelets_diff)

gene_indices <- row_order(ht_cancer_platelets_diff)
cancer_platelets_diff_genes_in_order <- top30_rows_cancer_platelets[gene_indices]

Heatmap(
  cancer_platelets_df[cancer_platelets_diff_genes_in_order,],
  name = "Normalized Expression",
  top_annotation = ha_col_platelets,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)


pc_ctc_means = apply(combined_pc_ctc_expression_list, 1, mean)
control_platelets_means = apply(control_platelets_df, 1, mean)
mean_diff <- abs(control_platelets_means - pc_ctc_means)
top30_indices <- order(mean_diff, decreasing = TRUE)[1:30]
top30_rows_control_platelets <- names(mean_diff[top30_indices])

ht_control_platelets_diff <- Heatmap(
  combined_ctc_pc_ctc_expression_list[top30_rows_control_platelets,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)
draw(ht_control_platelets_diff)

gene_indices <- row_order(ht_control_platelets_diff)
control_platelets_diff_genes_in_order <- top30_rows_control_platelets[gene_indices]

Heatmap(
  cancer_platelets_df[control_platelets_diff_genes_in_order,],
  name = "Normalized Expression",
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

print(setdiff(top30_rows_control_platelets, top30_rows_cancer_platelets))
print(names(pc_ctc_means[top30_rows_cancer_platelets])[pc_ctc_means[top30_rows_cancer_platelets] > cancer_platelets_means[top30_rows_cancer_platelets]])

genes_higher_in_pc_ctc <- print(names(pc_ctc_means[top30_rows_cancer_platelets])[pc_ctc_means[top30_rows_cancer_platelets] > cancer_platelets_means[top30_rows_cancer_platelets]])
print(cancer_platelets_means[genes_higher_in_pc_ctc])
print(pc_ctc_means[genes_higher_in_pc_ctc])

genes_lower_in_pc_ctc <- print(names(pc_ctc_means[top30_rows_cancer_platelets])[pc_ctc_means[top30_rows_cancer_platelets] < cancer_platelets_means[top30_rows_cancer_platelets]])
print(cancer_platelets_means[genes_lower_in_pc_ctc])
print(pc_ctc_means[genes_lower_in_pc_ctc])

