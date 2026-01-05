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

platelets_df <- read.csv("/home/michal_sieczczynski/GUMED/SingleCells_Kamil/merged_platelet_matrix_single_cell_corrected.csv",
                         sep="\t")
rownames(platelets_df) <- platelets_df$Gene_Name
platelets_df <- platelets_df[ , grep("OC|BrCa", colnames(platelets_df))]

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

hallmark_sets <- msigdbr(species = "Homo sapiens", collection = "H")
reactome_sets <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")

annotation_df$Sample <- ifelse(grepl("hgsoc", annotation_df$Sample), "Ovarian Cancer", "Breast Cancer")
names(annotation_df)[names(annotation_df) == "Sample"] <- "Cancer Type"
annotation_colors$`Cancer Type` <- c("Ovarian Cancer" = "coral",
                                       "Breast Cancer" = "lightskyblue")
annotation_colors$`Platelets Score` <- colorRamp2(c(0,1), c("white", "brown"))

annotation_platelets_df <- data.frame(row.names = colnames(platelets_df))
annotation_platelets_df$`Cancer Type` <- unlist(lapply(colnames(platelets_df), function(x){strsplit(x, "_")[[1]][1]}))
annotation_platelets_df <- annotation_platelets_df %>%
  mutate(`Cancer Type` = recode(`Cancer Type`,
                                "OC" = "Ovarian Cancer",
                                "BrCa" = "Breast Cancer"))
annotation_platelets_color <- list(
  `Cancer Type` = c("Ovarian Cancer" = "coral",
                    "Breast Cancer" = "lightskyblue"))

ha_col_platelets <- HeatmapAnnotation(
  df = annotation_platelets_df,
  col = annotation_platelets_color
)

ha_col <- HeatmapAnnotation(
  df = annotation_df,
  col = annotation_colors
)

width_cm <- 36
height_cm <- 18
width_in <- width_cm / 2.54
height_in <- height_cm / 2.54

### EMT

emt_set <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION") %>%
  pull(gene_symbol)
emt_set <- intersect(emt_set, rownames(combined_ctc_pc_ctc_expression_list))
emt_set <- intersect(emt_set, rownames(platelets_df))

col_expr <- colorRamp2(c(0, 3, 6), c("royalblue", "#FFFACD", "firebrick3"))

ht_pc_ctc_emt <- Heatmap(
  combined_ctc_pc_ctc_expression_list[emt_set,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/emt_pc_ctc_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_emt)
dev.off()

gene_indices <- row_order(ht_pc_ctc_emt)
emt_genes_in_order <- emt_set[gene_indices]

ht_platelets_emt <- Heatmap(
  platelets_df[emt_genes_in_order,],
  name = "Normalized Expression",
  top_annotation = ha_col_platelets,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/emt_platelets_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_platelets_emt)
dev.off()

### Angiogenesis

angiogenesis_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_ANGIOGENESIS") %>%
  pull(gene_symbol)
angiogenesis_genes <- intersect(angiogenesis_genes, rownames(combined_ctc_pc_ctc_expression_list))
angiogenesis_genes <- intersect(angiogenesis_genes, rownames(platelets_df))

col_expr <- colorRamp2(c(0, 3, 6), c("royalblue", "#FFFACD", "firebrick3"))

ht_pc_ctc_angiogenesis <- Heatmap(
  combined_ctc_pc_ctc_expression_list[angiogenesis_genes,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

gene_indices <- row_order(ht_pc_ctc_angiogenesis)
angiogenesis_genes_in_order <- angiogenesis_genes[gene_indices]

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/angiogensis_pc_ctc_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_angiogenesis)
dev.off()

ht_platelets_angiogenesis <- Heatmap(
  platelets_df[angiogenesis_genes_in_order,],
  name = "Normalized Expression",
  top_annotation = ha_col_platelets,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/angiogenesis_platelets_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_platelets_angiogenesis)
dev.off()

### EMO

reactome_extracellular_matrix <- c("ACTB", "PPIB", "SPARC", "TGFB1", "TIMP1",
                                   "ACTG1", "CD47","ITGA2B", "ADAM19", "PRKCA",
                                   "DTNB", "CAST", "SNTG2", "CAPNS1", "ADAM10",
                                   "TRAPPC4", "CD44", "UTRN")
reactome_extracellular_matrix <- intersect(reactome_extracellular_matrix, rownames(combined_ctc_pc_ctc_expression_list))
reactome_extracellular_matrix <- intersect(reactome_extracellular_matrix, rownames(platelets_df))


ht_pc_ctc_emo <- Heatmap(
  combined_ctc_pc_ctc_expression_list[reactome_extracellular_matrix,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

gene_indices <- row_order(ht_pc_ctc_emo)
emo_genes_in_order <- reactome_extracellular_matrix[gene_indices]


png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/emo_pc_ctc_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_emo)
dev.off()

ht_platelets_emo <- Heatmap(
  platelets_df[emo_genes_in_order,],
  name = "Normalized Expression",
  top_annotation = ha_col_platelets,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/emo_platelets_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_platelets_emo)
dev.off()

### Singnaling

platelets_signaling <- c("CAP1", "CFL1", "ENDOD1", "GTPBP2", "TBXA2R", "F2R",
                          "TGFB1", "GP9", "RAB27B", "RAP1B","TIMP1", "GNG11",
                          "PPBP", "TUBA4A", "SRGN", "CD9", "P2RY12", "GNAQ",
                          "VCL", "PF4", "MPIG6B", "PLEK", "TAGLN2", "TLN1"
)
platelets_signaling <- intersect(platelets_signaling, rownames(combined_ctc_pc_ctc_expression_list))
platelets_signaling <- intersect(platelets_signaling, rownames(platelets_df))


ht_pc_ctc_signaling <- Heatmap(
  combined_ctc_pc_ctc_expression_list[platelets_signaling,],
  name = "Normalized Expression",
  top_annotation = ha_col,
  show_column_names = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

gene_indices <- row_order(ht_pc_ctc_signaling)
signaling_genes_in_order <- platelets_signaling[gene_indices]

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/platelets_signaling_pc_ctc_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_pc_ctc_signaling)
dev.off()

ht_platelets_signaling <- Heatmap(
  platelets_df[signaling_genes_in_order,],
  name = "Normalized Expression",
  top_annotation = ha_col_platelets,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  col = col_expr,
  show_row_dend = FALSE,
  rect_gp = gpar(col = "grey80")
)

png("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/pc_ctc_ctc_manuscript_results/platelets_signaling_platelets_heatmap.png", 
    width = width_in, 
    height = height_in, 
    units = "in", 
    res = 300)
draw(ht_platelets_signaling)
dev.off()
