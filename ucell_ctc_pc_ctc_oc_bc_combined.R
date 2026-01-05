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

source("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/ucell_ctc_pc_ctc_oc_bc_combined_functions.R")

path <- "/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/SINGLE_CELL_DATA/"
catalogs <- list.dirs(path, full.names = TRUE)

oc_control_seurat_object_list <- list()
hgsoc_seurat_object_list <- list()

id_mapping_path <- "/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/ID_MAPPING_corrected.csv"
id_mapping <- read.csv(id_mapping_path)
trim_whitespace <- function(x) gsub("^\\s+|\\s+$", "", x)
id_mapping[] <- lapply(id_mapping, function(x) {
  if(is.factor(x)) {
    as.factor(trim_whitespace(as.character(x)))
  } else {
    trim_whitespace(x)
  }
})

ctrl_samples <- id_mapping[id_mapping["Class"] == "CTRL", "Library.ID"]
hgsoc_sampels <- id_mapping[id_mapping["Class"] == "HGSOC", "Library.ID"]
hgsoc_sampels <- gsub("\\s+", "", hgsoc_sampels)
ctrl_samples <- gsub("\\s+", "", ctrl_samples)
ctrl_samples <- ctrl_samples[ctrl_samples != "SC16_16AS"]

# Wczytanie plikow z raka jajnika
for (catalog in catalogs)
{
  if (grepl("filtered_feature_bc_matrix", catalog)) 
  {
    data <- Read10X(data.dir = catalog)
    
    sample_name <- gsub(".*/(SC[^/]+)/.*", "\\1", catalog)
    
    seurat_object <- CreateSeuratObject(counts = data)
    if(sample_name %in% ctrl_samples)
    {
      simplied_sample_name <- id_mapping[id_mapping$Library.ID == sample_name,"Simplified.ID"]
      oc_control_seurat_object_list[[simplied_sample_name]] <- seurat_object
    }
    if(sample_name %in% hgsoc_sampels)
    {
      simplied_sample_name <- id_mapping[id_mapping$Library.ID == sample_name,"Simplified.ID"]
      hgsoc_seurat_object_list[[simplied_sample_name]] <- seurat_object
    }
  }
}

bc_dir <- "/home/michal_sieczczynski/GUMED/Single_cell_breast_fixed-20250120T083349Z-001/"
catalogs <- list.dirs(bc_dir, full.names = TRUE)

brca_seurat_object_list <- list()
ctrl_seurat_object_list <- list()
brca_count <- 1
ctrl_count <- 1

for(dir_name in catalogs)
{
  if(grepl("filtered_feature_bc_matrix", dir_name))
  {
    if(grepl("BC", dir_name))
    {
      print(dir_name)
      data <- Read10X(data.dir = dir_name)
      seurat_object <- CreateSeuratObject(counts = data)
      sample_name <- paste0("brca_", brca_count)
      brca_seurat_object_list[[sample_name]] <- seurat_object
      brca_count <- brca_count + 1
    }
    if(grepl("CTRL", dir_name) && !grepl("SC", dir_name))
    {
      data <- Read10X(data.dir = dir_name)
      seurat_object <- CreateSeuratObject(counts = data)
      sample_name <- paste0("ctrl_", ctrl_count)
      ctrl_seurat_object_list[[sample_name]] <- seurat_object
      ctrl_count <- ctrl_count + 1
    }
  }
}

brca_seurat_object_list <- brca_seurat_object_list[-11]
#ctrl_seurat_object_list <- ctrl_seurat_object_list[-3]

oc_control_seurat_object_list <- c(ctrl_seurat_object_list, oc_control_seurat_object_list)
rm(ctrl_seurat_object_list)

rm(harmonized_seurat)
rm(seurat_merged)
rm(data)
rm(seurat_list)
rm(seurat_object)
rm(seurat_obj)

cell_colors = list("B cells" = "#00C097", "CD8 T cells" = "#F8766D", "NK cells" = "#FF61C9", "Macrophages" = "#EF7F49", "Monocytes" = "#00BCD8", 
                   "CD4 T cells" = "#A3A500", "Regulatory T cells" = "#00B0F6" ,"Fibroblast" = "#D89000", "CD4 Memory T cells" = "#619CFF",
                   "Platelets" = "#E76BF3", "Dendritic cells" = "#B983FF", "Epithelial CTC" = "#72B000",
                   "Neutrophils" = "#00A7FF", "pc.CTC" = "#FF62BC", "CD16 Monocytes" = "#00BD5F",
                   "CD8 B cells" = "#00BD5F", "Memory B cells" = "#6BB100", "Mezenchymal CTC" = "#E7861B")

# epi_ctc_wbc_diff <- read.csv("/home/michal_sieczczynski/GUMED/CTC-Detection/epi_ctc_wbc_diff.csv", header=TRUE, row.names = "X")
# epi_ctc_wbc_diff <- epi_ctc_wbc_diff[1:100, ]
# epi_ctc_wbc_diff <- epi_ctc_wbc_diff[epi_ctc_wbc_diff$cancer.diff > 0.5, ]
# epi_genes_to_check_list <- rownames(epi_ctc_wbc_diff)
# 
# mezyn_ctc_wbc_diff <- read.csv("/home/michal_sieczczynski/GUMED/CTC-Detection/mezyn_ctc_wbc_diff.csv", header=TRUE, row.names = "X")
# mezyn_ctc_wbc_diff <- mezyn_ctc_wbc_diff[1:100, ]
# mezyn_ctc_wbc_diff <- mezyn_ctc_wbc_diff[mezyn_ctc_wbc_diff$cancer.diff > 0.5, ]
# mezyn_genes_to_check_list <- rownames(mezyn_ctc_wbc_diff)

mesenchymal_ctc_pbmc_diff_genes <- read.csv("/home/michal_sieczczynski/GUMED/CTC_public_datasets/mesenchymal_ctc_pbmc_diff_genes.csv", row.names = 2)
mesenchymal_ctc_pbmc_diff_genes <- rownames(mesenchymal_ctc_pbmc_diff_genes)
epithelial_ctc_pbmc_diff_genes <- read.csv("/home/michal_sieczczynski/GUMED/CTC_public_datasets/epithelial_ctc_pbmc_diff_genes.csv", row.names = 2)
epithelial_ctc_pbmc_diff_genes <- rownames(epithelial_ctc_pbmc_diff_genes)

literature_epi_genes <- list(
  "KRT8", "KRT7", "KRT18", "KRT19", "KRT80", "KRT13", "MUC1", "EPCAM", "EGFR", "EMP2", "CDH1", "CLDN3", "CLDN4", "CLDN7")
literature_mezyn_genes <- list(
  "VIM", "FN1", "CDH2", "TWIST1", "TWIST2", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "AKT1", "AKT2", "AXL", "SPARC", "ACTA2", "MMP9", "CXCR4")

cell_with_their_markers <- list("B cells" = list("MS4A1", "CD19"), "CD8 T cells" = c("CD8A", "CD8B"),
                                "NK cells"  = list("KLRF1","NCAM1"), "Macrophages" = list("CD68"),
                                "Monocytes" = list("FCN1", "LYZ", "FCGR3B", "S100A9", "CD14", "FCGR3A"), 
                                "CD4 T cells" = list("CD4", "IL7R"), 
                                "Memory T cells" = list("SELL", "CCR7"),
                                "Memory B cells" = list("CD27"),
                                "Regulatory T cells" = list("IL2RA", "FOXP3", "TIGIT"),
                                "Fibrolast" = list("PDGFRB", "FAP"),
                                "Dendritic cells" = list("FCER1A", "CD1C", "AXL", "CD83"),
                                "Neutrophils" = list("FUT4", "CEACAM8", "ITGAM", "ITGB2"),
                                "Leukocytes" = list("PTPRC"),
                                "Epithelial CTC" = literature_epi_genes,
                                "Mezenchymal CTC" = literature_mezyn_genes,
                                "OC CTC" = list("CD44", "ALDH1", "SOX2", "ERCC1",
                                                "NANOG4", "OCT4", "PIK3A",
                                                "IL6", "CXCL1", "CCL20"),
                                "BC CTC" = list("NOTCH1", "NOTCH2", "NOTCH3",
                                                "NOTCH4", "ESR1", "HER2",
                                                "WNT1","WNT2","WNT3", "WNT4",
                                                "ERBB2", "WNT10B"),
                                "Platelets" =  list(
                                  "VEGFB", "MYC", "IL33", "TGFB2", "PTGER2", "VEGFA",
                                  "FGF2", "GP1BA", "MMP2", "F2", "PPBP", "ITGB3", "PF4",
                                  "GP9", "ITGA2B", "CD63", "SELP",
                                  "MMP7", "MMP9", "TGFB1", "CCL5", "CCL2",
                                  "PECAM1", "ADGRE5", "SERPINH1"))

forbidden_genes <- c(# leukocytes
                     "MS4A1", "CD19", "CD8A", "CD8B", "KLRF1","NCAM1", "CD68",
                     "FCN1", "LYZ", "FCGR3B", "S100A9", "CD14", "FCGR3A",
                     "CD4", "IL7R", "SELL", "CCR7", "CD27", "IL2RA", "FOXP3",
                     "TIGIT", "FUT4", "CEACAM8", "ITGAM", "ITGB2", "PTPRC", "CD3E",
                     "CD3D", "CD3G",
                     # endothelial
                     "CDH5", "CD34", "VWF", "ID3", "EGFL7", "CD93",
                     # fibroblast
                     "LUM", "FAP", "COL6A2", "COL1A2", "COL1A1", "COL6A3",
                     # dendritic cells
                     "FCER1A", "CD1C", "AXL", "CD83", "CLEC4C", "THBD", "NRP1",
                     # stromal cells
                     "COL15A1", "GDF10", "COL4A1", "BMP4", "BMP5", "BMP6",
                     # adipocytes
                     "LRP1", "LOX", "AOC3", "TFE3", "STAT6", "CAVIN1",
                     # pericytes
                     "MCAM", "KCNJ8", "CSPG4", "MYO1B", "ANGPT2")

max_control_mesenchymal_ucell_score <- 0
max_control_epithelial_ucell_score <- 0
max_control_bc_ctc_ucell_score <- 0
max_control_oc_ctc_ucell_score <- 0

control_ucell_score <- list()
control_expression <- list()

# QC i normalizacja dla kontrolki 
for (sample_name in names(oc_control_seurat_object_list)) 
{
  current_seurat_object <- oc_control_seurat_object_list[[sample_name]]
  current_seurat_object[["percent.mt"]] <- PercentageFeatureSet(current_seurat_object, pattern = "^MT-")
  current_seurat_object <- subset(current_seurat_object, subset = nFeature_RNA > 250 & nCount_RNA > 1000 & percent.mt < 10)
  current_seurat_object <- NormalizeData(current_seurat_object, normalization.method = "LogNormalize")
  current_seurat_object <- FindVariableFeatures(current_seurat_object,
                                                selection.method = "vst",
                                                nfeatures = 2000)
  current_seurat_object <- ScaleData(current_seurat_object, features = rownames(current_seurat_object))
  current_seurat_object <- RunPCA(current_seurat_object)
  current_seurat_object <- FindNeighbors(current_seurat_object, dims = 1:40)
  current_seurat_object <- FindClusters(current_seurat_object, resolution = 0.3)
  current_seurat_object <- RunUMAP(current_seurat_object, dims = 1:40)

  current_seurat_object <- AddModuleScore_UCell(current_seurat_object, features = cell_with_their_markers)
  ucell_scores <- current_seurat_object@meta.data[, grep("_UCell", colnames(current_seurat_object@meta.data))]
  current_seurat_object$CellType <- apply(ucell_scores, 1, function(x) {
    names(x)[which.max(x)]
  })
  
  common_forbidden_genes <- intersect(rownames(current_seurat_object), forbidden_genes)
  allowed_cells <- rownames(current_seurat_object@meta.data[colSums(current_seurat_object@assays$RNA$data[common_forbidden_genes,]) == 0,])
  if(length(allowed_cells) > 0)
  {
    selected_cells_metadata <- current_seurat_object@meta.data[allowed_cells,]

    if(length(allowed_cells) == 1)
    {
      control_ucell_score[[paste0(sample_name, ".", rownames(selected_cells_metadata))]] <- selected_cells_metadata[c("Platelets_UCell",
                                                                                                                      "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                                                                      "nCount_RNA", "nFeature_RNA",
                                                                                                                      "OC CTC_UCell", "BC CTC_UCell")]
    }
    else
    {
      control_ucell_score[[sample_name]] <- selected_cells_metadata[,c("Platelets_UCell",
                                                                      "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                      "nCount_RNA", "nFeature_RNA",
                                                                      "OC CTC_UCell", "BC CTC_UCell")]
    }

    if(max_control_mesenchymal_ucell_score < max(selected_cells_metadata["Mezenchymal CTC_UCell"]))
    {
      max_control_mesenchymal_ucell_score <- max(selected_cells_metadata["Mezenchymal CTC_UCell"])
    }
    if(max_control_epithelial_ucell_score < max(selected_cells_metadata["Epithelial CTC_UCell"]))
    {
      max_control_epithelial_ucell_score <- max(selected_cells_metadata["Epithelial CTC_UCell"])
    }
    if(max_control_bc_ctc_ucell_score < max(selected_cells_metadata["BC CTC_UCell"]))
    {
      max_control_bc_ctc_ucell_score <- max(selected_cells_metadata["BC CTC_UCell"])
    }
    if(max_control_oc_ctc_ucell_score < max(selected_cells_metadata["OC CTC_UCell"]))
    {
      max_control_oc_ctc_ucell_score <- max(selected_cells_metadata["OC CTC_UCell"])
    }
  }
}

control_ucell_score <- do.call(rbind, control_ucell_score)
    
rm(oc_control_seurat_object_list)
rm(current_seurat_object)
rm(ucell_scores)
gc()

hgsoc_mezenchymal_ctc_expression_list <- list()
hgsoc_epithelial_ctc_expression_list <- list()
hgsoc_oc_ctc_expression_list <- list()

hgsoc_mezenchymal_ctc_metadata_list <- list()
hgsoc_epithelial_ctc_metadata_list <- list()
hgsoc_oc_ctc_metadata_list <- list()

cancer_ucell_score_oc <- list()

for (sample_name in names(hgsoc_seurat_object_list)) 
{
  current_seurat_object <- hgsoc_seurat_object_list[[sample_name]]
  current_seurat_object[["percent.mt"]] <- PercentageFeatureSet(current_seurat_object, pattern = "^MT-")
  current_seurat_object <- subset(current_seurat_object, subset = nFeature_RNA > 250 & nCount_RNA > 1000 & percent.mt < 10)
  current_seurat_object <- NormalizeData(current_seurat_object, normalization.method = "LogNormalize")
  current_seurat_object <- FindVariableFeatures(current_seurat_object,
                                                           selection.method = "vst",
                                                           nfeatures = 2000)
  current_seurat_object <- ScaleData(current_seurat_object, features = rownames(current_seurat_object))
  current_seurat_object <- RunPCA(current_seurat_object)
  current_seurat_object <- FindNeighbors(current_seurat_object, dims = 1:40)
  current_seurat_object <- FindClusters(current_seurat_object, resolution = 0.3)
  current_seurat_object <- RunUMAP(current_seurat_object, dims = 1:40)

  current_seurat_object <- AddModuleScore_UCell(current_seurat_object, features = cell_with_their_markers)
  ucell_scores <- current_seurat_object@meta.data[, grep("_UCell", colnames(current_seurat_object@meta.data))]
  current_seurat_object$CellType <- apply(ucell_scores, 1, function(x) {
    names(x)[which.max(x)]
  })
  
  common_forbidden_genes <- intersect(rownames(current_seurat_object), forbidden_genes)
  allowed_cells <- rownames(current_seurat_object@meta.data[colSums(current_seurat_object@assays$RNA$data[common_forbidden_genes,]) == 0,])
  if(length(allowed_cells) > 0)
  {
    selected_cells_metadata <- current_seurat_object@meta.data[allowed_cells,]
    if(length(allowed_cells) == 1)
    {
      cancer_ucell_score_oc[[paste0(sample_name,".",rownames(selected_cells_metadata))]] <- selected_cells_metadata[c("Platelets_UCell",
                                                                                                                      "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                                                                      "nCount_RNA", "nFeature_RNA",
                                                                                                                      "OC CTC_UCell", "BC CTC_UCell")]
    }
    else
    {
      cancer_ucell_score_oc[[sample_name]] <- selected_cells_metadata[c("Platelets_UCell",
                                                                        "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                        "nCount_RNA", "nFeature_RNA",
                                                                        "OC CTC_UCell", "BC CTC_UCell")]
    }
  
    oc_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["OC CTC_UCell"] > 0,]
    if(length(rownames(oc_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(oc_ctc_sample_metadata))
      hgsoc_oc_ctc_metadata_list[[one_cell_sample_name]] <- oc_ctc_sample_metadata
      hgsoc_oc_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(oc_ctc_sample_metadata)]
    } else if(length(rownames(oc_ctc_sample_metadata)) > 0) {
      hgsoc_oc_ctc_metadata_list[[sample_name]] <- oc_ctc_sample_metadata
      hgsoc_oc_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(oc_ctc_sample_metadata)]
      colnames(hgsoc_oc_ctc_expression_list[[sample_name]]) <- lapply(colnames(hgsoc_oc_ctc_expression_list[[sample_name]]), 
                                                                     function(x){paste0(sample_name, ".", x)})
    }
    
    epithelial_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["Epithelial CTC_UCell"] > 0,]
    if(length(rownames(epithelial_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(epithelial_ctc_sample_metadata))
      hgsoc_epithelial_ctc_metadata_list[[one_cell_sample_name]] <- epithelial_ctc_sample_metadata
      hgsoc_epithelial_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(epithelial_ctc_sample_metadata)]
    } else if(length(rownames(epithelial_ctc_sample_metadata)) > 0) {
      hgsoc_epithelial_ctc_metadata_list[[sample_name]] <- epithelial_ctc_sample_metadata
      hgsoc_epithelial_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(epithelial_ctc_sample_metadata)]
      colnames(hgsoc_epithelial_ctc_expression_list[[sample_name]]) <- lapply(colnames(hgsoc_epithelial_ctc_expression_list[[sample_name]]), 
                                                                             function(x){paste0(sample_name, ".", x)})
    }
    
    mezenchymal_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["Mezenchymal CTC_UCell"] > 0,]
    if(length(rownames(mezenchymal_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(mezenchymal_ctc_sample_metadata))
      hgsoc_mezenchymal_ctc_metadata_list[[one_cell_sample_name]] <- mezenchymal_ctc_sample_metadata
      hgsoc_mezenchymal_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(mezenchymal_ctc_sample_metadata)]
    } else if(length(rownames(mezenchymal_ctc_sample_metadata)) > 0) {
      hgsoc_mezenchymal_ctc_metadata_list[[sample_name]] <- mezenchymal_ctc_sample_metadata
      hgsoc_mezenchymal_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(mezenchymal_ctc_sample_metadata)]
      colnames(hgsoc_mezenchymal_ctc_expression_list[[sample_name]]) <- lapply(colnames(hgsoc_mezenchymal_ctc_expression_list[[sample_name]]), 
                                                                              function(x){paste0(sample_name, ".", x)})
    }
  }
}

cancer_ucell_score_oc <- do.call(rbind, cancer_ucell_score_oc)

rm(hgsoc_seurat_object_list)
rm(current_seurat_object)
rm(ucell_scores)
gc()

hgsoc_mezenchymal_ctc_metadata_list <- do.call(rbind, hgsoc_mezenchymal_ctc_metadata_list)
hgsoc_epithelial_ctc_metadata_list <- do.call(rbind, hgsoc_epithelial_ctc_metadata_list)
hgsoc_oc_ctc_metadata_list <- do.call(rbind, hgsoc_oc_ctc_metadata_list)

hgsoc_mezenchymal_ctc_expression_list <- do.call(cbind, hgsoc_mezenchymal_ctc_expression_list)
hgsoc_epithelial_ctc_expression_list <- do.call(cbind, hgsoc_epithelial_ctc_expression_list)
hgsoc_oc_ctc_expression_list <- do.call(cbind, hgsoc_oc_ctc_expression_list)


hgsoc_epi_metadata <- hgsoc_epithelial_ctc_metadata_list[(hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score) &
                                                         (hgsoc_epithelial_ctc_metadata_list$Platelets_UCell == 0) &
                                                         (hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` == 0),]
hgsoc_epi_cells <- rownames(hgsoc_epi_metadata)
hgsoc_mes_metadata <- hgsoc_mezenchymal_ctc_metadata_list[(hgsoc_mezenchymal_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score) &
                                                          (hgsoc_mezenchymal_ctc_metadata_list$Platelets_UCell == 0) &
                                                          (hgsoc_mezenchymal_ctc_metadata_list$`Epithelial CTC_UCell` == 0),]
hgsoc_mes_cells <- rownames(hgsoc_mes_metadata)
hgsoc_oc_medata <- hgsoc_oc_ctc_metadata_list[(hgsoc_oc_ctc_metadata_list$`OC CTC_UCell` > max_control_oc_ctc_ucell_score) &
                                              (hgsoc_oc_ctc_metadata_list$Platelets_UCell == 0),]
hgsoc_oc_ctc_cells <- rownames(hgsoc_oc_medata)

hgsoc_emt_medata <- hgsoc_epithelial_ctc_metadata_list[((hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score &
                                                      hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > 0) |
                                                      (hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > 0 &
                                                       hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score)) &
                                                      (hgsoc_epithelial_ctc_metadata_list$Platelets_UCell == 0),]
hgsoc_emt_ctc_cells <- rownames(hgsoc_emt_medata)


hgsoc_pc_epi_metadata <- hgsoc_epithelial_ctc_metadata_list[(hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score) &
                                                           (hgsoc_epithelial_ctc_metadata_list$Platelets_UCell > 0) &
                                                           (hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` == 0),]
hgsoc_pc_epi_cells <- rownames(hgsoc_pc_epi_metadata)
hgsoc_pc_mes_metadata <- hgsoc_mezenchymal_ctc_metadata_list[(hgsoc_mezenchymal_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score) &
                                                             (hgsoc_mezenchymal_ctc_metadata_list$Platelets_UCell > 0) &
                                                             (hgsoc_mezenchymal_ctc_metadata_list$`Epithelial CTC_UCell` == 0),]
hgsoc_pc_mes_cells <- rownames(hgsoc_pc_mes_metadata)
hgsoc_pc_oc_medata <- hgsoc_oc_ctc_metadata_list[(hgsoc_oc_ctc_metadata_list$`OC CTC_UCell` > max_control_oc_ctc_ucell_score) &
                                                (hgsoc_oc_ctc_metadata_list$Platelets_UCell > 0),]
hgsoc_pc_oc_ctc_cells <- rownames(hgsoc_pc_oc_medata)

hgsoc_pc_emt_medata <- hgsoc_epithelial_ctc_metadata_list[((hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score &
                                                              hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > 0) |
                                                             (hgsoc_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > 0 &
                                                                hgsoc_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score)) &
                                                            (hgsoc_epithelial_ctc_metadata_list$Platelets_UCell > 0),]
hgsoc_pc_emt_ctc_cells <- rownames(hgsoc_emt_medata)


brca_mezenchymal_ctc_expression_list <- list()
brca_epithelial_ctc_expression_list <- list()
brca_bc_ctc_expression_list <- list()

brca_mezenchymal_ctc_metadata_list <- list()
brca_epithelial_ctc_metadata_list <- list()
brca_bc_ctc_metadata_list <- list()

cancer_ucell_score_bc <- list()

for (sample_name in names(brca_seurat_object_list)) 
{
  current_seurat_object <- brca_seurat_object_list[[sample_name]]
  current_seurat_object[["percent.mt"]] <- PercentageFeatureSet(current_seurat_object, pattern = "^MT-")
  current_seurat_object <- subset(current_seurat_object, subset = nFeature_RNA > 250 & nCount_RNA > 1000 & percent.mt < 10)
  current_seurat_object <- NormalizeData(current_seurat_object, normalization.method = "LogNormalize")
  current_seurat_object <- FindVariableFeatures(current_seurat_object,
                                                selection.method = "vst",
                                                nfeatures = 2000)
  all.genes <- rownames(current_seurat_object)
  current_seurat_object <- ScaleData(current_seurat_object, features = all.genes)
  current_seurat_object <- RunPCA(current_seurat_object)
  current_seurat_object <- FindNeighbors(current_seurat_object, dims = 1:40)
  current_seurat_object <- FindClusters(current_seurat_object, resolution = 0.3)
  current_seurat_object <- RunUMAP(current_seurat_object, dims = 1:40)
  
  current_seurat_object <- AddModuleScore_UCell(current_seurat_object, features = cell_with_their_markers)
  ucell_scores <- current_seurat_object@meta.data[, grep("_UCell", colnames(current_seurat_object@meta.data))]
  current_seurat_object$CellType <- apply(ucell_scores, 1, function(x) {
    names(x)[which.max(x)]
  })
  
  common_forbidden_genes <- intersect(rownames(current_seurat_object), forbidden_genes)
  allowed_cells <- rownames(current_seurat_object@meta.data[colSums(current_seurat_object@assays$RNA$data[common_forbidden_genes,]) == 0,])
  if(length(allowed_cells) > 0)
  {
    selected_cells_metadata <- current_seurat_object@meta.data[allowed_cells,]
    if(length(allowed_cells) == 1)
    {
      cancer_ucell_score_bc[[paste0(sample_name,".",rownames(selected_cells_metadata))]] <- selected_cells_metadata[c("Platelets_UCell",
                                                                                                                       "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                                                                       "nCount_RNA", "nFeature_RNA",
                                                                                                                       "OC CTC_UCell", "BC CTC_UCell")]
    }
    else
    {
      cancer_ucell_score_bc[[sample_name]] <- selected_cells_metadata[c("Platelets_UCell",
                                                                        "Mezenchymal CTC_UCell", "Epithelial CTC_UCell",
                                                                        "nCount_RNA", "nFeature_RNA",
                                                                        "OC CTC_UCell", "BC CTC_UCell")]
    }
    
  
    bc_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["BC CTC_UCell"] > 0,]
    if(length(rownames(bc_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(bc_ctc_sample_metadata))
      brca_bc_ctc_metadata_list[[one_cell_sample_name]] <- bc_ctc_sample_metadata
      brca_bc_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(bc_ctc_sample_metadata)]
    } else if(length(rownames(bc_ctc_sample_metadata)) > 0) {
      brca_bc_ctc_metadata_list[[sample_name]] <- bc_ctc_sample_metadata
      brca_bc_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(bc_ctc_sample_metadata)]
      colnames(brca_bc_ctc_expression_list[[sample_name]]) <- lapply(colnames(brca_bc_ctc_expression_list[[sample_name]]), 
                                                                      function(x){paste0(sample_name, ".", x)})
    }
    
    epithelial_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["Epithelial CTC_UCell"] > 0,]
    if(length(rownames(epithelial_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(epithelial_ctc_sample_metadata))
      brca_epithelial_ctc_metadata_list[[one_cell_sample_name]] <- epithelial_ctc_sample_metadata
      brca_epithelial_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(epithelial_ctc_sample_metadata)]
    } else if(length(rownames(epithelial_ctc_sample_metadata)) > 0) {
      brca_epithelial_ctc_metadata_list[[sample_name]] <- epithelial_ctc_sample_metadata
      brca_epithelial_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(epithelial_ctc_sample_metadata)]
      colnames(brca_epithelial_ctc_expression_list[[sample_name]]) <- lapply(colnames(brca_epithelial_ctc_expression_list[[sample_name]]), 
                                                                              function(x){paste0(sample_name, ".", x)})
    }
    
    mezenchymal_ctc_sample_metadata <- selected_cells_metadata[selected_cells_metadata["Mezenchymal CTC_UCell"] > 0,]
    if(length(rownames(mezenchymal_ctc_sample_metadata)) == 1) {
      one_cell_sample_name <- paste0(sample_name, ".", rownames(mezenchymal_ctc_sample_metadata))
      brca_mezenchymal_ctc_metadata_list[[one_cell_sample_name]] <- mezenchymal_ctc_sample_metadata
      brca_mezenchymal_ctc_expression_list[[one_cell_sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(mezenchymal_ctc_sample_metadata)]
    } else if(length(rownames(mezenchymal_ctc_sample_metadata)) > 0) {
      brca_mezenchymal_ctc_metadata_list[[sample_name]] <- mezenchymal_ctc_sample_metadata
      brca_mezenchymal_ctc_expression_list[[sample_name]] <- as.matrix(current_seurat_object@assays$RNA$data)[,rownames(mezenchymal_ctc_sample_metadata)]
      colnames(brca_mezenchymal_ctc_expression_list[[sample_name]]) <- lapply(colnames(brca_mezenchymal_ctc_expression_list[[sample_name]]), 
                                                                               function(x){paste0(sample_name, ".", x)})
    }
  }
}

cancer_ucell_score_bc <- do.call(rbind, cancer_ucell_score_bc)

rm(brca_seurat_object_list)
rm(current_seurat_object)
rm(ucell_scores)
gc()

brca_mezenchymal_ctc_metadata_list <- do.call(rbind, brca_mezenchymal_ctc_metadata_list)
brca_epithelial_ctc_metadata_list <- do.call(rbind, brca_epithelial_ctc_metadata_list)
brca_bc_ctc_metadata_list <- do.call(rbind, brca_bc_ctc_metadata_list)

brca_mezenchymal_ctc_expression_list <- do.call(cbind, brca_mezenchymal_ctc_expression_list)
brca_epithelial_ctc_expression_list <- do.call(cbind, brca_epithelial_ctc_expression_list)
brca_bc_ctc_expression_list <- do.call(cbind, brca_bc_ctc_expression_list)


brca_epi_metadata <- brca_epithelial_ctc_metadata_list[(brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score) &
                                                           (brca_epithelial_ctc_metadata_list$Platelets_UCell == 0) &
                                                           (brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` == 0),]
brca_epi_cells <- rownames(brca_epi_metadata)
brca_mes_metadata <- brca_mezenchymal_ctc_metadata_list[(brca_mezenchymal_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score) &
                                                            (brca_mezenchymal_ctc_metadata_list$Platelets_UCell == 0) &
                                                            (brca_mezenchymal_ctc_metadata_list$`Epithelial CTC_UCell` == 0),]
brca_mes_cells <- rownames(brca_mes_metadata)
brca_bc_medata <- brca_bc_ctc_metadata_list[(brca_bc_ctc_metadata_list$`OC CTC_UCell` > max_control_bc_ctc_ucell_score) &
                                            (brca_bc_ctc_metadata_list$Platelets_UCell == 0),]
brca_bc_ctc_cells <- rownames(brca_bc_medata)

brca_emt_medata <- brca_epithelial_ctc_metadata_list[((brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score &
                                                         brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > 0) |
                                                        (brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > 0 &
                                                           brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score)) &
                                                       (brca_epithelial_ctc_metadata_list$Platelets_UCell  == 0),]
brca_emt_ctc_cells <- rownames(brca_emt_medata)


brca_pc_epi_metadata <- brca_epithelial_ctc_metadata_list[(brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score) &
                                                              (brca_epithelial_ctc_metadata_list$Platelets_UCell > 0) &
                                                              (brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` == 0),]
brca_pc_epi_cells <- rownames(brca_pc_epi_metadata)
brca_pc_mes_metadata <- brca_mezenchymal_ctc_metadata_list[(brca_mezenchymal_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score) &
                                                               (brca_mezenchymal_ctc_metadata_list$Platelets_UCell > 0) &
                                                               (brca_mezenchymal_ctc_metadata_list$`Epithelial CTC_UCell` == 0),]
brca_pc_mes_cells <- rownames(brca_pc_mes_metadata)
brca_pc_bc_medata <- brca_bc_ctc_metadata_list[(brca_bc_ctc_metadata_list$`BC CTC_UCell` > max_control_bc_ctc_ucell_score) &
                                               (brca_bc_ctc_metadata_list$Platelets_UCell > 0),]
brca_pc_bc_ctc_cells <- rownames(brca_pc_bc_medata)

brca_pc_emt_medata <- brca_epithelial_ctc_metadata_list[((brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > max_control_mesenchymal_ucell_score &
                                                            brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > 0) |
                                                           (brca_epithelial_ctc_metadata_list$`Mezenchymal CTC_UCell` > 0 &
                                                              brca_epithelial_ctc_metadata_list$`Epithelial CTC_UCell` > max_control_epithelial_ucell_score)) &
                                                          (brca_epithelial_ctc_metadata_list$Platelets_UCell > 0),]
brca_pc_emt_ctc_cells <- rownames(brca_emt_medata)


cancer_ucell_score <- rbind(cancer_ucell_score_bc, cancer_ucell_score_oc)

epithelial_ctc_sample_metadata <- rbind(brca_epi_metadata, hgsoc_epi_metadata)
mesenchymal_ctc_sample_metadata <- rbind(brca_mes_metadata, hgsoc_mes_metadata)
emt_ctc_sample_metadata <- rbind(brca_emt_medata, hgsoc_emt_medata)
oc_bc_sample_metadata <- rbind(brca_bc_medata, hgsoc_oc_medata)

epithelial_pc_ctc_sample_metadata <- rbind(brca_pc_epi_metadata, hgsoc_pc_epi_metadata)
mesenchymal_pc_ctc_sample_metadata <- rbind(brca_pc_mes_metadata, hgsoc_pc_mes_metadata)
emt_pc_ctc_sample_metadata <- rbind(brca_pc_emt_medata, hgsoc_pc_emt_medata)
oc_bc_pc_sample_metadata <- rbind(brca_pc_bc_medata, hgsoc_pc_oc_medata)

mesenchymal_ctc_expression <- hgsoc_mezenchymal_ctc_expression_list[,hgsoc_mes_cells]
oc_bc_ctc_expression <- hgsoc_oc_ctc_expression_list[,hgsoc_oc_ctc_cells]
epithelial_pc_ctc_expression <- hgsoc_epithelial_ctc_expression_list[,hgsoc_pc_epi_cells, drop=FALSE]

mes_pc_ctc_common_features <- intersect(rownames(brca_mezenchymal_ctc_expression_list),
                                        rownames(hgsoc_mezenchymal_ctc_expression_list))
mesechymal_pc_ctc_expression <- cbind(brca_mezenchymal_ctc_expression_list[mes_pc_ctc_common_features,brca_pc_mes_cells, drop=FALSE],
                                      hgsoc_mezenchymal_ctc_expression_list[mes_pc_ctc_common_features, hgsoc_pc_mes_cells, drop=FALSE])
oc_bc_pc_ctc_expression <- hgsoc_oc_ctc_expression_list[,hgsoc_pc_oc_ctc_cells, drop=FALSE]


common_features <- Reduce(intersect, list(rownames(mesechymal_pc_ctc_expression),
                                          rownames(epithelial_pc_ctc_expression),
                                          rownames(mesenchymal_ctc_expression),
                                          rownames(oc_bc_ctc_expression),
                                          rownames(oc_bc_pc_ctc_expression)))

combined_ctc_expression_list <- cbind(mesenchymal_ctc_expression[common_features,],
                                      oc_bc_ctc_expression[common_features,])
combined_pc_ctc_expression_list <- cbind(epithelial_pc_ctc_expression[common_features,, drop=FALSE],
                                         mesechymal_pc_ctc_expression[common_features,, drop=FALSE],
                                         oc_bc_pc_ctc_expression[common_features,, drop=FALSE])

combined_ctc_pc_ctc_expression_list <- cbind(combined_ctc_expression_list, combined_pc_ctc_expression_list)

annotation_df <- data.frame(row.names = colnames(combined_ctc_pc_ctc_expression_list))
for(cell_name in colnames(combined_ctc_pc_ctc_expression_list))
{
  annotation_df[cell_name, "Sample"] <- strsplit(cell_name, split="\\.")[[1]][1]
  if(cell_name %in% c(brca_pc_emt_ctc_cells, hgsoc_pc_emt_ctc_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "EMT pcCTC"
  }
  if(cell_name %in% c(brca_pc_mes_cells, hgsoc_pc_mes_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "Mesenchymal pcCTC"
  }
  if(cell_name %in% c(brca_pc_epi_cells, hgsoc_pc_epi_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "Epithelial pcCTC"
  }
  
  if(cell_name %in% hgsoc_oc_ctc_cells)
  {
    annotation_df[cell_name, "Cell Type"] <- "OC Specififc CTC"
  }
  if(cell_name %in% hgsoc_pc_oc_ctc_cells)
  {
    annotation_df[cell_name, "Cell Type"] <- "OC Specififc pcCTC"
  }
  
  if(cell_name %in% c(brca_emt_ctc_cells, hgsoc_emt_ctc_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "EMT CTC"
  }
  if(cell_name %in% c(brca_mes_cells, hgsoc_mes_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "Mesenchymal CTC"
  }
  if(cell_name %in% c(brca_epi_cells, hgsoc_epi_cells))
  {
    annotation_df[cell_name, "Cell Type"] <- "Epithelial CTC"
  }
  annotation_df[cell_name, "Platelets Score"] <- cancer_ucell_score[cell_name, "Platelets_UCell"] / 0.28785474 #max ucell
}

combined_ctc_pc_ctc_expression_list <- combined_ctc_pc_ctc_expression_list[rowSums(combined_ctc_pc_ctc_expression_list != 0) > 0, ]
new_colnames <- list()
ctc_i <- 0
pc_ctc_i <- 0
for(cell_name in colnames(combined_ctc_pc_ctc_expression_list))
{
  cancer_type <- strsplit(cell_name, split="_")[[1]][1]
  if(cell_name %in% colnames(combined_pc_ctc_expression_list))
  {
    cell_type <- "pcCTC"
    pc_ctc_i <- pc_ctc_i + 1
    new_colname <- paste0(cancer_type, "_", cell_type, "_", pc_ctc_i)
    new_colnames <- append(new_colnames, new_colname)
  }
  else
  {
    cell_type <- "CTC"
    ctc_i <- ctc_i + 1
    new_colname <- paste0(cancer_type, "_", cell_type, "_", ctc_i)
    new_colnames <- append(new_colnames, new_colname)
  }
}
colnames(combined_ctc_pc_ctc_expression_list) <- new_colnames

annotation_colors <- list(
  `Cell Type` = c("Mesenchymal pcCTC" = "deeppink1",
                  "Epithelial pcCTC" = "lightgreen",
                  "Mesenchymal CTC" = "deeppink3",
                  "OC Specififc CTC" = "orange3",
                  "OC Specififc pcCTC" = "orange1"),
  `Platelets Score` = colorRampPalette(c("white", "red"))(100)
)

rownames(annotation_df) <- new_colnames

load("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/RDATA/ctc_pcctc_normalized_expression.RData")

ctc_metadata <- cancer_ucell_score[colnames(combined_ctc_expression_list),]
print(paste0("Mean CTC counts number: ", mean(ctc_metadata$nCount_RNA), "+-", sd(ctc_metadata$nCount_RNA)))
print(paste0("Mean CTC RNA number: ", mean(ctc_metadata$nFeature_RNA), "+-", sd(ctc_metadata$nFeature_RNA)))

pc_ctc_metadata <- cancer_ucell_score[colnames(combined_pc_ctc_expression_list),]
print(paste0("Mean pcCTC counts number ", mean(pc_ctc_metadata$nCount_RNA), "+-", sd(pc_ctc_metadata$nCount_RNA)))
print(paste0("Mean pcCTC RNA number ", mean(pc_ctc_metadata$nFeature_RNA), "+-", sd(pc_ctc_metadata$nFeature_RNA)))

wilcox.test(ctc_metadata$nCount_RNA, pc_ctc_metadata$nCount_RNA)
wilcox.test(ctc_metadata$nFeature_RNA, pc_ctc_metadata$nFeature_RNA)

ctc_high_platelet_bulk_low_genes <- read.csv("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/ctc_high_platelet_bulk_low_genes.csv")[["X0"]]
ctc_low_platelet_bulk_high_genes <- read.csv("/home/michal_sieczczynski/GUMED/Single_Cell_Analysis/ctc_low_platelet_bulk_high_genes.csv")[["X0"]]
ctc_high_platelet_bulk_low_genes <- intersect(rownames(combined_ctc_pc_ctc_expression_list), ctc_high_platelet_bulk_low_genes)
ctc_low_platelet_bulk_high_genes <- intersect(rownames(combined_ctc_pc_ctc_expression_list), ctc_low_platelet_bulk_high_genes)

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
pheatmap(combined_ctc_pc_ctc_expression_list[gene_used_for_classification,], scale="none",
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean", border_color = "white", show_colnames = FALSE,
         annotation_col = annotation_df, annotation_colors = annotation_colors,
         angle_col = 90, fontsize_row = 7, treeheight_row = 0)

pheatmap(combined_ctc_pc_ctc_expression_list[ctc_low_platelet_bulk_high_genes,], scale="none",
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean", border_color = "white",
         show_colnames = FALSE,
         annotation_col = annotation_df, annotation_colors = annotation_colors,
         angle_col = 90, fontsize_row = 7)

pheatmap(combined_ctc_pc_ctc_expression_list[ctc_high_platelet_bulk_low_genes,], scale="none",
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean", border_color = "white",
         show_colnames = FALSE,
         annotation_col = annotation_df, annotation_colors = annotation_colors,
         angle_col = 90, fontsize_row = 7)

ribosome_genes <- grep("^RPL|^RPS", rownames(combined_ctc_pc_ctc_expression_list), value = TRUE)
pheatmap(combined_ctc_pc_ctc_expression_list[ribosome_genes,],
         scale="none", clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df, treeheight_row = 0,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

repair_dna_genes <- c("BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D", "ATM",
                      "CHEK2", "FANCA", "FANCB", "FANCC", "FANCD2", "FANCE",
                      "FANCF", "FANCG", "FANCL", "FANCM", "FANCD1", "FANCJ",
                      "FANCN", "FANCO", "FANCP", "SLX4", "FANCQ", "XPF",
                      "ERCC4", "BARD1", "NBN", "MRE11", "BRIP1", "CDK12",
                      "FANCV", "REV7", "MAD2L2", "FANCU", "XRCC2", "FANCT", 
                      "UBE2T", "FANCR", "RAD51", "FANCW", "RFWD3", "FANCY",
                      "SPRTN", "FANCZ", "MHF1", "MHF2")
repair_dna_genes <- intersect(repair_dna_genes, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[repair_dna_genes,], scale="none",
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

hallmark_sets <- msigdbr(species = "Homo sapiens", collection = "H")
reactome_sets <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")

emt_set <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION") %>%
  pull(gene_symbol)
emt_set <- intersect(emt_set, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[emt_set,], scale="row",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)
gene_order <- ph$tree_row$order
mat <- combined_ctc_pc_ctc_expression_list[emt_set,]
ordered_genes <- rownames(mat)[gene_order]

coagulation_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_COAGULATION") %>%
  pull(gene_symbol)
coagulation_genes <- intersect(coagulation_genes, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[coagulation_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

hypoxia_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_HYPOXIA") %>%
  pull(gene_symbol)
hypoxia_genes <- intersect(hypoxia_genes, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[hypoxia_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

inflamatory_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_INFLAMMATORY_RESPONSE") %>%
  pull(gene_symbol)
inflamatory_genes <- intersect(inflamatory_genes, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[inflamatory_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

glycolysis_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_GLYCOLYSIS") %>%
  pull(gene_symbol)
glycolysis_genes <- intersect(glycolysis_genes, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[glycolysis_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

angiogenesis_genes <- hallmark_sets %>%
  filter(gs_name == "HALLMARK_ANGIOGENESIS") %>%
  pull(gene_symbol)
angiogenesis_genes <- intersect(angiogenesis_genes, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[angiogenesis_genes,], scale="row",
         clustering_distance_rows = "euclidean",
         treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df, annotation_names_col = FALSE,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)
gene_order <- ph$tree_row$order
mat <- combined_ctc_pc_ctc_expression_list[angiogenesis_genes,]
ordered_genes <- rownames(mat)[gene_order]

reactome_vascular_wall <- reactome_sets %>%
  filter(gs_name == "REACTOME_CELL_SURFACE_INTERACTIONS_AT_THE_VASCULAR_WALL") %>%
  pull(gene_symbol)
reactome_vascular_wall <- intersect(reactome_vascular_wall, rownames(combined_ctc_pc_ctc_expression_list))
pheatmap(combined_ctc_pc_ctc_expression_list[reactome_vascular_wall,], scale="none",
               clustering_distance_rows = "euclidean", treeheight_row = 0,
               clustering_distance_cols = "euclidean", border_color = "white",
               annotation_col = annotation_df, 
               angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

reactome_extracellular_matrix <- reactome_sets %>%
  filter(gs_name == "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION") %>%
  pull(gene_symbol)
reactome_extracellular_matrix <- intersect(reactome_extracellular_matrix, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[reactome_extracellular_matrix,], scale="row",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)
gene_order <- ph$tree_row$order
mat <- combined_ctc_pc_ctc_expression_list[reactome_extracellular_matrix,]
ordered_genes <- rownames(mat)[gene_order]

reactome_innate_immune_system <- reactome_sets %>%
  filter(gs_name == "REACTOME_INNATE_IMMUNE_SYSTEM") %>%
  pull(gene_symbol)
reactome_innate_immune_system <- intersect(reactome_innate_immune_system, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[reactome_innate_immune_system,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df, 
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

reactome_adaptive_immune <- reactome_sets %>%
  filter(gs_name == "REACTOME_ADAPTIVE_IMMUNE_SYSTEM") %>%
  pull(gene_symbol)
reactome_adaptive_immune <- intersect(reactome_adaptive_immune, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[reactome_adaptive_immune,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

gene_order <- ph$tree_row$order
mat <- combined_ctc_pc_ctc_expression_list[reactome_adaptive_immune,]
ordered_genes <- rownames(mat)[gene_order]
ordered_genes <- c(ordered_genes[1:30], ordered_genes[(length(ordered_genes)-29):length(ordered_genes)])
pheatmap(combined_ctc_pc_ctc_expression_list[ordered_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)



reactome_platelets_activation <- reactome_sets %>%
  filter(gs_name == "REACTOME_PLATELET_ACTIVATION_SIGNALING_AND_AGGREGATION") %>%
  pull(gene_symbol)
reactome_platelets_activation <- intersect(reactome_platelets_activation, rownames(combined_ctc_pc_ctc_expression_list))
ph <- pheatmap(combined_ctc_pc_ctc_expression_list[reactome_platelets_activation,], scale="row",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)
gene_order <- ph$tree_row$order
mat <- combined_ctc_pc_ctc_expression_list[reactome_platelets_activation,]
ordered_genes <- rownames(mat)[gene_order]
ordered_genes <- c(ordered_genes[1:60])
pheatmap(combined_ctc_pc_ctc_expression_list[ordered_genes,], scale="none",
         clustering_distance_rows = "euclidean", treeheight_row = 0,
         clustering_distance_cols = "euclidean", border_color = "white",
         annotation_col = annotation_df,
         angle_col = 90, fontsize_row = 7, show_colnames = FALSE, annotation_colors = annotation_colors)

platelets_df <- read.csv("/home/michal_sieczczynski/GUMED/SingleCells_Kamil/merged_platelet_matrix_single_cell_corrected.csv",
                         sep="\t")
rownames(platelets_df) <- platelets_df$Gene_Name
platelets_df <- platelets_df[ , grep("OC|BrCa", colnames(platelets_df))]

platelets_seurat <- CreateSeuratObject(counts = platelets_df)
platelets_seurat[["percent.mt"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^MT-")
platelets_seurat[["percent.mt"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^MT-")
platelets_seurat[["percent.rb"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^RPS|^RPL")
platelets_seurat[["percent.er"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^HB|^GYPC")
platelets_seurat[["percent.leu"]] <- PercentageFeatureSet(platelets_seurat, pattern = "^LYZ|^CD3D|^CD14|^CD19|^CD56|^IGHM|^PTPRC")

platelets_seurat <- subset(platelets_seurat, subset = percent.er == 0 & percent.leu == 0 & nFeature_RNA > 250 &
                           nCount_RNA > 1000 & percent.mt < 10)
platelets_seurat <- NormalizeData(platelets_seurat, normalization.method = "LogNormalize")
platelets_seurat <- FindVariableFeatures(platelets_seurat,
                                              selection.method = "vst",
                                              nfeatures = 2000)
m_df <- msigdbr(species = "Homo sapiens", category = "C5", subcollection = "BP")
platelet_sets <- subset(m_df, grepl("PLATELET|ADHESION", gs_name, ignore.case = TRUE))
geneset <- subset(platelet_sets, gs_name == "GOBP_REGULATION_OF_PLATELET_AGGREGATION")
platelet_agrregation_genes <- unique(geneset$gene_symbol)

platelet_agrregation_genes <- intersect(platelet_agrregation_genes, rownames(platelets_seurat))
platelet_agrregation_genes <- intersect(platelet_agrregation_genes, rownames(combined_ctc_pc_ctc_expression_list))

pc_ctc_expression_list <- combined_ctc_pc_ctc_expression_list[ , grep("pcCTC", colnames(combined_ctc_pc_ctc_expression_list))]
pc_ctc_platelets_activation <- pc_ctc_expression_list[platelet_agrregation_genes,]
just_platelets_activation <- platelets_seurat@assays$RNA$data[platelet_agrregation_genes,]

expression_sum_activation_pc_ctc <- colSums(pc_ctc_platelets_activation)
expression_sum_activation_platelets <- colSums(just_platelets_activation)

mean(expression_sum_activation_pc_ctc)
mean(expression_sum_activation_platelets)