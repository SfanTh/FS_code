library(SeuratDisk)
library(Seurat)
library(Matrix)
library(Seurat)
library(Matrix)
library(qs)
source("~/CCC/supple_function/ConvertMouse-HumanGene.R")

ids <- c( "PBS", "SA")

for (id in ids) {
  message("Processing ", id)
  setwd(paste0("~/Project/Lung/Spatial/1_Prerprocess/"))
  seu_anno <- qread(paste0(id,"_anno.qs"))
  
  mat <- GetAssayData(seu_anno, assay = "Spatial", slot = "count")
  
  dir.create("export", showWarnings = FALSE)
  
  # 1. 稀疏矩阵（标准 mtx 格式）
  Matrix::writeMM(mat, paste0("export/", id, ".mtx"))
  
  # 2. 行名（基因）
  write.table(rownames(mat),
              paste0("export/", id, "_genes.csv"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  # gene_convert =suppressMessages(ConvertMouseGeneToHuman(rownames(mat))) 
  # 
  # write.table(make.unique(gene_convert$Homo_symbol_filled),
  #             paste0("export/", id, "_genes.csv"),
  #             row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  
  # 3. 列名（细胞）
  write.table(colnames(mat),
              paste0("export/", id, "_cells.csv"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  spatial_coords <- seu_anno@images[[id ]]@boundaries[["centroids"]]@coords %>% as.data.frame()
  spatial_coords_df <- data.frame(cell = colnames(seu_anno), spatial_coords)
  write.csv(spatial_coords_df, paste0("export/", id, "spatial_coords.csv"), row.names = FALSE)
}



  id = "anno_characterized"

  setwd(paste0("~/Project/Lung/Lung/2_Annotation/"))
  seu_anno <- qread(paste0("anno_characterized.qs"))
  
  mat <- GetAssayData(seu_anno, assay = "RNA", slot = "count")
  
  dir.create("export", showWarnings = FALSE)
  
  # 1. 稀疏矩阵（标准 mtx 格式）
  Matrix::writeMM(mat, paste0("export/", id,".mtx"))
  
  # 2. 行名（基因）
  write.table(rownames(mat),
              paste0("export/", id, "_genes.csv"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  # gene_convert =suppressMessages(ConvertMouseGeneToHuman(rownames(mat))) 
  # 
  # write.table(make.unique(gene_convert$Homo_symbol_filled),
  #             paste0("export/", id, "_genes.csv"),
  #             row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  
  # 3. 列名（细胞）
  write.table(colnames(mat),
              paste0("export/", id, "_cells.csv"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  # spatial_coords <- seu_anno@images[[id ]]@boundaries[["centroids"]]@coords %>% as.data.frame()
  # spatial_coords_df <- data.frame(cell = colnames(seu_anno), spatial_coords)
  # write.csv(spatial_coords_df, paste0("export/", id, "spatial_coords.csv"), row.names = FALSE)
  
  meta = seu_anno@meta.data
  write.table(meta,
              paste0("export/", id, "_meta.csv"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)

