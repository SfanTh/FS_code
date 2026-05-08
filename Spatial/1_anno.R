library(Seurat)
library(dplyr)
library(patchwork)
rm(list = ls())
setwd("~/Project/Lung/raw/spatial/")

sample_paths <- list(
  "PBS" = "PBS-104-1/outs/",
  "SA"  = "Sa-104-1/outs/"
)

filtered_seurat_list <- list()
for (sample_name in names(sample_paths)) {
  
  seurat_obj = Load10X_Spatial(sample_paths[[sample_name]], slice = sample_name)
  seurat_obj$group <- sample_name
  
  # QC
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
  #table(seurat_obj[["percent.mt"]])
  filtered_seurat_list[[sample_name]] <- seurat_obj
}

# library(Seurat)
# library(SeuratData)
# raw_seurat_list <- list()
# for (sample_name in names(sample_paths)) {
#   #counts <- Read10X(sample_paths[[sample_name]])
#   spatial_raw = Load10X_Spatial(sample_paths[[sample_name]], filename = "raw_feature_bc_matrix.h5",slice = sample_name)
#   meta <- read.csv(paste0(sample_paths[[sample_name]],"spatial/tissue_positions.csv"), header = FALSE)
#   colnames(meta) <- c("barcode", "tissue", "row", "col", "imagerow", "imagecol")
#   tissue_barcodes <- meta$barcode[meta$tissue == 1]
#   spatial_raw <- subset(spatial_raw, cells = tissue_barcodes)
#   
#   # 3️⃣ 手动做质控（比如 nFeature, nCount, percent.mt）
#   spatial_raw[["percent.mt"]] <- PercentageFeatureSet(spatial_raw, pattern = "^mt-")
#   raw_seurat_list[[sample_name]] <- spatial_raw
# }
# rownames(raw_seurat_list[[sample_name]]) %>% grep(pattern = "^mt-", value = T)
# table(colnames(raw_seurat_list[[sample_name]] ) == colnames(filtered_seurat_list[[sample_name]]))
# summary(raw_seurat_list[[sample_name]]$percent.mt)
# --------------------------
# 3️⃣ 预处理（标准化、变量基因、缩放、PCA）
# --------------------------
#dir.create("~/Project/Lung/Spatial/1_Prerprocess")
setwd("~/Project/Lung/Spatial/1_Prerprocess")

library(patchwork) # 并排显示

pdf("QC_nCount_nFeature_Spatial_with_hist.pdf", width = 8, height = 6)

for (sample_name in names(filtered_seurat_list)) {
  seurat_obj <- filtered_seurat_list[[sample_name]]
  
  # 小提琴图
  p1 <- VlnPlot(seurat_obj, features = "nCount_Spatial", pt.size = 0.1, group.by = "group") + 
    ggtitle(paste0(sample_name, " nCount_Spatial"))
  
  p2 <- VlnPlot(seurat_obj, features = "nFeature_Spatial", pt.size = 0.1, group.by = "group") + 
    ggtitle(paste0(sample_name, " nFeature_Spatial"))
  
  # 直方图
  df <- seurat_obj@meta.data
  p3 <- ggplot(df, aes(x = nCount_Spatial)) +
    geom_histogram(binwidth = 500, fill = "steelblue", color = "grey") +
    scale_x_continuous(breaks = seq(0, max(df$nCount_Spatial), by = 5000)) +
    ggtitle(paste0(sample_name, " nCount_Spatial histogram"))
  
  p4 <- ggplot(df, aes(x = nFeature_Spatial)) +
    geom_histogram(binwidth = 100, fill = "forestgreen", color = "grey") +
    scale_x_continuous(breaks = seq(0, max(df$nFeature_Spatial), by = 1000)) +
    ggtitle(paste0(sample_name, " nFeature_Spatial histogram"))
  
  # 3️⃣ 打印十分位数
  ncount_quants <- quantile(df$nCount_Spatial, probs = seq(0.1, 1, by = 0.1))
  nfeature_quants <- quantile(df$nFeature_Spatial, probs = seq(0.1, 1, by = 0.1))
  
  message(paste0("Sample: ", sample_name))
  message("nCount_Spatial 10%~100%:")
  print(ncount_quants)
  message("nFeature_Spatial 10%~100%:")
  print(nfeature_quants)
  
  # 并排显示：上排小提琴，下排直方图
  print((p1 | p2) / p3 /p4)
}

#dev.off()

qc_params <- list( #qc before 25/11/10
  PBS = list(nFeature_min = 3500, nFeature_max = 9000,
             nCount_min = 500,  nCount_max = 25000),
  SA  = list(nFeature_min = 3000, nFeature_max = 8000,
             nCount_min = 400,  nCount_max = 20000)
)

plot_spatial_by_threshold <- function(obj, column, threshold) {
  group_name <- paste0(column, "_gt_", threshold)
  
  # 创建新的分组列
  obj[[group_name]] <- ifelse(obj[[column]] > threshold, 
                              paste0(">", threshold), 
                              paste0("<=", threshold))
  
  # 绘图
  p <- SpatialDimPlot(obj, group.by = group_name, pt.size.factor = 1.6) +
    ggtitle(paste0(column, " threshold = ", threshold))
  return(p)
}

plot_spatial_by_threshold(pbs, "nFeature_Spatial", 4000)
plot_spatial_by_threshold(pbs, "nFeature_Spatial", 4000)

qc_params <- list(
  PBS = list(nFeature_min = 4500, nFeature_max = 9000,
             nCount_min = 500,  nCount_max = 25000),
  SA  = list(nFeature_min = 3000, nFeature_max = 8000,
             nCount_min = 400,  nCount_max = 20000)
)

SpatialFeaturePlot(pbs, c("Msln", "meanscell_abundance_w_sf_Mesothelial"))
FeatureScatter(pbs, "Msln", "meanscell_abundance_w_sf_Mesothelial")

# 2️⃣ 循环处理
for (sample_name in names(filtered_seurat_list)) {
  
  seurat_obj <- filtered_seurat_list[[sample_name]]
  DefaultAssay(seurat_obj) <- "Spatial"
  
  # 获取当前样本阈值
  nFeature_min <- qc_params[[sample_name]]$nFeature_min
  nFeature_max <- qc_params[[sample_name]]$nFeature_max
  nCount_min   <- qc_params[[sample_name]]$nCount_min
  nCount_max   <- qc_params[[sample_name]]$nCount_max
  
  # 标记通过QC和未通过QC的spots
  seurat_obj$QC_pass <- ifelse(
    seurat_obj$nFeature_Spatial >= nFeature_min &
      seurat_obj$nFeature_Spatial <= nFeature_max &
      seurat_obj$nCount_Spatial >= nCount_min &
      seurat_obj$nCount_Spatial <= nCount_max,
    "Pass",
    "Fail"
  )
  
  seurat_obj$QC_pass <- factor(seurat_obj$QC_pass, levels = c("Fail", "Pass"))
  
  # 查看分布
  print(paste0("Sample: ", sample_name))
  print(table(seurat_obj$QC_pass))
  
  # 绘制 SpatialDimPlot
  p <- SpatialDimPlot(
    seurat_obj,
    group.by = "QC_pass",
    pt.size.factor = 1.2
  ) + 
    scale_fill_manual(values = c("Fail" = "red",  "Pass" = "skyblue")) +
    ggtitle(paste0("QC filtering - ", sample_name))
  
  print(p)
  
  # 更新列表
  filtered_seurat_list[[sample_name]] <- seurat_obj
}

dev.off()

#qsave(filtered_seurat_list, "beforefiltered_seurat_list.qs")


for (sample_name in names(filtered_seurat_list)) {
  seurat_obj <- filtered_seurat_list[[sample_name]]
  seurat_obj <- subset(seurat_obj, subset = QC_pass == "Pass")
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 3000)
  seurat_obj <- ScaleData(seurat_obj)

  seurat_obj <- RunPCA(seurat_obj)
  seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, return.model=TRUE) %>%
  FindNeighbors(reduction = "pca", dims = 1:30) %>%
  FindClusters(resolution = 0.6)
  
  filtered_seurat_list[[sample_name]] <- seurat_obj
}

qsave(filtered_seurat_list, "filtered_seurat_list.qs")

for (sample_name in names(filtered_seurat_list)) {
  seurat_obj <- filtered_seurat_list[[sample_name]]
  
  # 找到 meta.data 中包含 "predicted" 的列
  cols_to_remove <- grep("predict", colnames(seurat_obj@meta.data), value = TRUE)
  
  # 删除这些列
  if (length(cols_to_remove) > 0) {
    seurat_obj@meta.data[, cols_to_remove] <- NULL
  }
  
  # 更新列表
  filtered_seurat_list[[sample_name]] <- seurat_obj
}



# 
anno = qread("~/Project/Lung/Lung/2_Annotation/anno_characterized.qs")
DimPlot(anno, reduction = "pca", group.by = "Minorcelltype")
Idents(anno) <- anno$Minorcelltype

for (sample_name in c("PBS", "SA")) {
  
  # 获取空间对象
  spatial <- filtered_seurat_list[[sample_name]]
  
  # 1️⃣ 设置 Spatial assay
  DefaultAssay(spatial) <- "Spatial"
  
  # 2️⃣ 寻找 Transfer Anchors
  anchors <- FindTransferAnchors(
    reference = anno,
    query = spatial,
    normalization.method = "SCT",   # 根据你的数据预处理选择
    reference.assay = "SCT",                 # scRNA-seq 使用 SCT 或 RNA
    query.assay = "Spatial",                 # 空间数据使用 Spatial assay
    dims = 1:30
  )
  qsave(anchors, paste0(sample_name, "_anchors.qs"))
  # 3️⃣ 转移 celltype 注释
  predictions <- TransferData(
    anchorset = anchors,
    refdata = anno$Major_celltype_1,               # scRNA-seq 的 celltype
    weight.reduction = spatial[["pca"]],   # 可选 PCA，空间对象必须有 RunPCA
    dims = 1:30
  )
  
  # 4️⃣ 添加预测结果到 metadata
  spatial <- AddMetaData(spatial, metadata = predictions)
  qsave(spatial, paste0(sample_name, "_anno.qs"))
  # 5️⃣ 更新列表
  filtered_seurat_list[[sample_name]] <- spatial
  
  message(paste0("✅ Finished celltype transfer for ", sample_name))
}

# DimPlot(filtered_seurat_list[["SA"]], reduction = "umap")
# DotPlot(filtered_seurat_list[["SA"]], classic_markers)
# SpatialDimPlot(filtered_seurat_list[["SA"]], pt.size.factor = 1)
# 
# filtered_seurat_list[["PBS"]]@meta.data %>% colnames()
# SpatialDimPlot(filtered_seurat_list[["PBS"]], group.by = "predicted.id")

pdf("SpatialFeaturePlot_Major_transfer.pdf", height = 10,width = 10)
SpatialFeaturePlot(filtered_seurat_list[["PBS"]], c("prediction.score.Immune",
                                                    "prediction.score.Endothelial",
                                                    "prediction.score.Mesenchymal",
                                                    "prediction.score.Epithelial"))
SpatialFeaturePlot(filtered_seurat_list[["SA"]], c("prediction.score.Immune",
                                                    "prediction.score.Endothelial",
                                                    "prediction.score.Mesenchymal",
                                                    "prediction.score.Epithelial"))
dev.off()

classic_markers <- list(
  Epithelial = c("Epcam", "Krt8", "Krt18", "Sftpc", "Scgb1a1"),
  Mesenchymal = c("Vim", "Pdgfra", "Col1a1", "Acta2", "Msln"),
  Endothelial = c("Pecam1", "Cdh5", "Eng", "Vwf"),
  Immune = c("Ptprc", "Cd3e", "Cd19", "Adgre1", "Ly6g", "Cpa3")
)
pdf("SpatialFeaturePlot_classic_markers.pdf", height = 20,width = 20)
SpatialFeaturePlot(filtered_seurat_list[["PBS"]], unlist(classic_markers))
SpatialFeaturePlot(filtered_seurat_list[["SA"]], unlist(classic_markers))
dev.off()

gamma_delta_T_markers <- c(
  "Cd3e", "Cd3d", "Cd4", "Cd8a",
  "Trdc", "Trgv2", "Tcrg-V4", "Tcrg-V6"
)
 
pdf("SpatialFeaturePlot_T_markers.pdf", height = 10,width = 10)
SpatialFeaturePlot(filtered_seurat_list[["PBS"]], c(gamma_delta_T_markers), pt.size.factor = 1.5)  
SpatialFeaturePlot(filtered_seurat_list[["SA"]], c(gamma_delta_T_markers), pt.size.factor = 1.5)

dev.off()

T_markers <- c("Cd3e", "Cd3d", "Cd4", "Cd8a", "Trdc")

# 循环处理两个样本
for (sample_name in c("PBS", "SA")) {
  
  spatial <- filtered_seurat_list[[sample_name]]
  DefaultAssay(spatial) <- "Spatial"
  
  # ------------------------
  # 1️⃣ 计算 Trdc+Cd3e+ spots
  # ------------------------
  expr <- GetAssayData(spatial, slot = "data")
  spots_pos <- colnames(expr)[expr["Trdc", ] > 0 & expr["Cd3e", ] > 0]
  
  spatial$Trdc_Cd3e_pos <- ifelse(colnames(spatial) %in% spots_pos,
                                  "Cd3e+Trdc+", "Other")
  spatial$Trdc_Cd3e_pos <- factor(spatial$Trdc_Cd3e_pos, 
                                  levels = c("Other", "Cd3e+Trdc+"))
  
  # ------------------------
  # 2️⃣ SpatialFeaturePlot for classic markers
  # ------------------------
  feature_plots <- SpatialFeaturePlot(spatial, features = T_markers, pt.size.factor = 1.5)
  if (is.list(feature_plots)) {
    feature_plots <- wrap_plots(feature_plots)
  }
  
  # ------------------------
  # 3️⃣ SpatialDimPlot 高亮 Trdc+Cd3e+ spots
  # ------------------------
  dim_plot <- SpatialDimPlot(
    spatial,
    group.by = "Trdc_Cd3e_pos",
    pt.size.factor = 1.2
  ) + 
    scale_fill_manual(values = c("Other" = "grey80", "Cd3e+Trdc+" = "darkred")) +
    ggtitle("Spots expressing Trdc⁺Cd3e⁺")
  
  # ------------------------
  # 4️⃣ 输出 PDF
  # ------------------------
  pdf(file = paste0(sample_name, "_TmarkerSpatialPlots.pdf"), width = 12, height = 12)
  print(feature_plots)
  dev.off()
  pdf(file = paste0(sample_name, "_Doublepos_SpatialPlots.pdf"), width = 4, height = 4)
  print(dim_plot)
  dev.off()
  
  message(paste0("✅ Finished plotting for ", sample_name))
}
#RCTD----
setwd("~/Project/Lung/Spatial/1_Prerprocess")

#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(Seurat)
library(spacexr)
library(qs)
library(tidyverse)
anno = qread("~/Project/Lung/Lung/2_Annotation/anno_characterized.qs")
filtered_seurat_list = list()
for (sample_name in c("PBS", "SA")) {
  spatial = qread(paste0(sample_name, "_anno.qs"))
  # 获取空间对象
  filtered_seurat_list[[sample_name]] = spatial
}

ref_counts <- GetAssayData(anno, assay = "RNA", slot = "counts")
ref_cluster <- as.factor(anno$Minorcelltype)
names(ref_cluster) <- colnames(anno)
ref_nUMI <- Matrix::colSums(ref_counts)

# 构建 RCTD reference 对象
reference <- Reference(counts = ref_counts[VariableFeatures(anno), ], 
                       ref_cluster, 
                       ref_nUMI)


rctd_results <- list()

for (sample_name in c("PBS", "SA")) {
  message("🧩 Running RCTD for sample: ", sample_name)
  
  spatial <- filtered_seurat_list[[sample_name]]
  
  # 获取 counts
  counts <- GetAssayData(spatial, assay = "Spatial", slot = "counts")
  
  # 获取坐标
  coords <- GetTissueCoordinates(spatial) %>% dplyr::select(x, y)
  rownames(coords) <- colnames(spatial)
  
  # 获取每个 spot 的总 UMI
  nUMI <- Matrix::colSums(counts)
  
  # 构建 RCTD SpatialRNA 对象
  query <- SpatialRNA(coords, counts, nUMI)
  
  # 构建 RCTD 主体对象
  myRCTD <- create.RCTD(query, reference, max_cores = 8)
  
  # 运行 RCTD
  myRCTD <- run.RCTD(myRCTD, doublet_mode = "full")
  
  # 提取注释结果
  annotations.df <- myRCTD@results$results_df
  annotations <- annotations.df$first_type
  names(annotations) <- rownames(annotations.df)
  
  # 将结果加入 Seurat meta.data
  spatial$RCTD_predicted_celltype <- annotations
  
  # 保存结果
  qsave(spatial, paste0(sample_name, "_RCTD_anno.qs"))
  rctd_results[[sample_name]] <- spatial
  
  message("✅ Finished RCTD annotation for ", sample_name)
}
