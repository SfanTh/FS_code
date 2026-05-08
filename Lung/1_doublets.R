# 1. Scrublet ----
## Write files for scrublet ----
data.filt.split <- SplitObject(data.filt, split.by = "orig.ident") 
sample_names <- names(data.filt.split)

for (sample in sample_names) {
  # Create sample directory
  dir.create(paste0("Scrublet_", sample), showWarnings = FALSE)
  
  # Get current sample data
  sample_data <- data.filt.split[[sample]]
  DefaultAssay(sample_data) <- "RNA"
  
  # Extract count matrix
  matrix <- Matrix::Matrix(
    sample_data@assays$SCT@counts,
    dimnames = list(
      rownames(sample_data@assays$SCT@counts), 
      colnames(sample_data@assays$SCT@counts)
    ),
    sparse = TRUE
  )
  
  # Save matrix file
  Matrix::writeMM(matrix, file = file.path(paste0("Scrublet_", sample), "matrix.mtx"))
  
  # Save feature names (gene names)
  write.csv(
    rownames(sample_data@assays$SCT@counts), 
    file = file.path(paste0("Scrublet_", sample), "feature.csv"), 
    row.names = FALSE
  )
  
  # Save cell names
  write.csv(
    colnames(sample_data@assays$SCT@counts), 
    file = file.path(paste0("Scrublet_", sample), "cell.csv"), 
    row.names = FALSE
  )
  
  cat("Sample", sample, "processed, matrix dimensions:", dim(matrix), "\n")
}

## Read scrublet results ----
doublet_scores <- read.csv("combined_doublet_scores.csv", row.names = 1)
predicted_doublets <- read.csv("combined_predicted_doublets.csv", row.names = 1)

# Check cell name consistency
if (!all(rownames(doublet_scores) == colnames(data.filt))) {
  warning("Cell names mismatch between doublet scores and data.filt")
}
doublet_scores <- doublet_scores[colnames(data.filt), ]
data.filt$scrublet_doublet_scores <- doublet_scores$doublet_scores

predicted_doublets <- predicted_doublets[colnames(data.filt), ]
data.filt$scrublet_predicted_doublets <- ifelse(predicted_doublets$predicted_doublets == "True", 
                                                "doublet", "singlet")

# Visualization
DimPlot(data.filt, group.by = "scrublet_predicted_doublets")
FeaturePlot(data.filt, c("scrublet_doublet_scores"))

# 2. DoubletFinder ----
library(DoubletFinder)
library(hdf5r)

# 10X multiplet rates table
multiplet_rates_10x <- data.frame(
  'Multiplet_rate' = c(0.004, 0.008, 0.0160, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076),
  'Loaded_cells' = c(800, 1600, 3200, 4800, 6400, 8000, 9600, 11200, 12800, 14400, 16000),
  'Recovered_cells' = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000)
)

# Process each sample with DoubletFinder
for (sample_name in names(data.filt.split)) {
  cat("Processing sample:", sample_name, "\n")
  
  # Get current sample data
  data.onesample <- data.filt.split[[sample_name]]
  
  # Parameter sweep
  sweep.res.list <- paramSweep(data.onesample, PCs = 1:30, sct = TRUE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric()
  
  # Calculate homotypic doublet proportion
  annotations <- data.onesample$SCT_data.filt_snn_res.0.3
  homotypic.prop <- modelHomotypic(annotations)
  
  # Calculate expected multiplet rate
  multiplet_rate <- multiplet_rates_10x %>% 
    dplyr::filter(Recovered_cells < nrow(data.onesample@meta.data)) %>% 
    dplyr::slice(which.max(Recovered_cells)) %>%
    dplyr::select(Multiplet_rate) %>% 
    as.numeric(as.character())
  
  # Calculate expected doublet number
  nExp.poi <- round(multiplet_rate * nrow(data.onesample@meta.data))
  nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))
  
  # Run DoubletFinder
  data.onesample <- doubletFinder(data.onesample, pK = pK_bcmvn, nExp = nExp.poi.adj, 
                                  PCs = 1:30, sct = TRUE)
  
  # Store processed sample back to list
  data.filt.split[[sample_name]] <- data.onesample
  
  cat("Completed sample:", sample_name, "\n")
}

# Extract DoubletFinder results
doublet_meta_list <- list()

for (i in 1:length(data.filt.split)) {
  sample_name <- names(data.filt.split)[i]
  sample_obj <- data.filt.split[[i]]
  
  # Find column containing "DF.classification"
  df_cols <- colnames(sample_obj@meta.data)[grepl("DF.classification", colnames(sample_obj@meta.data))]
  
  if (length(df_cols) > 0) {
    df_col <- df_cols[length(df_cols)]  # Get the last DF classification column
    df_data <- sample_obj@meta.data[, df_col, drop = FALSE]
    colnames(df_data) <- "DF.classification"
    
    # Add to list
    doublet_meta_list[[sample_name]] <- df_data
  } else {
    warning(paste("DF.classification column not found in sample", sample_name))
  }
}

# Combine all DF classification results
if (length(doublet_meta_list) > 0) {
  # Combine all data frames
  combined_doublet_meta <- do.call(rbind, doublet_meta_list)
  rownames(combined_doublet_meta) <- sub("^[^.]*\\.", "", rownames(combined_doublet_meta))
  
  # Ensure row names match original data
  if (all(rownames(combined_doublet_meta) %in% colnames(data.filt))) {
    # Reorder according to original data cell order
    combined_doublet_meta <- combined_doublet_meta[colnames(data.filt), , drop = FALSE]
    
    # Add DF classification to original data metadata
    data.filt$doubletfinder_predicted_doublets <- combined_doublet_meta$DF.classification
    data.filt$doubletfinder_predicted_doublets = tolower(data.filt$doubletfinder_predicted_doublets)
    cat("Successfully added doubletfinder_predicted_doublets to metadata\n")
    cat("Doublet statistics:\n")
    print(table(data.filt$doubletfinder_predicted_doublets))
  } else {
    warning("Cell names mismatch between doublet classification results and original data")
  }
} else {
  stop("No DF.classification results found in any sample")
}

# Visualization
DimPlot(data.filt, reduction = "umap", group.by = "doubletfinder_predicted_doublets")

# 3. scDblFinder ----
library(scDblFinder)

# Convert to SingleCellExperiment and run scDblFinder
sce <- as.SingleCellExperiment(data.filt)
sce <- scDblFinder(sce, samples = "orig.ident")

# Print doublet classification results
cat("scDblFinder doublet classification:\n")
print(table(sce$scDblFinder.class))

# Extract scDblFinder results
meta_scdblfinder <- sce@colData@listData %>% 
  as.data.frame() %>% 
  dplyr::select(starts_with('scDblFinder'))

rownames(meta_scdblfinder) <- sce@colData@rownames
meta_scdblfinder$scDblFinder.class = factor(meta_scdblfinder$scDblFinder.class, 
                                            levels = c("doublet", "singlet"))

# Add to Seurat object
data.filt <- AddMetaData(
  object = data.filt, 
  metadata = meta_scdblfinder %>% dplyr::select('scDblFinder.class','scDblFinder.score')
)

# Compare doublet detection methods
DimPlot(data.filt, group.by = c("doubletfinder_predicted_doublets", 
                                "scDblFinder.class", 
                                "scrublet_predicted_doublets"))
VlnPlot(data.filt, c("nCount_RNA", "nFeature_RNA", "percent.mt",
                     "scrublet_doublet_scores", "scDblFinder.score",
                     "S.Score", "G2M.Score"), 
        group.by = "SCT_data.filt_snn_res.0.3", ncol = 3)


doublet_df = data.frame(doubletfinder = data.filt$doubletfinder_predicted_doublets,
                        scrublet = data.filt$scrublet_predicted_doublets,
                        scDblFinder = data.filt$scDblFinder.class,
                        scrublet_score = data.filt$scrublet_doublet_scores,
                        scDblFinder_score = data.filt$scDblFinder.score,
                        SCT_data.filt_snn_res.0.3 = as.numeric(data.filt$SCT_data.filt_snn_res.0.3)-1 ,
                        SCT_data.filt_snn_res.0.5 = as.numeric(data.filt$SCT_data.filt_snn_res.0.5)-1)
table(doublet_df$SCT_data.filt_snn_res.0.3)
library(reshape2)
library(ggplot2)
library(scales)

# 定义要分析的聚类分辨率
resolutions <- c("SCT_data.filt_snn_res.0.3", "SCT_data.filt_snn_res.0.5")

# 创建结果列表
doublet_proportion_list <- list()

for(res in resolutions) {
  # 获取当前分辨率的聚类信息
  clusters <- unique(doublet_df[[res]])
  clusters <- sort(clusters[!is.na(clusters)])
  
  # 计算每个聚类中双细胞比例
  proportion_df <- data.frame()
  
  for(cluster in clusters) {
    cluster_cells <- doublet_df[doublet_df[[res]] == cluster, ]
    total_cells <- nrow(cluster_cells)
    
    # 计算每种方法在cluster中的双细胞比例
    doubletfinder_prop <- sum(cluster_cells$doubletfinder == "doublet", na.rm = TRUE) / total_cells * 100
    scrublet_prop <- sum(cluster_cells$scrublet == "doublet", na.rm = TRUE) / total_cells * 100
    scDblFinder_prop <- sum(cluster_cells$scDblFinder == "doublet", na.rm = TRUE) / total_cells * 100
    
    proportion_df <- rbind(proportion_df, data.frame(
      Resolution = res,
      Cluster = cluster,
      Method = c("DoubletFinder", "Scrublet", "scDblFinder"),
      Proportion = c(doubletfinder_prop, scrublet_prop, scDblFinder_prop),
      TotalCells = total_cells
    ))
  }
  
  doublet_proportion_list[[res]] <- proportion_df
}

# 合并所有结果
combined_proportion <- do.call(rbind, doublet_proportion_list)

# 创建热图
p <- ggplot(combined_proportion, aes(x = Cluster, y = Method, fill = Proportion)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = paste0(round(Proportion, 1), "%")), 
            color = "black", size = 3) +
  scale_fill_gradient2(low = "white", high = "red", 
                       midpoint = 10, limits = c(0, 100),
                       name = "Doublet\nPercentage (%)") +
  scale_x_continuous(breaks = seq(min(combined_proportion$Cluster), 
                                  max(combined_proportion$Cluster), by = 1))+
  facet_wrap(~ Resolution, scales = "free_x", ncol = 1) +
  labs(title = "Doublet Percentage by Cluster and Method",
       x = "Cluster", y = "Detection Method") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "lightgray")
  )

print(p)

# 保存热图
ggsave("Doublet_rate_across_cluster_heatmap.pdf", p, width = 15, height = 5)
