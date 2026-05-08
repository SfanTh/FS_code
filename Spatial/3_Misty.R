setwd("~/Project/Lung/Spatial/1_Prerprocess")
pbs = qread(paste0("PBS", "_anno.qs"))
sa = qread(paste0("SA", "_anno.qs"))

setwd("~/Project/Lung/Spatial/2_Annotation")
pbs_decov = read.csv("./Cell2loc/cell2location_map/PBS/means_cell_abundance.csv")
sa_decov = read.csv("./Cell2loc/cell2location_map/SA/means_cell_abundance.csv")
pbs_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/PBS/means_cell_abundance.csv", row.names = 1)
sa_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/SA/means_cell_abundance.csv", row.names = 1)

setwd("../3_colocation")
table(colnames(pbs_merged_decov) == colnames(sa_merged_decov))
all_decov = rbind(pbs_merged_decov, sa_merged_decov)

summary(all_decov$meanscell_abundance_w_sf_γδ.T)
rownames(all_decov)
#all_decov_rownames = all_decov$X

#all_decov$X <- make.unique(all_decov$X)
#rownames(all_decov) <- all_decov$X
#all_decov <- all_decov[ , -1] 
#all_norm <- all_decov / rowSums(all_decov)

pca <- prcomp(all_decov, center = TRUE, scale. = TRUE)
X_pca <- pca$x[, 1:20]   # 取前20个PC

seu <- CreateSeuratObject(counts = t(all_decov))  
# 注意计数需要基因×细胞，但我们用 abundance，所以以后不使用 counts pipeline

# 替换 PCA 结果
seu[["pca"]] <- CreateDimReducObject(
  embeddings = X_pca,
  key = "PC_",
  assay = DefaultAssay(seu)
)

# kNN graph
seu <- FindNeighbors(seu, reduction = "pca", dims = 1:20)

# Leiden clustering
seu <- FindClusters(seu, resolution = 1)  # 调整 resolution 得到 ~9 clusters

cluster_composition <- aggregate(
  all_decov,
  by = list(cluster = seu$seurat_clusters),
  FUN = mean
)

colnames(cluster_composition)
colnames(cluster_composition) <- gsub(
  pattern = "^meanscell_abundance_w_sf_",
  replacement = "",
  x = colnames(cluster_composition)
)

library(pheatmap)
pheatmap(t(cluster_composition[,-1]), scale = "none")
cairo_pdf("Niches_Unsupervised.pdf", width = 6, height = 6)
p1 = pheatmap(cluster_composition[,-1], scale = "column", show_colnames = T, show_rownames = T)
print(p1)
#dev.new()
#p2 = pheatmap(cluster_composition[,-1], scale = "row", show_colnames = T, show_rownames = T)
#print(p2)
dev.off()
cluster_composition$γδ.T

#BiocManager::install("mistyR")

library(mistyR) 
library(future) 
#Seurat 
library(Seurat)
library(SeuratObject)
# Data manipulation 
library(tidyverse) 
# Distances
library(distances)

composition <- as.data.frame(pbs_merged_decov) 
colnames(composition) = gsub(
  pattern = "^meanscell_abundance_w_sf_",
  replacement = "",
  x = colnames(composition)
)
composition[1:5,1:5]

# Extract the location data
geometry <- GetTissueCoordinates(pbs, cols = c("x", "y"), scale = NULL) %>% dplyr::select("x", "y")
head(geometry)

head(geometry)
geom_dist <- as.matrix(distances(geometry)) 
geom_dist[1:5,1:4]
dim(geom_dist)
summary(geom_dist[,1])

dist_nn <- apply(geom_dist, 1, function(x) (sort(x)[2]))
paraview_radius <- ceiling(mean(dist_nn+ sd(dist_nn)))
paraview_radius

# Create views
head(composition)
heart_views <- create_initial_view(composition) %>%
  add_paraview(geometry, l= paraview_radius, family = "gaussian")
str(heart_views, max.level = 2)

# Run misty and collect results
run_misty(heart_views, "Misty/vignette_structural_pipeline")
misty_results <- collect_results("Misty/vignette_structural_pipeline")


cairo_pdf("improvement_stats.pdf", width = 5, height = 3.5, onefile = TRUE)
plot_improvement_stats(misty_results,"multi.R2")
plot_improvement_stats(misty_results,"gain.R2")
dev.off()

cairo_pdf("interaction_heatmap.pdf", width = 6, height = 6, onefile = TRUE)
plot_interaction_heatmap(misty_results, view = "intra", clean = TRUE)
plot_interaction_heatmap(misty_results, view = "para.93", clean = TRUE)
dev.off()
