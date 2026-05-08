setwd("~/Project/Lung/Spatial/1_Prerprocess")
filtered_seurat_list = list()
for (sample_name in c("PBS", "SA")) {
  spatial = qread(paste0(sample_name, "_anno.qs"))
  # 获取空间对象
  filtered_seurat_list[[sample_name]] = spatial
}
pbs = qread(paste0("PBS", "_anno.qs"))
sa = qread(paste0("SA", "_anno.qs"))

setwd("~/Project/Lung/Spatial/2_Annotation")
pbs_decov = read.csv("./Cell2loc/cell2location_map/PBS/means_cell_abundance.csv")
sa_decov = read.csv("./Cell2loc/cell2location_map/SA/means_cell_abundance.csv")
pbs_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/PBS/means_cell_abundance.csv", row.names = 1)
sa_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/SA/means_cell_abundance.csv", row.names = 1)

plot(pbs$meanscell_abundance_w_sf_Mesothelial, pbs$nFeature_Spatial)
abline(h = 4500, col = "red", lwd = 2)

pbs = AddMetaData(pbs, pbs_merged_decov)
SpatialFeaturePlot(pbs, "meanscell_abundance_w_sf_VSMC")
means_columns <- grep('^meanscell_abundance_w_sf_', colnames(pbs@meta.data), value = TRUE)
# 重命名这些列，将 'means_cell_abundance_w_sf_' 替换为 'mean_'
new_column_names <- sub('^meanscell_abundance_w_sf_', 'mean_', means_columns)
# 更新 Seurat 对象的 metadata 中的列名
colnames(pbs@meta.data)[match(means_columns, colnames(pbs@meta.data))] <- new_column_names

means_columns <- grep('^mean_', colnames(pbs@meta.data), value = TRUE)

cairo_pdf("pbs_cell2loc_merged_lungmap.pdf", height = 30, width = 30)
SpatialFeaturePlot(pbs, means_columns)
dev.off()


sa = AddMetaData(sa, sa_decov)
#SpatialFeaturePlot(sa, "mean_VSMC")
means_columns <- grep('^meanscell_abundance_w_sf_', colnames(sa@meta.data), value = TRUE)
# 重命名这些列，将 'means_cell_abundance_w_sf_' 替换为 'mean_'
new_column_names <- sub('^meanscell_abundance_w_sf_', 'mean_', means_columns)
# 更新 Seurat 对象的 metadata 中的列名
colnames(sa@meta.data)[match(means_columns, colnames(sa@meta.data))] <- new_column_names

means_columns <- grep('^mean_', colnames(sa@meta.data), value = TRUE)

cairo_pdf("sa_cell2loc_merged_lungmap.pdf", height = 30, width = 30)
SpatialFeaturePlot(sa, means_columns)
dev.off()

length(FetchData(sa, "Cd3e"))
cor.test(sa_merged_decov$meanscell_abundance_w_sf_γδ.T, unlist(FetchData(sa, "Tcrg-V6")), method = "p")
cor.test(sa_decov$meanscell_abundance_w_sf_T, unlist(FetchData(sa, "Tcrg-V6")), method = "p")

plot(unlist(FetchData(sa, "Tcrg-V6")), sa_merged_decov$meanscell_abundance_w_sf_γδ.T)
