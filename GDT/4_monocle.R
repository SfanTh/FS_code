rm(list = ls())
gc()
setwd("~/Project/Lung/4_GD")

library(SeuratWrappers)
library(qs)
data = qread("data_chain.qs")
table(data$trgv_trdv)

library(monocle3)
data.cds <- as.cell_data_set(data)
data.cds <- cluster_cells(cds = data.cds, reduction_method = "UMAP")
data.cds <- learn_graph(data.cds, use_partition = TRUE)

p1 = DimPlot(data, group.by = "group")
p2 = plot_cells(data.cds,
                show_trajectory_graph = TRUE,
                label_principal_points = T,
                color_cells_by = "group",
                cell_stroke = 0)


data.cds <- order_cells(data.cds, reduction_method = "UMAP", root_pr_nodes = c("Y_2","Y_120"))
#data.cds <- order_cells(data.cds, reduction_method = "UMAP", root_cells = Cells(data)[data$group == "PBS"])
p3 = plot_cells(data.cds,
                show_trajectory_graph = TRUE,
                color_cells_by = "pseudotime")
DimPlot(data, group.by = "group")

data <- AddMetaData(
  object = data,
  metadata = data.cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "pseudotime"
)

p4 = FeaturePlot(data, c("pseudotime"), pt.size = 0.1) & scale_color_viridis_c()

qsave(data.cds , "all_monocle3_cds.qs")
pdf("all_monocle3_trajectory.pdf", width = 6,height = 5)
print(p1+ggtitle("UMAP_all_group"))
print(p2+ggtitle("UMAP_all_trajectory"))
print(p3+ggtitle("UMAP_all_trajectory_pseudotime"))
print(p4+ggtitle("UMAP_all_pseudotime"))
dev.off()

cds_ctrl <- data.cds[, data.cds$group == "PBS"]
cds_sa  <- data.cds[, data.cds$group == "SA"]

p_ctrl <- plot_cells(cds_ctrl,
                     show_trajectory_graph = TRUE,
                     color_cells_by = "pseudotime") +
  ggtitle("PBS group")

p_sa <- plot_cells(cds_sa,
                   show_trajectory_graph = TRUE,
                   color_cells_by = "pseudotime") +
  ggtitle("SA group")

library(patchwork)
p_ctrl + p_sa

pdf("all_monocle3_trajectory_suppl.pdf", width = 12,height = 5)
print(p_ctrl + p_sa)
dev.off()

# Subset only contain Trgv6_Trdv4----
data = subset(data, trgv_trdv == c("Trgv6_Trdv4"))
table(data$trgv_trdv)
table(data$group)
FeaturePlot(data, c("Trgv6","Trdv4"))

data = SCTransform(data, vars.to.regress = c("S.Score", "G2M.Score"))
data  = RunPCA(data , features = VariableFeatures(object = data ))
data = FindNeighbors(data, dims = 1:30)
data = FindClusters(data, resolution = 0.3)
DimPlot(data)
data = RunUMAP(data, dims = 1:30)

library(monocle3)
data.cds <- as.cell_data_set(data)
data.cds <- cluster_cells(cds = data.cds, reduction_method = "UMAP")
data.cds <- learn_graph(data.cds, use_partition = TRUE)

p1 = DimPlot(data, group.by = "group")
p2 = plot_cells(data.cds,
           show_trajectory_graph = TRUE,
           label_principal_points = T,
           color_cells_by = "group",
           cell_stroke = 0)


data.cds <- order_cells(data.cds, reduction_method = "UMAP", root_pr_nodes = c("Y_49"))
#data.cds <- order_cells(data.cds, reduction_method = "UMAP", root_cells = Cells(data)[data$group == "PBS"])
p3 = plot_cells(data.cds,
           show_trajectory_graph = TRUE,
           color_cells_by = "pseudotime")
DimPlot(data, group.by = "group")

data <- AddMetaData(
  object = data,
  metadata = data.cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "pseudotime"
)

p4 = FeaturePlot(data, c("pseudotime"), pt.size = 0.1) & scale_color_viridis_c()
qsave(data.cds , "Trgv6_Trdv4_monocle3_cds.qs")
pdf("Trgv6_Trdv4_monocle3_trajectory.pdf", width = 6,height = 5)
print(p1+ggtitle("UMAP_Trgv6_Trdv4_group"))
print(p2+ggtitle("UMAP_Trgv6_Trdv4_trajectory"))
print(p3+ggtitle("UMAP_Trgv6_Trdv4_trajectory_pseudotime"))
print(p4+ggtitle("UMAP_Trgv6_Trdv4_pseudotime"))
dev.off()



cds_ctrl <- data.cds[, data.cds$group == "PBS"]
cds_sa  <- data.cds[, data.cds$group == "SA"]

p_ctrl <- plot_cells(cds_ctrl,
                     show_trajectory_graph = TRUE,
                     color_cells_by = "pseudotime") +
  ggtitle("PBS group")

p_sa <- plot_cells(cds_sa,
                    show_trajectory_graph = TRUE,
                    color_cells_by = "pseudotime") +
  ggtitle("SA group")

library(patchwork)
p_ctrl + p_sa

pdf("Trgv6_Trdv4_monocle3_trajectory_suppl.pdf", width = 12,height = 5)
print(p_ctrl + p_sa)
dev.off()
# monocle2----
detach("package:monocle3", unload = TRUE)
library(monocle)
counts <- data@assays$SCT@counts

# 2. 构建 phenotype 数据 (细胞信息)
pd <- new("AnnotatedDataFrame", data = data@meta.data)

# 3. 构建 feature 数据 (基因信息)
# rownames(counts) 必须是基因名
gene_ann <- data.frame(
  gene_short_name = rownames(counts),
  row.names = rownames(counts)
)
fd <- new("AnnotatedDataFrame", data = gene_ann)

# 4. 构建 cds 对象
cds <- newCellDataSet(
  counts,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size()  # 适用于 UMI count
)

# 5. 估计 size factors 和 dispersions（Monocle2 pipeline标准步骤）
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

## dimension reduciton
cds <- monocle::reduceDimension(cds, method = 'DDRTree')

## ordering cells
cds <- monocle::orderCells(cds)


qsave(cds, "Trgv6_Trdv4_monocle2_cds.qs")
cds = qread("Trgv6_Trdv4_monocle2_cds.qs")

p1 = monocle::plot_cell_trajectory(cds, color_by = "group") 
p2 = monocle::plot_cell_trajectory(cds, color_by = "group")  + facet_wrap(~group)
p3 = monocle::plot_cell_trajectory(cds, color_by = "Pseudotime")

pdf("all_monocle2_trajectory.pdf", width = 6,height = 5)
print(p1+ggtitle("monocle2_all_trajectory"))
print(p3+ggtitle("monocle2_all_pseudotime"))
dev.off()

pdf("all_monocle2_trajectory_suppl.pdf", width = 12,height = 5)
print(p2+ggtitle("monocle2_all_trajectory"))
dev.off()

my_genes <- c("HOPX", "MKI67", "EOMES", "NEUROD2", "SATB2")
cds_subset <- cds[my_genes,]
plot_genes_in_pseudotime(cds_subset, color_by = "cluster")

