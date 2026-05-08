getwd()
rm(list = ls())
setwd("/home/wangweiqi/Project/Lung/Lung/1_Preprocess")
library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(qs)

pbs = Read10X("../../raw/scRNA_Lung/sc-PBS.TenX.matrix/filtered_feature_bc_matrix")
pbs = CreateSeuratObject(counts = pbs,
                         project = "PBS",
                         min.cells = 3,
                         min.features = 200)

sa = Read10X("../../raw/scRNA_Lung/sc-SA.TenX.matrix/filtered_feature_bc_matrix")
sa = CreateSeuratObject(counts = sa,
                        project = "SA",
                        min.cells = 3,
                        min.features = 200)
data = merge(pbs,sa, add.cell.ids = c("pbs", "sa"), project ="merge")
data = JoinLayers(data)
#Basic QC----
##Mouse
data[["percent.mt"]] = PercentageFeatureSet(data, pattern = "^mt-")
data[["percent_ribo"]] =  PercentageFeatureSet(data, pattern = "^Mrp[sl]")
summary(data$percent.mt)
summary(data$percent_ribo)

##Plot----
pdf("before_qc_vln.pdf", width = 12, height = 12)
plot1 = VlnPlot(data, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo"), 
                alpha = 0.1, ncol = 2) 
plot2 = FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3 = FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "percent.mt")
#FeatureScatter(data, feature1 = "nFeature_RNA", feature2 = "percent.mt", split.by = "orig.ident")
plot1 + plot2 + plot3
dev.off()

hist(data$nFeature_RNA, breaks = 100)
hist(data$percent.mt, breaks = 100)

##Save----
qsave(data, "data_beforeqc.qs")
#data = qread("../1_Preprocess/data_beforeqc.qs")

#First_filter: nFeature_RNA and percent.mt----
selected_c = WhichCells(data, expression = nFeature_RNA > 1000)
#selected_c = WhichCells(data, expression = nFeature_RNA > 200 & nFeature_RNA < 2500 &)  #skip and run scriblet instead
selected_f = rownames(data)[Matrix::rowSums(data) > 3]
data.filt = subset(data, features = selected_f, cells = selected_c)
dim(data)

selected_mito = WhichCells(data.filt, expression = percent.mt < 5)
#selected_ribo = WhichCells(data.filt, expression = percent_ribo > 5)

# and subset the object to only keep those cells
data.filt = subset(data.filt, cells = selected_mito)
#data.filt = subset(data.filt, cells = selected_ribo)
dim(data.filt)

pdf("after_qc_vln.pdf", width = 12, height = 12)
plot1 = VlnPlot(data.filt, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo"), 
                alpha = 0.1, ncol = 2) 
plot2 = FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3 = FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot1 + plot2 + plot3
dev.off()

#Log_Normalize----
data.filt = NormalizeData(data.filt)

#CellCycleScoring----
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(Orthology.eg.db)

ConvertHumanGeneToMouse = function(humangene){
  humanid = mapIds(org.Hs.eg.db, humangene, "ENTREZID", "SYMBOL")
  mapped = select(Orthology.eg.db, humanid, "Mus_musculus","Homo_sapiens")
  names(mapped) = c("Homo_egid", "Mus_egid")
  mousegene = select(org.Mm.eg.db, as.character(mapped[,2]), "SYMBOL","ENTREZID")
  return(data.frame(Homo_symbol = humangene,
                    mapped,
                    Mus_symbol = mousegene[,2]))
}

ConvertMouseGeneToHuman = function(mousegene){
  mouseid = mapIds(org.Mm.eg.db, mousegene, "ENTREZID", "SYMBOL")
  mapped = select(Orthology.eg.db, mouseid, "Homo_sapiens","Mus_musculus")
  names(mapped) = c("Mus_egid","Homo_egid")
  humangene = select(org.Hs.eg.db, as.character(mapped[,2]), "SYMBOL","ENTREZID")
  return(data.frame(Mus_symbol = mousegene,
                    mapped,
                    Homo_symbol = humangene[,2]))
}

m.s.genes = ConvertHumanGeneToMouse(cc.genes.updated.2019$s.genes) %>% 
  pull(Mus_symbol) %>% na.omit() %>% unique()
m.g2m.genes = ConvertHumanGeneToMouse(cc.genes.updated.2019$g2m.genes) %>% 
  pull(Mus_symbol) %>% na.omit() %>% unique()

data.filt = CellCycleScoring(
  object = data.filt,
  g2m.features = m.g2m.genes,
  s.features = m.s.genes
)

#SCTransform----
data.filt = SCTransform(data.filt, vars.to.regress = c("S.Score", "G2M.Score"))
data.filt  = RunPCA(data.filt , features = VariableFeatures(object = data.filt ))
ElbowPlot(data.filt,ndims = 50)
min.pc = 30

data.filt = FindNeighbors(data.filt, dims = 1:min.pc, graph.name = c("SCT_data.filt_nn", "SCT_data.filt_snn"))
data.filt = FindClusters(data.filt, resolution = 0.5, graph.name = "SCT_data.filt_snn")
data.filt = FindClusters(data.filt, resolution = 0.3, graph.name = "SCT_data.filt_snn")
data.filt = RunUMAP(data.filt, dims = 1:min.pc)

DimPlot(data.filt, label = T, group.by = "SCT_data.filt_snn_res.0.5")
#Doublet rate----
source("~/Project/Lung/Lung/1_Preprocess/1_doublets.R")

VlnPlot(data.filt, c("scrublet_doublet_scores","scDblFinder.score"))
table(data.filt$SCT_data.filt_snn_res.0.3, data.filt$doubletfinder_predicted_doublets)
table(data.filt$scrublet_predicted_doublets, data.filt$scDblFinder.class)

##Save----
qsave(data.filt, "data_filt.qs")
DimPlot(data.filt, group.by = "orig.ident")
#data.filt = qread("data_filt.qs")

##Plot----
# Define common parameters
# Define parameters
data_object <- data.filt
pt_size <- 0.1
keep_scale <- "all"
order_points <- TRUE
legend_pos <- "right"

# Define features to plot
continuous_features <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo",
                         "scrublet_doublet_scores", "scDblFinder.score", "S.Score", "G2M.Score")
categorical_features <- c("SCT_data.filt_snn_res.0.5","SCT_data.filt_snn_res.0.3", "scrublet_predicted_doublets", "doubletfinder_predicted_doublets", 
                          "scDblFinder.class", "Phase")

# Function to create plots
create_plots <- function(seurat_obj, split_by_sample = FALSE, include_legend = TRUE, width = 5, height = 4) {
  plot_list <- list()
  
  # Continuous features
  for (feature in continuous_features) {
    p <- FeaturePlot(seurat_obj, feature, 
                     split.by = if(split_by_sample) "orig.ident" else NULL,
                     pt.size = pt_size, 
                     keep.scale = keep_scale, 
                     order = order_points)
    if (!include_legend) p <- p + NoLegend()
    plot_list[[feature]] <- p
  }
  
  # Categorical features  
  for (feature in categorical_features) {
    p <- DimPlot(seurat_obj, group.by = feature,
                 split.by = if(split_by_sample) "orig.ident" else NULL,
                 pt.size = pt_size,
                 label = if(grepl("snn_res", feature)) TRUE else FALSE)
    if (!include_legend) p <- p + NoLegend()
    plot_list[[feature]] <- p
  }
  
  return(plot_list)
}

# Generate and save plots
pdf("after_qc_umap_split.pdf", width = 10, height = 4)
plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = TRUE)
invisible(lapply(plots, print))
dev.off()

pdf("after_qc_umap_split_suppl.pdf", width = 8, height = 4)
suppl_plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = TRUE)
# Only categorical features for supplementary
for (feature in categorical_features) {
  print(suppl_plots[[feature]])
}
dev.off()

pdf("after_qc_umap_split_nolegend.pdf", width = 8, height = 4)
nolegend_plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = FALSE)
invisible(lapply(nolegend_plots, print))
dev.off()

pdf("after_qc_umap.pdf", width = 5, height = 4)
combined_plots <- create_plots(data_object, split_by_sample = FALSE, include_legend = TRUE)
invisible(lapply(combined_plots, print))
dev.off()

DimPlot(data.filt, cells = Cells(data.filt)[data.filt$SCT_data.filt_snn_res.0.3 %in% c("13", "18")], 
        group.by = "SCT_data.filt_snn_res.0.3")
#Second_filter: doublets----
##Filter doublets and regress out cell cycle----
data.filt$SCT_data.filt_snn_res.0.3
data.filt.regress = subset(data.filt, scDblFinder.class == "singlet" & 
                             `SCT_data.filt_snn_res.0.3` != "18" &
                             `SCT_data.filt_snn_res.0.3` != "21")
data.filt.regress$group = data.filt.regress$orig.ident
table(data.filt.regress$group)
table(data.filt.regress$SCT_data.filt_snn_res.0.3)
DimPlot(data.filt.regress)
#SCTransform----
data.filt.regress = SCTransform(data.filt.regress, vars.to.regress = c("S.Score", "G2M.Score"))
data.filt.regress  = RunPCA(data.filt.regress , features = VariableFeatures(object = data.filt.regress ))
ElbowPlot(data.filt.regress,ndims = 50)
min.pc = 30
data.filt.regress = FindNeighbors(data.filt.regress, dims = 1:min.pc, 
                                  graph.name = c("SCT_data.filt.regress_nn", "SCT_data.filt.regress_snn"))
data.filt.regress = FindClusters(data.filt.regress, resolution = 0.5, graph.name = "SCT_data.filt.regress_snn")
data.filt.regress = FindClusters(data.filt.regress, resolution = 0.3, graph.name = "SCT_data.filt.regress_snn")
data.filt.regress = RunUMAP(data.filt.regress, dims = 1:min.pc)

DimPlot(data.filt.regress,group.by =  "Phase", split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt.regress, group.by = "SCT_data.filt.regress_snn_res.0.5", label = T) + 
  DimPlot(data.filt.regress, group.by = "SCT_data.filt.regress_snn_res.0.3", label = T)
##Save----
qsave(data.filt.regress, "data_filt_regress.qs")

pdf("after_qc_regress_vln.pdf", width = 12, height = 12)
Idents(data.filt.regress) = data.filt.regress$group
plot1 = VlnPlot(data.filt.regress, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo"), 
                alpha = 0.1, ncol = 2) 
plot2 = FeatureScatter(data.filt.regress, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3 = FeatureScatter(data.filt.regress, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot1 + plot2 + plot3
dev.off()


##Plot----
# Define common parameters
# Define parameters
data_object <- data.filt.regress

continuous_features <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo",
                         "scrublet_doublet_scores", "scDblFinder.score", "S.Score", "G2M.Score")
categorical_features <- c("SCT_data.filt.regress_snn_res.0.5","SCT_data.filt.regress_snn_res.0.3", 
                          "SCT_data.filt_snn_res.0.5","SCT_data.filt_snn_res.0.3",
                          "scrublet_predicted_doublets", "doubletfinder_predicted_doublets", 
                          "scDblFinder.class", "Phase")


# Generate and save plots
pdf("after_qc_regress_umap_split.pdf", width = 10, height = 4)
plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = TRUE)
invisible(lapply(plots, print))
dev.off()

pdf("after_qc_regress_umap_split_suppl.pdf", width = 8, height = 4)
suppl_plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = TRUE)
# Only categorical features for supplementary
for (feature in categorical_features) {
  print(suppl_plots[[feature]])
}
dev.off()

pdf("after_qc_regress_umap_split_nolegend.pdf", width = 8, height = 4)
nolegend_plots <- create_plots(data_object, split_by_sample = TRUE, include_legend = FALSE)
invisible(lapply(nolegend_plots, print))
dev.off()

pdf("after_qc_regress_umap.pdf", width = 5, height = 4)
combined_plots <- create_plots(data_object, split_by_sample = FALSE, include_legend = TRUE)
invisible(lapply(combined_plots, print))
dev.off()

