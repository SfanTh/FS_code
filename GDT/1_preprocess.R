getwd()
rm(list = ls())
setwd("/home/wangweiqi/Project/Lung/1_Preprocess")
library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
pbs = Read10X("../raw/PBS.matrix/")
pbs = CreateSeuratObject(counts = pbs,
                         project = "PBS",
                         min.cells = 3,
                         min.features = 200)

sa = Read10X("../raw/SA.matrix/")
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

##Save----
saveRDS(data, "data.rds")

#First_filter----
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

#Reduction----
#data.filt = ScaleData(data, vars.to.regress = c("S.Score", "G2M.Score"), features = rownames(data))
data.filt = ScaleData(data.filt,  features = rownames(data.filt))
data.filt = FindVariableFeatures(data.filt)
data.filt  = RunPCA(data.filt , features = VariableFeatures(object = data.filt ))
ElbowPlot(data.filt,ndims = 50)
min.pc = 30
data.filt = FindNeighbors(data.filt, dims = 1:min.pc)
data.filt = FindClusters(data.filt, resolution = 0.7)
data.filt = RunUMAP(data.filt, dims = 1:min.pc)
data.filt = RunTSNE(data.filt, dims = 1:min.pc) 

#Doublet----
#write files for scrublet
matrix = Matrix(data@assays$RNA@layers[["counts"]],dimnames = list(rownames(data@assays$RNA@layers[["counts"]]), colnames(data@assays$RNA@layers[["counts"]])),sparse = T)
writeMM(matrix, file="matrix.mtx", row.names = F, col.names = F)
write.csv(rownames(data), "feature.csv")
write.csv(colnames(data), "cell.csv")
dim(matrix)

doublet_scores = read.csv("doublet_scores.csv")
predicted_doublets = read.csv("predicted_doublets.csv")

rownames(doublet_scores) = colnames(data)
rownames(predicted_doublets) = colnames(data)
doublet_scores = doublet_scores[colnames(data.filt),]
data.filt$doublet_scores = doublet_scores
predicted_doublets = predicted_doublets[colnames(data.filt),]
data.filt$predicted_doublets = predicted_doublets

##Save----
#saveRDS(data.filt, "data_filt.rds")
DimPlot(data.filt, group.by = "orig.ident")


##Plot----
pdf("after_qc_umap_split.pdf", width = 8, height = 3)
FeaturePlot(data.filt,"nCount_RNA",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"nFeature_RNA",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"percent.mt",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"percent_ribo",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"doublet_scores",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt,group.by = "predicted_doublets",split.by = "orig.ident",
        pt.size = 0.1)& theme(legend.position = "right")
FeaturePlot(data.filt,"S.Score",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"G2M.Score",split.by = "orig.ident",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt,group.by =  "Phase",split.by = "orig.ident",
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()
pdf("after_qc_umap_split_suppl.pdf", width = 6, height = 3)
DimPlot(data.filt,group.by = "predicted_doublets",split.by = "orig.ident",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt,group.by =  "Phase",split.by = "orig.ident",
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()



pdf("after_qc_umap.pdf", width = 5, height = 4)
FeaturePlot(data.filt,"nCount_RNA",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"nFeature_RNA",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"percent.mt",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"percent_ribo",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"doublet_scores",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt,group.by = "predicted_doublets",
        pt.size = 0.1)& theme(legend.position = "right")
FeaturePlot(data.filt,"S.Score",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt,"G2M.Score",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt,group.by =  "Phase",
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()


#Second_filter----
##Filter doublets and regress out cell cycle----
data.filt.regress = subset(data.filt, predicted_doublets == "False")
data.filt.regress$group = data.filt.regress$orig.ident
table(data.filt.regress$group)


#SCTransform----
data.filt.regress = SCTransform(data.filt.regress, vars.to.regress = c("S.Score", "G2M.Score"))
data.filt.regress  = RunPCA(data.filt.regress , features = VariableFeatures(object = data.filt.regress ))
ElbowPlot(data.filt.regress,ndims = 50)
min.pc = 30
data.filt.regress = FindNeighbors(data.filt.regress, dims = 1:min.pc)
data.filt.regress = FindClusters(data.filt.regress, resolution = 0.7)
data.filt.regress = FindClusters(data.filt.regress, resolution = 0.3)
data.filt.regress = RunUMAP(data.filt.regress, dims = 1:min.pc)

DimPlot(data.filt.regress,group.by =  "Phase", split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt.regress, group.by = "SCT_snn_res.0.7", label = T) + 
  DimPlot(data.filt.regress, group.by = "SCT_snn_res.0.3", label = T)
##Save----
#saveRDS(data.filt.regress, "data_filt_regress.rds")

pdf("after_qc_regress_vln.pdf", width = 12, height = 12)
Idents(data.filt.regress) = data.filt.regress$group
plot1 = VlnPlot(data.filt.regress, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent_ribo"), 
                alpha = 0.1, ncol = 2) 
plot2 = FeatureScatter(data.filt.regress, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3 = FeatureScatter(data.filt.regress, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot1 + plot2 + plot3
dev.off()

##Plot----
pdf("after_qc_regress_umap_split.pdf", width = 8, height = 3)
FeaturePlot(data.filt.regress,"nCount_RNA",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"nFeature_RNA",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"percent.mt",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"percent_ribo",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"doublet_scores",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by = "predicted_doublets",split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"S.Score",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"G2M.Score",split.by = "group",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by =  "Phase",split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()

pdf("after_qc_regress_umap_split_suppl.pdf", width = 6, height = 3)
DimPlot(data.filt.regress,group.by = "predicted_doublets",split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by =  "Phase",split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()

pdf("after_qc_regress_umap.pdf", width = 5, height = 4)
FeaturePlot(data.filt.regress,"nCount_RNA",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"nFeature_RNA",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"percent.mt",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"percent_ribo",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"doublet_scores",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by = "predicted_doublets",
        pt.size = 0.1)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"S.Score",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
FeaturePlot(data.filt.regress,"G2M.Score",
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by =  "Phase",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by =  "group",
        pt.size = 0.1)& theme(legend.position = "right")
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.0.7", label = T, shuffle = T,
        pt.size = 0.1)& theme(legend.position = "right")
dev.off()


pdf("after_qc_regress_umap_cluster.pdf", width = 6, height = 5)
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.0.7", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20)) 
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.0.3", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()
pdf("after_qc_regress_umap_cluster_split.pdf", width = 10, height = 5)
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.0.7", label = T, split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.0.3", label = T, split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()


DefaultAssay(data.filt.regress) = "RNA"

gene = c("Trgv1","Trgv2","Trgv3","Trgv4","Trgv5","Trgv6","Trgv7")

pdf("marker1_exp_fp.pdf", width = 12, height = 10)
FeaturePlot(data.filt.regress, c("Trgv1","Trgv2","Trgv3","Trgv4","Trgv5","Trgv6","Trgv7"),
            pt.size = 0.1,keep.scale = "all",order = T)& theme(legend.position = "right")
dev.off()
pdf("marker1_exp_dp_03.pdf", width = 5, height = 5)
DotPlot(data.filt.regress, gene, group.by = "SCT_snn_res.0.3")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("marker1_exp_dp_07.pdf", width = 5, height = 6)
DotPlot(data.filt.regress, gene, group.by = "SCT_snn_res.0.7")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("marker1_exp_dp_group.pdf", width = 5, height = 4)
DotPlot(data.filt.regress, gene, group.by = "group")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()

gene = c("Il17a", "Ifng", "Gzmb", "Prf1", "Il2", "Tnf",
         "Ccr7", "Cxcr6", "Cd44", "Sell", "Il7r", "Cd69", "Itgae", "Lck", "Cd3e", "Cd3d", "Cd28",
         "Ccr2", "Cxcr3", "Il23r", "Il1r1", "Tlr2", "Tlr4", "Il6ra" )
pdf("marker2_exp_fp.pdf", width = 16, height = 20)
FeaturePlot(data.filt.regress, gene, reduction = "umap",
            pt.size = 0.1,order = T)& theme(legend.position = "right")
dev.off()
pdf("marker2_exp_dp_03.pdf", width = 10, height = 5)
DotPlot(data.filt.regress, gene, group.by = "SCT_snn_res.0.3")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("marker2_exp_dp_07.pdf", width = 10, height = 6)
DotPlot(data.filt.regress, gene, group.by = "SCT_snn_res.0.7")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("marker2_exp_dp_group.pdf", width = 10, height = 4)
DotPlot(data.filt.regress, gene, group.by = "group")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()



#FindMarker----
Idents(data.filt.regress) = data.filt.regress$SCT_snn_res.0.7
table(data.filt.regress$SCT_snn_res.0.7)
marker = FindAllMarkers(data.filt.regress, only.pos = T)
write.csv(marker, "markers_cluster20.csv")

Idents(data.filt.regress) = data.filt.regress$SCT_snn_res.0.3
marker = FindAllMarkers(data.filt.regress, only.pos = T)
write.csv(marker, "markers_cluster14.csv")

#GO----
setwd("/home/wangweiqi/Project/Lung/1_preprocess/241110")
library(clusterProfiler)
library(KEGG.db)
library(org.Mm.eg.db)
library(AnnotationHub)
library(ggplot2)
library(stringr)
data.filt.regress = readRDS("data_filt_regress.rds")

kegg_res = list()
go_res = list()
res = "03"
marker = read.csv("./241104/markers_cluster20.csv")
celltype = levels(data.filt.regress$SCT_snn_res.0.7)

for ( i in celltype){
  deg = marker %>% filter(cluster == i)  %>% filter(p_val_adj <0.01) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
  
  genelist = deg %>% bitr(fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Mm.eg.db")
  
  ekegg = enrichKEGG(gene = genelist$ENTREZID,
                     keyType = 'kegg', 
                     organism = 'mm',
                     pvalueCutoff = 0.05,
                     pAdjustMethod= "BH",
                     qvalueCutoff = 0.2,
                     use_internal_data=T)
  ego = enrichGO(gene = genelist$ENTREZID,
                 'org.Mm.eg.db',
                 keyType = "ENTREZID",
                 ont = "BP",
                 pvalueCutoff = 0.05,
                 pAdjustMethod = "BH",
                 qvalueCutoff = 0.2,
                 minGSSize = 10,
                 maxGSSize = 500)
  kegg_res[[i]] = ekegg
  go_res[[i]] = ego
}

saveRDS(kegg_res, "marker_res07_kegg_res.rds")
saveRDS(go_res, "marker_res07_go_res.rds")

kegg_res = readRDS("marker_res07_kegg_res.rds")
go_res = readRDS("marker_res07_go_res.rds")
res = "07"

for (i in celltype) {
  if (dim(go_res[[i]])[1]>0) {
    dotplot(go_res[[i]], showCategory = 15, title = paste0(i, "_GO")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./marker_res", res, "_enrich/", i, "_DEG_go.jpg"), width = 8, height = 10)
    write.csv(go_res[[i]]@result, paste0("./marker_res", res, "_enrich/", i, "_DEG_go.csv"))
  }
  
  if (dim(kegg_res[[i]])[1]>0) {
    dotplot(kegg_res[[i]], showCategory = 15, title = paste0(i, "_KEGG")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./marker_res", res, "_enrich/", i, "_DEG_kegg.jpg"), width = 8, height = 10)
    write.csv(kegg_res[[i]]@result, paste0("./marker_res", res, "_enrich/", i, "_DEG_kegg.csv"))
  }
}

#FindCluster higher res----
data.filt.regress = FindClusters(data.filt.regress, resolution = 5)
DotPlot(data.filt.regress, gene, group.by = "SCT_snn_res.2",cluster.idents = T)+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
pdf("./241110/finercluster_umap.pdf", width = 8, height = 6)
DimPlot(data.filt.regress,group.by =  "SCT_snn_res.5", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")#+
  #theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()

#Combine cluster to Trgv6 cluster----
Idents(data.filt.regress) = data.filt.regress$SCT_snn_res.0.3
table(data.filt.regress$SCT_snn_res.0.3)
data.filt.regress = RenameIdents(data.filt.regress,`0` = "Trgv6",`1` = "1",`2` = "Trgv6",
             `3` = "3",`4` = "4",`5` = "5",
             `6` = "Trgv6",`7` = "7",`8` = "Trgv6",`9` = "9",
             `10` = "10",`11` = "11",`12` = "12", 
             `13` = "13",`14` = "14",`15` = "Trgv6",
             `16` = "16", `17` = "17", `18` = "18", `19` = "19")
marker = FindMarkers(data.filt.regress,ident.1 = "0", only.pos = F)
marker$gene = rownames(marker)
write.csv(marker, paste0("./241110/markers_Trgv6_res",res,"_deg.csv"))


marker = read.csv(paste0("./241110/markers_Trgv6_res",res,"_deg.csv"))
deg = marker %>% filter(p_val_adj <0.01&avg_log2FC >0) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
genelist = deg %>% bitr(fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Mm.eg.db")
ekegg = enrichKEGG(gene = genelist$ENTREZID,
                   keyType = 'kegg', 
                   organism = 'mm',
                   pvalueCutoff = 0.05,
                   pAdjustMethod= "BH",
                   qvalueCutoff = 0.2,
                   use_internal_data=T)
ego = enrichGO(gene = genelist$ENTREZID,
               'org.Mm.eg.db',
               keyType = "ENTREZID",
               ont = "BP",
               pvalueCutoff = 0.05,
               pAdjustMethod = "BH",
               qvalueCutoff = 0.2,
               minGSSize = 10,
               maxGSSize = 500)
enrich_list = list(ego,ekegg)
saveRDS(enrich_list, paste0("Trgv6_marker_res",res,"_kegg_res.rds"))

write.csv(ego@result, paste0("./marker_res",res,"_enrich/","Trgv6","_DEG_go.csv"))
write.csv(ekegg@result, paste0("./marker_res",res,"_enrich/","Trgv6","_DEG_kegg.csv"))
dotplot(ego, showCategory = 15, title = paste0("Trgv6", "_GO")) +
  scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
ggsave(paste0("./marker_res", res, "_enrich/", "Trgv6", "_DEG_go.jpg"), width = 8, height = 10)
dotplot(ekegg, showCategory = 15, title = paste0("Trgv6", "_KEGG")) +
  scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
ggsave(paste0("./marker_res", res, "_enrich/", "Trgv6", "_DEG_kegg.jpg"), width = 8, height = 10)

saveRDS(data.filt.regress, "data.filt.regress.rds")
