rm(list = ls())
gc()
getwd()
setwd("./2_Annotation")
library(Seurat)
library(dplyr)
library(ggplot2)

data = readRDS("../1_Preprocess/data_filt_regress.rds")
DefaultAssay(data) = "RNA"
gene = c(#αβ_α
  "Trac",
  #αβ_β
  "Trbc1", "Trbc2",
  #γδ_γ
  "Trgc1", "Trgc2", "Trgc3", "Trgc4",
  #γδ_δ
  "Trdc")
FeaturePlot(data, gene, reduction = "umap",
pt.size = 0.1,order = T)& theme(legend.position = "right")
pdf("./241128/markerαβ_exp_fp.pdf", width = 12, height = 10)
FeaturePlot(data, gene, reduction = "umap",
            pt.size = 0.1,order = T)& theme(legend.position = "right")
FeaturePlot(data, gene, reduction = "umap",
            pt.size = 0.1,order = F)& theme(legend.position = "right")
dev.off()

pdf("./241128/markerαβ_exp_dp_07.pdf", width = 5, height = 6)
DotPlot(data,gene, group.by = "SCT_snn_res.0.7")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("./241128/markerαβ_exp_dp_03.pdf", width = 5, height = 5)
DotPlot(data,gene, group.by = "SCT_snn_res.0.3")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()

tmp = DotPlot(data,gene, group.by = "SCT_snn_res.0.7")

#Auto----
setwd("./Auto_anno")
library(celldex)
library(SingleR)
MRD = celldex::MouseRNAseqData() 
IGD = celldex::ImmGenData()

DefaultAssay(data) = "SCT"
data4SingleR = GetAssayData(data, layer = "data")  
table(MRD$label.main)
table(IGD$label.main)
data_mrd = SingleR(test = data4SingleR, ref = MRD, labels = MRD$label.main)  #
data_igd = SingleR(test = data4SingleR, ref = IGD, labels = IGD$label.main)  #
data_igd_fine = SingleR(test = data4SingleR, ref = IGD, labels = IGD$label.fine)  #
data$mrd_pre = data_mrd$pruned.labels
data$mrd_score = data_mrd$scores
data$mrd_delta = data_mrd$delta.next
data$igd_pre = data_igd$pruned.labels
data$igd_score = data_igd$scores
data$igd_delta = data_igd$delta.next
data$igd_fine_pre = data_igd_fine$pruned.labels
data$igd_fine_score = data_igd_fine$scores
data$igd_fine_delta = data_igd_fine$delta.next

pdf("auto_anno_main.pdf", width = 6, height = 5)
#MRD
DimPlot(data, group.by = "mrd_pre", label = T, repel = T)
plotDeltaDistribution(data_mrd, ncol = 3)
FeaturePlot(data, c("mrd_score"))
FeaturePlot(data, c("mrd_delta"))
#IGD
DimPlot(data, group.by = "igd_pre", label = T, repel = T)
plotDeltaDistribution(data_igd, ncol = 4)
FeaturePlot(data, c("igd_score"))
FeaturePlot(data, c("igd_delta"))
dev.off()

pdf("auto_anno_main_diag.pdf", width = 10, height = 5)
p = plotScoreHeatmap(data_mrd)
print(p)
p = plotScoreHeatmap(data_igd)
print(p)
dev.off()

pdf("auto_anno_fine.pdf", width = 15, height = 15)
DimPlot(data, group.by = "igd_fine_pre",reduction = "umap", label = T, repel = T)+
  NoLegend()
plotDeltaDistribution(data_igd_fine,n =10)
FeaturePlot(data, reduction = "umap",c("igd_fine_score"))
FeaturePlot(data, reduction = "umap",c("igd_fine_delta"))
dev.off()
pdf("auto_anno_fine_diag.pdf", width = 20, height = 10)
p = plotScoreHeatmap(data_igd_fine)
print(p)
dev.off()

mrd_pre_table = table(data$mrd_pre)
igd_pre_table = table(data$igd_pre)
igd_fine_pre_table = table(data$igd_fine_pre)
table = c(1,mrd_pre_table,2,igd_pre_table,3,igd_fine_pre_table)
df = data.frame(name = names(table), num = table)
write.csv(df, "auto_anno_stat.csv")

saveRDS(data_igd, "auto_anno_igd.rds")
saveRDS(data_mrd, "auto_anno_mrd.rds")
saveRDS(data_igd_fine, "auto_anno_igd_fine.rds")

#Manual----
setwd("./Manual_anno")
DefaultAssay(data) = "RNA"
pdf("Manu_anno_fp.pdf", width = 10, height = 3)
#Bcellmarker
genes = c("Cd19", "Cd79a", "Ms4a1") #w = 10, h = 3
FeaturePlot(data,genes, pt.size = 0.1,ncol = 3, 
            reduction = "umap",order = T)&
  theme(legend.position = "right")
#Monomarker
genes = c("Itgam", "Cd68", "Csf1r") #w = 10, h = 3
FeaturePlot(data,genes, pt.size = 0.1,ncol = 3, 
            reduction = "umap",order = T)&
  theme(legend.position = "right")
#Tmarker

genes = c("Cd3e","Cd4","Cd8a") #w = 10, h = 3
FeaturePlot(data,genes, pt.size = 0.1,ncol = 3, 
            reduction = "umap",order = T)&
  theme(legend.position = "right")
genes = c("Nkg7","Klrk1", "Klrb1c") #w = 10, h = 3
FeaturePlot(data,genes, pt.size = 0.1,ncol = 3, 
            reduction = "umap",order = T)&
  theme(legend.position = "right")
dev.off()

#Remove non-T cell----
DimPlot(data,reduction = "umap",group.by =  "SCT_snn_res.0.7",label = T,
        pt.size = 0.1)& theme(legend.position = "right")
`%!in%` = Negate(`%in%`)
data.sub = subset(data,`SCT_snn_res.0.7` %!in% c(10,12,16,17,19))   #remove 16 250330----
DimPlot(data.sub,reduction = "umap",group.by =  "SCT_snn_res.0.7",label = T,
        pt.size = 0.1)& theme(legend.position = "right")

data.sub = SCTransform(data.sub, vars.to.regress = c("S.Score", "G2M.Score"))
data.sub  = RunPCA(data.sub , features = VariableFeatures(object = data.sub ))
ElbowPlot(data.sub,ndims = 50)
min.pc = 30
data.sub = FindNeighbors(data.sub, dims = 1:min.pc)
data.sub = FindClusters(data.sub, resolution = 0.7)
data.sub = FindClusters(data.sub, resolution = 0.3)
data.sub = RunUMAP(data.sub, dims = 1:min.pc)

#Dimplot----
pdf("subsetT_umap_250330.pdf", width = 6, height = 5)
DimPlot(data.sub,group.by =  "SCT_snn_res.0.7", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
DimPlot(data.sub,group.by =  "SCT_snn_res.0.3", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()

pdf("subsetT_umap_split_250330.pdf", width = 10, height = 5)
DimPlot(data.sub,group.by =  "SCT_snn_res.0.7", label = T, split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
DimPlot(data.sub,group.by =  "SCT_snn_res.0.3", label = T, split.by = "group",
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()

#Marker exp----
gene = c(#αβ_α
  "Trac",
  #αβ_β
  "Trbc1", "Trbc2",
  #γδ_γ
  "Trgc1", "Trgc2", "Trgc3", "Trgc4",
  #γδ_δ
  "Trdc")
pdf("./250330/markerαβ_exp_dp_03.pdf", width = 5, height = 5)
DotPlot(data.sub,gene, group.by = "SCT_snn_res.0.3")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("./250330/markerαβ_exp_dp_07.pdf", width = 5, height = 6)
DotPlot(data.sub,gene, group.by = "SCT_snn_res.0.7")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()

pdf("./250330/markerαβ_exp_fp_order_notorder.pdf", width = 12, height = 10)
FeaturePlot(data.sub, gene, reduction = "umap",
            pt.size = 0.1,order = T)& theme(legend.position = "right")
FeaturePlot(data.sub, gene, reduction = "umap",
            pt.size = 0.1,order = F)& theme(legend.position = "right")
dev.off()

gene = c("Trgv1","Trgv2","Trgv3","Trgv4","Trgv5","Trgv6","Trgv7")
pdf("./250330/marker1_exp_dp_03.pdf", width = 5, height = 5)
DotPlot(data.sub,gene, group.by = "SCT_snn_res.0.3")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()
pdf("./250330/marker1_exp_dp_07.pdf", width = 5, height = 6)
DotPlot(data.sub,gene, group.by = "SCT_snn_res.0.7")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1, vjust = 1))
dev.off()

pdf("./250330/marker1_exp_fp_order_notorder.pdf", width = 12, height = 10)
FeaturePlot(data.sub, gene, reduction = "umap",
            pt.size = 0.1,order = T)& theme(legend.position = "right")
FeaturePlot(data.sub, gene, reduction = "umap",
            pt.size = 0.1,order = F)& theme(legend.position = "right")
dev.off()


setwd("./250330")
#FindMarker----
Idents(data.sub) = data.sub$SCT_snn_res.0.7
table(data.sub$SCT_snn_res.0.7)
marker1 = FindAllMarkers(data.sub, only.pos = T)
write.csv(marker1, "markers_cluster_res07.csv")

Idents(data.sub) = data.sub$SCT_snn_res.0.3
marker2 = FindAllMarkers(data.sub, only.pos = T)
write.csv(marker2, "markers_cluster_res03.csv")

#GO----
library(clusterProfiler)
library(KEGG.db)
library(org.Mm.eg.db)
library(AnnotationHub)
library(ggplot2)
library(stringr)

kegg_res = list()
go_res = list()
res = "03" #change
marker = marker2 #change
celltype = levels(data.sub$SCT_snn_res.0.3) #change

for ( i in celltype){
  deg = marker %>% filter(cluster == i)  %>% filter(p_val_adj <0.01 & abs(avg_log2FC) > 0.25) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
  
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

saveRDS(kegg_res, paste0("marker_res", res, "_kegg_res.rds"))
saveRDS(go_res, paste0("marker_res", res, "_go_res.rds"))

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

saveRDS(data.sub, "data_subsetT.rds")

#Remove non-T cell second round----
#Results after 250330 have remove non-T cell for second round
saveRDS(data.sub, "data_subsetT_250330.rds")
