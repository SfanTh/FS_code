getwd()
rm(list = ls())
setwd("~/Project/Lung/Lung/2_Annotation")
library(Seurat)
library(dplyr)
library(ggplot2)
library(Nebulosa)
library(qs)
source("~/CCC/supple_function/ConvertMouse-HumanGene0917.R")
#data = qread("../1_Preprocess/data_filt.qs")
data = qread("../1_Preprocess/data_filt_regress.qs")
Idents(data) = data$SCT_data.filt.regress_snn_res.0.5
DimPlot(data, label = T)
DimPlot(data, group.by =  c("scrublet_predicted_doublets", "doubletfinder_predicted_doublets"))


FeaturePlot(data, c("Ptprc","Pdgfra","Cdh5","Acta2"))
FeaturePlot(data, c("Epcam", "Krt8", "Krt18", "Krt19"))
FeaturePlot(data, c("Cdx2", "Fabp1", "Fabp2", "Apoa1", "Apoa4", "Vil1",
                    "Ceaacam5", "Birc5", "Mmp7", "Lgr5", "Reg4"), order = T)

DefaultAssay(data) = "SCT"
FeaturePlot(data, c("Mki67", "Top2a", "Pcna"))
FeaturePlot(data, c("Ptprc","Adgre1","Cd68","C1qa","C1qb","C1qc",
      "Epcam", "Krt8", "Krt18", "Cdh1","Krt19",
      "Fabp1", "Slc9a4", "Reg4"))

genelist = c("Ptprc","Adgre1","Cd68",
             "Fabp1", "Slc9a4", "Reg4",
             "Epcam", "Krt8", "Krt18", "Cdh1","Krt19")
ncol = 3
nrow <- ceiling(length(genelist) / ncol)

pdf_width <- 4 * ncol
pdf_height <- 3 * nrow
pdf("cluster4_featureplot.pdf", height = pdf_height, width = pdf_width)
FeaturePlot(data, c("Ptprc","Adgre1","Cd68",
                    "Fabp1", "Slc9a4", "Reg4",
                    "Epcam", "Krt8", "Krt18", "Cdh1","Krt19"), ncol = 3)
dev.off()
#plot_density(data, c("Ptprc"),size = 0.3))

source("~/Project/Pipeline/Densityplot.R")
save_gene_density_grid(data, c("Ptprc","Adgre1","Cd68",
                               "Fabp1", "Slc9a4", "Reg4",
                               "Epcam", "Krt8", "Krt18", "Cdh1","Krt19"), 
                       "cluster4_densityplot.pdf")

Dotplot(data, c("Ptprc","Adgre1","Cd68",
                "Fabp1", "Slc9a4", "Reg4",
                "Epcam", "Krt8", "Krt18", "Cdh1","Krt19"))

DotPlot(data, c("Ptprc","Epcam","Pdgfra","Cdh5","Krt8", "Krt18", "Krt19"),
        cluster.idents = T)
table(Idents(data))
allmarker = FindAllMarkers(data, only.pos = T)
write.csv(allmarker, "anno_marker_cluster03.csv")
deg = allmarker %>%
  group_by(cluster)%>%
  top_n(n = 50, wt = avg_log2FC)
deg %>% filter(cluster == 13) %>% pull(gene)

deg = marker %>% filter(cluster == i)  %>% filter(p_val_adj <0.01 & abs(avg_log2FC) > 0.25) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
DimPlot(data, label = T)
manuel_marker = c("Ptprc", 
  "Cd79a", "Ms4a1", #B cell
  "Cd3e", "Cd4", "Cd8a", "Cd8b", #T cell
  "Gzma","Cd7","Cst7","Nkg7","Ctsw","Ccl5","Gzmb","Prf1", # NK
  "S100a8", "S100a9", "Ly6g", "Csf3r", "Retnlg", #Neutrophil
  "Acp5","C1qa","C1qb","Vsig4","Marco","Olr1","Apoc1","Slco2b1","Gpd1","Itgax", #Macro
  "Cldn5","Aqp1","Pecam1","Npdc1","Vwf","Gng11","Ramp2","Igfbp7","Clec14a", # Endo
  "Tpm2","Dcn","Mgp","Sparc","Cald1","Lum","Tagln","Igfbp7","Col1a2","C1s2", #Stroma
  "Epcam", "Krt8", "Krt18", "Krt19" #Epi
  )

homo_marker = ConvertHumanGeneToMouse(c("VWA5A", "RGS13", "C1orf186", "HPGDS", 
                                        "CPA3", "GATA2", "MS4A2", "KIT", "TPSAB1", "TPSB2")) 
homo_marker$Mus_symbol
converted_marker = c("Cd2","Gzma","Cd7","Coro1a","Nkg7","Cxcr4","Cd3d","Ccl5" )
FeaturePlot(data, converted_marker)
DotPlot(data, mast_markers)

macrophage_markers <- c("Adgre1", "Cd68", "Csf1r", "Mertk") # 泛巨噬细胞
m2_markers <- c(    ) # M2型
phagocytosis_markers <- c("Mfge8", "Tyrobp", "Trem2") # 吞噬功能
colon_cancer_markers <- c("Cdx2", "Krt20", "Cea", "Muc2") # 结肠癌标记
type2_markers <- c("Il1rl1", "Il5", "Ccr8", "Il17rb")
ilc2_markers <- c("Il1rl1", "Il5", "Il13", "Rora")
th2_markers <- c("Il5", "Il4", "Il13", "Gata3")
treg_markers <- c("Ccr8", "Foxp3", "Il2ra")
mesothelial_markers <- c("Wt1", "Msln", "Upk3b", "Muc16")
epithelial_markers <- c("Epcam", "Krt19")
fibroblast_markers <- c("Col1a1", "Pdgfra")
mast_markers <- c("Fcer1a", "Cpa3", "Kit","Rgs13","Hpgds", "Gata2", "Ms4a2")

data = RenameIdents(data,`0` = "B cell",`1` = "T cell",`2` = "Endothelial",
       `3` = "Stroma",  `4` = "immune",`5` = "NK",`6` = "T cell",
       `7` = "Neutrophils",`8` = "Myeloid",`9` = "DC", `10` = "Macrophages",
       `11` = "Endothelial", `12` = "AT2",`13` = "Endothelial",`14` = "DC",
       `15` = "Stroma", `16` = "Type2_Immune_Cells",`17` = "Endothelial",`18` = "Epithelial",
       `19` = "mesothelial cells", `20` = "mast cells")

data = RenameIdents(data,
                    `0` = "B Cell", 
                    `1` = "T Cell", 
                    `2` = "Endothelial Cell",
                    `3` = "Stromal Cell",  
                    `4` = "Immune Cell",
                    `5` = "NK Cell",
                    `6` = "T Cell",
                    `7` = "Neutrophil", 
                    `8` = "Myeloid Cell",
                    `9` = "Dendritic Cell", 
                    `10` = "Macrophage",
                    `11` = "Endothelial Cell", 
                    `12` = "AT2 Cell",
                    `13` = "Endothelial Cell",
                    `14` = "Dendritic Cell",
                    `15` = "Stromal Cell", 
                    `16` = "Type2 Immune Cell",
                    `17` = "Endothelial Cell",
                    `18` = "Epithelial Cell",
                    `19` = "Mesothelial Cell", 
                    `20` = "Mast Cell"
)

# Major celltype 1----
classic_markers <- list(
  Epithelial = c("Epcam", "Krt8", "Krt18", "Sftpc", "Scgb1a1"),
  Mesenchymal = c("Vim", "Pdgfra", "Col1a1", "Acta2", "Msln"),
  Endothelial = c("Pecam1", "Cdh5", "Eng", "Vwf"),
  Immune = c("Ptprc", "Cd3e", "Cd19", "Adgre1", "Ly6g", "Cpa3")
)

# 使用DotPlot可视化
DotPlot(data, features = classic_markers, dot.scale = 8) + 
  RotatedAxis()
ggsave("4major_celltype_classic_dotplot.pdf", width = 10, height = 8)

homo_markers <- list(
  Immune = c("LCP1", "CD53", "PTPRC", "COTL1", "CXCR4", "GMFG", "FCER1G", "LAPTM5", "SRGN", "CD52"),
  Epithelial = c("KRT7", "PIGR", "ELF3", "CYB5A", "KRT8", "KRT19", "TACSTD2", "MUC1", "S100A14", "CXCL17"),
  Endothelial = c("PTRF", "CLDN5", "AQP1", "PECAM1", "NPDC1", "VWF", "GNG11", "RAMP2", "IGFBP7", "CLEC14A"),
  Mesenchymal = c("TPM2", "DCN", "MGP", "SPARC", "CALD1", "LUM", "TAGLN", "IGFBP7", "COL1A2", "C1S")
)
converted_markers = ConvertHumanGeneToMouse(unlist(homo_markers))
converted_markers$Mus_symbol
mus_markers <- list(
  Epithelial = c("Krt7","Pigr","Elf3","Cyb5a","Krt8","Krt19","Tacstd2","Muc1","S100a14","Cxcl17"),
  Mesenchymal = c("Tpm2","Dcn","Mgp","Sparc","Cald1","Lum","Tagln","Col1a2","C1s2"),
  Endothelial = c("Cldn5","Aqp1","Pecam1","Npdc1","Vwf","Gng11","Ramp2","Igfbp7","Clec14a"),
  Immune = c("Lcp1","Cd53","Ptprc","Cotl1","Cxcr4","Gmfg","Fcer1g","Laptm5","Srgn","Cd52")
)

DotPlot(data, features = mus_markers, dot.scale = 8) + 
  RotatedAxis()

ggsave("4major_celltype_azimuth_dotplot.pdf", width = 15, height = 8)

DimPlot(data, group.by = "SCT_data.filt.regress_snn_res.0.5",label = T)
table(data$SCT_data.filt.regress_snn_res.0.5, data$scrublet_predicted_doublets)
table(data$SCT_data.filt.regress_snn_res.0.5, data$doubletfinder_predicted_doublets)

Idents(data) = data$SCT_data.filt.regress_snn_res.0.5
data = RenameIdents(data,`0` = "Immune",`1` = "Mesenchymal",`2` = "Immune",
                    `3` = "Endothelial",  `4` = "Immune",`5` = "Immune",`6` = "Immune",
                    `7` = "Immune",`8` = "Immune",`9` = "Immune", `10` = "Immune",
                    `11` = "Immune", `12` = "Immune",`13` = "Immune",`14` = "Mesenchymal",
                    `15` = "Endothelial", `16` = "Immune",`17` = "Immune",`18` = "Endothelial",
                    `19` = "Mesenchymal", `20` = "Epithelial", `21` = "Epithelial", `22` = "Immune",
                    `23` = "Mesenchymal", `24` = "Immune", `25` = "Epithelial")
data$Major_celltype_1 = Idents(data)
DimPlot(data, group.by = "Major_celltype_1")
ggsave("Major_celltype_1_umap.pdf", height = 5, width = 4)
table(data$Major_celltype_1)
table(data$SCT_data.filt.regress_snn_res.0.5)

#Immune----
dir.create("./Immune")
majortype = "Immune"
subdata = subset(data, subset = Major_celltype_1 == majortype)
subdata = SCTransform(subdata, vars.to.regress = c("S.Score", "G2M.Score"))
subdata  = RunPCA(subdata , features = VariableFeatures(object = subdata ))
ElbowPlot(subdata,ndims = 50)
min.pc = 30

subdata = FindNeighbors(subdata, dims = 1:min.pc, 
                                  graph.name = paste0("SCT_",majortype, c("_nn", "_snn")))
subdata = FindClusters(subdata, resolution = 0.5, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = FindClusters(subdata, resolution = 0.3, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = RunUMAP(subdata, dims = 1:min.pc)

p0 = DimPlot(subdata, label = T, group.by = paste0("SCT_",majortype,"_snn_res.0.5"))
ggsave(paste0("./", majortype, "/", majortype, "_umap.pdf"),  width = 5, height = 4)

##Check doublet----
library(patchwork)
# Create the plots
p5 <- FeaturePlot(subdata, "scrublet_doublet_scores") + 
  ggtitle("Scrublet Score")
p4 <- FeaturePlot(subdata, "scDblFinder.score") + 
  ggtitle("scDblFinder Score")

p1 <- DimPlot(subdata, group.by = "doubletfinder_predicted_doublets") + 
  ggtitle("DoubletFinder")
p2 <- DimPlot(subdata, group.by = "scrublet_predicted_doublets") + 
  ggtitle("Scrublet")
p3 <- DimPlot(subdata, group.by = "scDblFinder.class") + 
  ggtitle("scDblFinder")

# 方法1：使用 wrap_plots 明确指定布局
combined_plot <- wrap_plots(
  p0, p4, p5, p1, p3, p2, 
  nrow = 2, 
  ncol = 3,
  widths = c(1, 1, 1),
  heights = c(1, 1)
)

# 显示和保存
print(combined_plot)
ggsave(paste0("./",majortype,"/doublet_umap.pdf"), combined_plot, width = 15, height = 8)

table(subdata$SCT_Immune_snn_res.0.5, subdata$doubletfinder_predicted_doublets)

immune_markers <- list(
  Lymphocyte_T = c("Cd3e", "Cd4", "Cd8a"),
  Lymphocyte_B = c("Cd19", "Cd79a", "Ms4a1"),
  Lymphocyte_NK = c("Nkg7", "Klrb1c"),
  Dendritic_cDC = c("Itgax", "H2-Ab1", "Clec9a"),
  Dendritic_pDC = c("Siglech", "Bst2"),
  Megakaryocyte = c("Ppbp", "Pf4", "Itga2b"),
  Monocyte_Macrophage = c("Cd14", "Adgre1", "Cd68"),
  Neutrophil = c("Ly6g", "S100a8", "S100a9")
)
immune_markers <- list(
  T = c("Cd3e", "Cd4", "Cd8a", "Foxp3"),
  B = c("Cd19", "Cd79a", "Ms4a1"),
  NK = c("Gzma","Cd7","Cst7","Nkg7","Ctsw","Ccl5","Gzmb","Prf1"),
  DC = c("Flt3","Zbtb46","H2-Aa","H2-DMa","Cd74" ,"Ccdc88a","Cst3"),
  cDC = c("Itgax", "H2-Ab1", "Clec9a"),
  pDC = c("Siglech", "Bst2"),
  #Megakaryocyte = c("Ppbp", "Pf4", "Itga2b"),
  Macrophage = c("Acp5","C1qa","C1qb","Vsig4","Marco","Olr1","Fcgr1","Mertk"),
  Neutrophil = c("S100a8", "S100a9", "Ly6g", "Csf3r", "Retnlg","Cxcr2","Cd177", "Prtn3", "Saa3"),
  #Mast = c("Rgs13","Hpgds","Cpa3","Gata2","Ms4a2","Kit" )
  #Epi = c("Epcam", "Krt19")
  Excluded_marker = c("Ptprc", "Epcam", "Krt8", "Pecam1","Cdh5")
)

## Convert human marker----
genelist = c("VWA5A", "RGS13", "C1orf186", "HPGDS", 
             "CPA3", "GATA2", "MS4A2", "KIT", "TPSAB1", "TPSB2")
ConvertHumanGeneToMouse(genelist) %>% pull(Mus_symbol)

## DC marker----
dc_subset_markers <- list(
  cDC1 = c("Xcr1", "Clec9a", "Cd8a", "Cd24a"),
  cDC2 = c("Sirpa", "Cd172a", "Itgam", "Fcgr2b"),
  pDC = c("Siglech", "Bst2", "Il3ra", "Tcf4"),
  MoDC = c( "Cd14", "Fcgr3", "Ccr2")  # 单核来源DC
)

DotPlot(subdata, features = immune_markers, 
        group.by = "SCT_Immune_snn_res.0.5") + 
  RotatedAxis()
ggsave("./Immune/Immune_marker_dotplot.pdf", width = 18, height = 5)
DotPlot(subdata,"Ptprc",group.by = "SCT_Immune_snn_res.0.5")

FeaturePlot(subdata, features = c("Cd3e", "Cd19", "Siglech", "Ly6g"), 
            ncol = 2)
subdata$doubletfinder_predicted_doublets
FeaturePlot(subdata, c("Ptprc","Krt19"), split.by = "doubletfinder_predicted_doublets")
DotPlot(subdata, c("Ptprc","Krt19",
                   "Fcgr1","Mertk",
                   "Flt3","Zbtb46","C1q",
                   "Cd177"))

## Findallmarker in Immune----
Idents(subdata) = subdata$SCT_Immune_snn_res.0.5
immune_findmarker = FindAllMarkers(subdata, only.pos = T)
write.csv(immune_findmarker, "./Immune/immune_findmarker_res05.csv")
immune_deg = immune_findmarker %>%
  group_by(cluster)%>%
  top_n(n = 80, wt = avg_log2FC)
immune_deg %>% filter(cluster == 4) %>% pull(gene)

## Rename----
Idents(subdata) = subdata$SCT_Immune_snn_res.0.5
subdata = RenameIdents(subdata,`0` = "B cell",`1` = "Macrophage",`2` = "NK cell",
                    `3` = "CD4+ T cell",  `4` = "Cd177+ Neutrophil",`5` = "CD8+ T cell",`6` = "B cell",
                    `7` = "Ly6G+ Neutrophil",`8` = "GD T cell",`9` = "Uncharacterized", `10` = "Treg",
                    `11` = "Macrophage", `12` = "DC",`13` = "CD8+ T cell",`14` = "DC",
                    `15` = "ILC2", `16` = "Uncharacterized",`17` = "DC")
subdata$Minor_celltype_1 = Idents(subdata)
DimPlot(subdata, group.by = "Minor_celltype_1",label = T, label.size = 3)+
DimPlot(subdata, group.by = "Minor_celltype_1",label = F)
subdata$SCT_data.filt.regress_snn_res.0.5
DimPlot(subdata, group.by = c("SCT_Immune_snn_res.0.5", "SCT_data.filt.regress_snn_res.0.5"),
        label = T)

## Save----
qsave(subdata, "Immune/Immune_Minor_celltype.qs")
subdata = qread("Immune/Immune_Minor_celltype.qs") 
gc()

# Mesenchymal----
dir.create("./Mesenchymal")
majortype = "Mesenchymal"
subdata = subset(data, subset = Major_celltype_1 == majortype)
subdata = SCTransform(subdata, vars.to.regress = c("S.Score", "G2M.Score"))
subdata  = RunPCA(subdata , features = VariableFeatures(object = subdata ))
ElbowPlot(subdata,ndims = 50)
min.pc = 30

subdata = FindNeighbors(subdata, dims = 1:min.pc, 
                        graph.name = paste0("SCT_",majortype, c("_nn", "_snn")))
subdata = FindClusters(subdata, resolution = 0.5, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = FindClusters(subdata, resolution = 0.3, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = RunUMAP(subdata, dims = 1:min.pc)

p0 = DimPlot(subdata, label = T, group.by = paste0("SCT_", majortype,"_snn_res.0.5"))
p0
ggsave(paste0("./", majortype, "/", majortype, "_umap.pdf"),  width = 5, height = 4)

## Doublet check----
table(subdata$SCT_Mesenchymal_snn_res.0.5, subdata$doubletfinder_predicted_doublets)

mesenchymal_markers = list(
  Fibroblast = c("Pdgfra", "Tcf21",	"Col1a1", "Col3a1", "Lum", "Dcn"),
  Smooth_muscle = c("Myh11", "Tagln",	"Acta2", "Cnn1", "Des"),
  Mesothelial = c("Wt1", "Upk3b", "Msln"),
  Neuronal_like = c("Nrxn1", "Gap43","Cox4i2"),
  Excluded_marker = c("Ptprc", "Vim", "Epcam", "Pecam1")
)

DotPlot(subdata, features = mesenchymal_markers, 
        group.by = "SCT_Mesenchymal_snn_res.0.5") + 
  RotatedAxis()
ggsave("./Mesenchymal/Mesenchymal_marker_dotplot.pdf", width = 12, height = 5)

DotPlot(subdata, features = immune_markers, 
        group.by = "SCT_Mesenchymal_snn_res.0.5") + 
  RotatedAxis()
DotPlot(subdata,"Vim",group.by = "SCT_Mesenchymal_snn_res.0.5")
DotPlot(subdata,c("Cldn5","Aqp1","Pecam1","Npdc1","Vwf","Gng11","Ramp2","Igfbp7","Clec14a"),group.by = "SCT_Mesenchymal_snn_res.0.5")

FeaturePlot(subdata, features = c("Nrxn1"), 
            ncol = 3)
## Findallmarker in Mesenchymal----
Idents(subdata) = subdata$SCT_Mesenchymal_snn_res.0.5
mesenchymal_findmarker = FindAllMarkers(subdata, only.pos = T)
write.csv(mesenchymal_findmarker, "./Mesenchymal/mesenchymal_findmarker_res05.csv")
mesenchymal_deg = mesenchymal_findmarker %>%
  group_by(cluster)%>%
  top_n(n = 50, wt = avg_log2FC)
mesenchymal_deg %>% filter(cluster == 0) %>% pull(gene)

## Rename----
Idents(subdata) = subdata$SCT_Mesenchymal_snn_res.0.5
subdata = RenameIdents(subdata,`0` = "Fibroblast",`1` = "Fibroblast",`2` = "Fibroblast",
                       `3` = "Smooth muscle",  `4` = "Fibroblast",
                       `5` = "Smooth muscle",`6` = "Uncharacterized",
                       `7` = "Uncharacterized",`8` = "Uncharacterized",
                       `9` = "Mesothelial", `10` = "Neuronal_like")
subdata$Minor_celltype_1 = Idents(subdata)
DimPlot(subdata, group.by = "Minor_celltype_1",label = T, label.size = 3)+
  DimPlot(subdata, group.by = "Minor_celltype_1",label = F)
ggsave("./Mesenchymal/minor_celltype_1_umap.pdf", width = 12, height = 4)
subdata$SCT_data.filt.regress_snn_res.0.5
DimPlot(subdata, group.by = c("SCT_Immune_snn_res.0.5", "SCT_data.filt.regress_snn_res.0.5"),
        label = T)

##Save----
qsave(subdata, "./Mesenchymal/Mesenchymal_Minor_celltype.qs")


# Endothelial ----
dir.create("./Endothelial")
majortype = "Endothelial"
subdata = subset(data, subset = Major_celltype_1 == majortype)
subdata = SCTransform(subdata, vars.to.regress = c("S.Score", "G2M.Score"))
subdata  = RunPCA(subdata , features = VariableFeatures(object = subdata ))
ElbowPlot(subdata,ndims = 50)
min.pc = 30

subdata = FindNeighbors(subdata, dims = 1:min.pc, 
                        graph.name = paste0("SCT_",majortype, c("_nn", "_snn")))
subdata = FindClusters(subdata, resolution = 0.5, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = FindClusters(subdata, resolution = 1, graph.name = paste0("SCT_",majortype,  "_snn"))
subdata = RunUMAP(subdata, dims = 1:min.pc)

DimPlot(subdata, label = T, group.by = paste0("SCT_", majortype,"_snn_res.1"))

p0 = DimPlot(subdata, label = T, group.by = paste0("SCT_", majortype,"_snn_res.0.5"))
p0
ggsave(paste0("./", majortype, "/", majortype, "_umap.pdf"),  width = 5, height = 4)


## Doublet check----
table(subdata$SCT_Endothelial_snn_res.0.5, subdata$scDblFinder.class) 


homo_marker = ConvertHumanGeneToMouse(c("DKK2", "GJA5",
                                        "ACKR1", "HDAC9",
                                        "PROX1", "MMRN1")) 
homo_marker$Mus_symbol

endothelial_markers <- list(
  Arterial = c("Efnb2", "Dll4", "Hey1", "Sox17", "Gja5"),
  Venous = c("Ephb4", "Nr2f2", "Ackr1", "Vwf", "Has2")
)

endothelial_markers = list(
  Arterial = c("Dkk2", "Gja5"),
  Venous = c("Ackr1", "Hdac9", "Slc6a2"),
  Lymphatic = c("Prox1", "Mmrn1"),
  Capillary_1 = c("Aplnr", "Gpihbp1"),
  Capillary_2 = c("Igfbp7", "Cyp4b1", "Ednrb", "Car4", "Apln")
)

FeaturePlot(subdata, c("Efnb2", "Dll4", "Hey1", "Sox17", "Gja5",
                       "Ephb4", "Nr2f2", "Ackr1", "Vwf", "Has2"), ncol = 3)
DotPlot(subdata, features = endothelial_markers, 
        group.by = "SCT_Endothelial_snn_res.0.5") + 
  RotatedAxis()
ggsave("./Endothelial/Endothelial_marker_dotplot.pdf", width = 12, height = 5)


## Findallmarker in Endothelial----
Idents(subdata) = subdata$SCT_Endothelial_snn_res.0.5
Endothelial_findmarker = FindAllMarkers(subdata, only.pos = T)
write.csv(Endothelial_findmarker, "./Endothelial/Endothelial_findmarker_res05.csv")
Endothelial_deg = Endothelial_findmarker %>%
  group_by(cluster)%>%
  top_n(n = 50, wt = avg_log2FC)
Endothelial_deg %>% filter(cluster == 1) %>% pull(gene)

## Rename----
Idents(subdata) = subdata$SCT_Endothelial_snn_res.0.5
subdata = RenameIdents(subdata,`0` = "Capillary 1 cell",`1` = "Capillary 1 cell",`2` = "Capillary 1 cell",
                       `3` = "Capillary 2 cell",  `4` = "Capillary 1 cell",
                       `5` = "Lymphatic",`6` = "Arterial",
                       `7` = "Venous",`8` = "Capillary 1 cell",
                       `9` = "Capillary 1 cell")
subdata$Minor_celltype_1 = Idents(subdata)
DimPlot(subdata, group.by = "Minor_celltype_1",label = T, label.size = 3)+
  DimPlot(subdata, group.by = "Minor_celltype_1",label = F)
ggsave("./Endothelial/minor_celltype_1_umap.pdf", width = 12, height = 4)

DimPlot(subdata, group.by = c("SCT_Immune_snn_res.0.5", "SCT_data.filt.regress_snn_res.0.5"),
        label = T)

##Save----
qsave(subdata, "./Endothelial/Endothelial_Minor_celltype.qs")

# Combine minor_celltype_1----

endo = qread("./Endothelial/Endothelial_Minor_celltype.qs")
mes = qread("./Mesenchymal/Mesenchymal_Minor_celltype.qs")
imm = qread("Immune/Immune_Minor_celltype.qs") 

library(dplyr)

# 假设 endo$Minor_celltype_1, mes$Minor_celltype_1, imm$Minor_celltype_1 都是 named vector
# 先合并三个向量
all_Minorcelltype <- c(endo$Minor_celltype_1, mes$Minor_celltype_1, imm$Minor_celltype_1)

# 转为 data.frame
Minorcelltype_df <- data.frame(
  Minor_celltype_1 = unname(all_Minorcelltype)
)
rownames(Minorcelltype_df) = names(all_Minorcelltype)

data = AddMetaData(data, Minorcelltype_df)
table(is.na(data$Minor_celltype_1))
data$Minorcelltype = ifelse(is.na(data$Minor_celltype_1), as.character(data$Major_celltype_1), as.character(data$Minor_celltype_1))

table(data$Major_celltype_1, data$Minorcelltype)

DimPlot(data, group.by = "Minorcelltype")

## Save "anno_withUncharacterized.qs"----
qsave(data, "anno_withUncharacterized.qs")
# ==========================================================
#  Polished DimPlot (UMAP visualization by Minor cell types)
# ==========================================================

# ---- Load required libraries ----
library(ggplot2)
library(ggrepel)
library(dplyr)
library(ggh4x)
library(ggpubr)

# ---- Subset data: exclude uncharacterized cells ----
anno_data <- subset(data, Minorcelltype != "Uncharacterized")
## Save "anno_characterized.qs"----
qsave(anno_data, "anno_characterized.qs")

# ---- Extract UMAP coordinates and cell type info ----
plotData <- as.data.frame(anno_data[["umap"]]@cell.embeddings)
plotData$cluster <- anno_data$Minorcelltype
plotData$group <- anno_data$group

# ---- Define ordered cell type levels ----
levels <- c(
  # Immune
  "CD4+ T cell", "CD8+ T cell", "Treg", "GD T cell", "NK cell", "ILC2", 
  "B cell", "DC", "Macrophage", "Ly6G+ Neutrophil", "Cd177+ Neutrophil",
  
  # Endothelial
  "Arterial", "Venous", "Capillary 1 cell", "Capillary 2 cell", "Lymphatic",
  
  # Mesenchymal
  "Fibroblast", "Smooth muscle", "Mesothelial", "Neuronal_like",
  
  # Epithelial
  "Epithelial"
)

plotData$cluster <- factor(plotData$cluster, levels = levels)

# ---- Calculate cluster label positions (median of each cluster) ----
celltypepos <- plotData %>%
  group_by(cluster) %>%
  summarise(
    umap_1 = median(umap_1),
    umap_2 = median(umap_2)
  )

# ---- Custom colors (Paired palette) ----
col <- ggpubr::get_palette("Paired", 22)
col <- col[1:length(levels)]  # trim to number of clusters

# ---- Define truncated axis guides ----
axis <- ggh4x::guide_axis_truncated(
  trunc_lower = unit(0, "npc"),
  trunc_upper = unit(3, "cm")
)

# ---- Base plot shared by all versions ----
base_plot <- ggplot(plotData, aes(x = umap_1, y = umap_2, fill = cluster, color = cluster)) +
  geom_point(size = 0.5) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  theme(
    aspect.ratio = 1,
    panel.background = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    legend.position = "none",
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_text(hjust = 0.5)
  ) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL)

# 1️⃣ Version 1: With legend, no labels
p1 <- base_plot +
  guides(
    color = guide_legend(override.aes = list(size = 3)),
    fill = guide_legend(override.aes = list(size = 3))
  )
p1
ggsave("Dimplot_col_withLegend.jpg", p1, width = 8, height = 6)
ggsave("Dimplot_col_withLegend.pdf", p1, width = 8, height = 6)

# 2️⃣ Version 2: With static text labels, no legend

p2 <- base_plot +
  geom_text(
    data = celltypepos,
    aes(x = umap_1, y = umap_2, label = cluster, color = cluster),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5
  ) +
  guides(color = FALSE, fill = FALSE)

ggsave("Dimplot_col_withLabel.jpg", p2, width = 8, height = 6)


# 3️⃣ Version 3: With repelled labels (ggrepel), no legend

p3 <- base_plot +
  geom_label_repel(
    data = celltypepos,
    aes(x = umap_1, y = umap_2, label = cluster, color = cluster),
    inherit.aes = FALSE,
    fontface = "bold",
    box.padding = 0.5,
    size = 4
  ) +
  guides(color = FALSE, fill = FALSE)

ggsave("Dimplot_col_withRepelLabel.jpg", p3, width = 8, height = 6)
ggsave("Dimplot_col_withRepelLabel.pdf", p3, width = 8, height = 6)

celltypepos_group <- plotData %>%
  group_by(group, cluster) %>%
  summarise(
    umap_1 = median(umap_1),
    umap_2 = median(umap_2),
    .groups = "drop"
  )

p5 <- base_plot +
  # geom_label_repel(
  #   data = celltypepos_group,
  #   aes(x = umap_1, y = umap_2, label = cluster, color = cluster),
  #   inherit.aes = FALSE,
  #   fontface = "bold",
  #   box.padding = 0.4,
  #   size = 4,
  #   show.legend = T
  # ) +
  theme(
    legend.position = "right",
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 3)),
    fill = guide_legend(override.aes = list(size = 3))
  )+
  facet_wrap(~group, ncol = 2) +   # ⬅️ 按 group 分成两张图
  ggtitle("UMAP by group with cell type labels")

p5
ggsave("Dimplot_col_withlegend_splitby_group.jpg", p5, width = 20, height = 6)
ggsave("Dimplot_col_withlegend_splitby_group.pdf", p5, width = 20, height = 6)

p4 <- base_plot +
  geom_label_repel(
    data = celltypepos_group,
    aes(x = umap_1, y = umap_2, label = cluster, color = cluster),
    inherit.aes = FALSE,
    fontface = "bold",
    box.padding = 0.4,
    size = 4,
    show.legend = FALSE
  ) +
  facet_wrap(~group, ncol = 2) +   # ⬅️ 按 group 分成两张图
  ggtitle("UMAP by group with cell type labels")

p4
ggsave("Dimplot_col_withRepelLabel_splitby_group.jpg", p4, width = 16, height = 6)
ggsave("Dimplot_col_withRepelLabel_splitby_group.pdf", p4, width = 16, height = 6)

#Cell compostion----
library(reshape2)
cy_group = table(anno_data$group, data$Major_celltype_1)
cy_plot = table(anno_data$group, anno_data$Major_celltype_1) %>% melt()
cy_plot = table(anno_data$group, anno_data$Minorcelltype) %>% melt()
write.csv(cy_plot, "Minorcelltype_composition_between_groups.csv")
colnames(cy_plot) = c("Group", "Cell Composition","Percent")
cy_plot$`Cell Composition` = factor(cy_plot$`Cell Composition`,
                                    levels =  levels)


p = ggplot(data = cy_plot, aes(x = Group, y = Percent, fill = `Cell Composition`)) +  #w6h4
  #geom_bar(stat = "identity", width=0.8,aes(group=CellType),position="stack", alpha = 0.7)+
  geom_bar(stat = "identity", width=0.8, aes(group=`Cell Composition`),position="fill", alpha = 0.7)+
  scale_fill_manual(values=col) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  #labs(x="VEGFC",y="Response proportion")+
  theme(axis.text = element_text
        (size=12))+
  theme(axis.title.y = element_text(size=12))+
  theme(panel.border = element_rect(size = 1, linetype = "solid"))+
  theme(axis.text.x = element_text(angle = 0,hjust = 0.5, vjust = 0.5))
p
pdf("Cellcomposition_per_col.pdf", width = 6, height = 4)
print(p)
dev.off()

# --- 1. Set up ----
library(clusterProfiler)
library(org.Mm.eg.db)    # 🐭 for mouse; use org.Hs.eg.db for human
library(enrichplot)
library(ggpubr)

# Set cell identities
Idents(anno_data) <- anno_data$Minorcelltype

# --- 2. Find markers for all clusters ----
all_markers <- FindAllMarkers(
  anno_data,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# Save markers
write.csv(all_markers, "AllCelltypes_Markers.csv", row.names = FALSE)

# Get unique cell types
celltypes <- unique(all_markers$cluster)

# --- 3. GO and KEGG enrichment ----
go_results <- list()
kegg_results <- list()

for (ct in celltypes) {
  message("Processing: ", ct)
  
  # get marker genes
  genes <- all_markers$gene[all_markers$cluster == ct]
  
  # convert SYMBOL → ENTREZID
  gene_entrez <- bitr(genes, fromType = "SYMBOL",
                      toType = "ENTREZID",
                      OrgDb = org.Mm.eg.db)
  if (is.null(gene_entrez)) next
  
  # --- GO enrichment (BP) ---
  go_res <- enrichGO(
    gene = gene_entrez$ENTREZID,
    OrgDb = org.Mm.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )
  go_results[[ct]] <- go_res
  
  # --- KEGG enrichment ---
  kegg_res <- enrichKEGG(
    gene = gene_entrez$ENTREZID,
    organism = "mmu",   # "hsa" for human
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  kegg_results[[ct]] <- kegg_res
}

# --- 4. Plot GO results to one PDF ----
pdf("GO_AllCelltypes.pdf", width = 8, height = 8)
for (ct in names(go_results)) {
  if (is.null(go_results[[ct]]) || nrow(go_results[[ct]]@result) == 0) next
  print(
    dotplot(go_results[[ct]], showCategory = 10) +
      ggtitle(paste0("GO - ", ct))
  )
}
dev.off()

# --- 5. Plot KEGG results to one PDF ----
pdf("KEGG_AllCelltypes.pdf", width = 8, height = 8)
for (ct in names(kegg_results)) {
  if (is.null(kegg_results[[ct]]) || nrow(kegg_results[[ct]]@result) == 0) next
  print(
    dotplot(kegg_results[[ct]], showCategory = 10) +
      ggtitle(paste0("KEGG - ", ct))
  )
}
dev.off()

# --- 6. Optional: save tables ----
dir.create("./Celltype_enrich")

for (ct in names(go_results)) {
  if (!is.null(go_results[[ct]]))
    write.csv(go_results[[ct]]@result, paste0("./Celltype_enrich/GO_", ct, ".csv"), row.names = FALSE)
}

for (ct in names(kegg_results)) {
  if (!is.null(kegg_results[[ct]]))
    write.csv(kegg_results[[ct]]@result, paste0("./Celltype_enrich/KEGG_", ct, ".csv"), row.names = FALSE)
}

# Enrichment of celltypes between groups----
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ggplot2)

dir.create("Group_enrich", showWarnings = FALSE)
ct  = "GD T cell"
for (ct in unique(anno_data$Minorcelltype)) {
  message("Processing ", ct, " ...")
  
  # 提取该细胞类型
  ct_subdata <- subset(anno_data, Minorcelltype == ct)
  Idents(ct_subdata) <- ct_subdata$group
  
  # SA vs PBS marker
  markers <- FindMarkers(ct_subdata, ident.1 = "SA", ident.2 = "PBS", min.pct = 0.1, logfc.threshold = 0.25)
  markers$gene <- rownames(markers)
  markers <- markers[!grepl("^(Rps|Rpl|mt-)", rownames(markers)), ]
  write.csv(markers, paste0("Group_enrich/", ct, "_SA_vs_PBS_all_markers.csv"), row.names = FALSE)
  
  # 取上调 & 下调
  up_genes <- markers %>% dplyr::filter(avg_log2FC > 0 & p_val_adj < 0.05) %>% head(100) %>% pull(gene)
  down_genes <- markers %>% dplyr::filter(avg_log2FC < 0 & p_val_adj < 0.05) %>% head(100) %>% pull(gene)
  
  ## 函数封装：安全做富集
  safe_enrich <- function(gene_list, type) {
    if (length(gene_list) == 0) {
      message("  No genes for ", type)
      return(NULL)
    }
    
    gene_ids <- bitr(gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
    if (nrow(gene_ids) == 0) {
      message("  No ENTREZ ID for ", type)
      return(NULL)
    }
    
    # GO
    ego <- tryCatch({
      enrichGO(gene         = gene_ids$ENTREZID,
               OrgDb        = org.Mm.eg.db,
               ont          = "BP",
               pAdjustMethod = "BH",
               qvalueCutoff  = 0.05,
               readable      = TRUE)
    }, error = function(e) NULL)
    
    # KEGG
    ekk <- tryCatch({
      enrichKEGG(gene         = gene_ids$ENTREZID,
                 organism     = "mmu",
                 pvalueCutoff = 0.05)
    }, error = function(e) NULL)
    
    # 保存结果
    if (!is.null(ego) && nrow(ego) > 0) {
      pdf(paste0("Group_enrich/", ct, "_", type, "_GO.pdf"), width = 7, height = 6)
      print(dotplot(ego, showCategory = 10, title = paste(ct, type, "GO")))
      dev.off()
    }
    
    if (!is.null(ekk) && nrow(ekk) > 0) {
      pdf(paste0("Group_enrich/", ct, "_", type, "_KEGG.pdf"), width = 7, height = 6)
      print(dotplot(ekk, showCategory = 10, title = paste(ct, type, "KEGG")))
      dev.off()
    }
    
    # 输出 CSV
    if (!is.null(ego)) write.csv(as.data.frame(ego), paste0("Group_enrich/", ct, "_", type, "_GO.csv"), row.names = FALSE)
    if (!is.null(ekk)) write.csv(as.data.frame(ekk), paste0("Group_enrich/", ct, "_", type, "_KEGG.csv"), row.names = FALSE)
  }
  
  # 分别处理上调与下调
  safe_enrich(up_genes, "Up")
  safe_enrich(down_genes, "Down")
}

#Save
data = qread("../1_Preprocess/data_filt_regress.qs")  
  
  
  