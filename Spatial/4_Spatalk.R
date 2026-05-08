library(SpaTalk)
library(qs)
setwd("~/Project/Lung/Spatial/1_Prerprocess")
pbs = qread(paste0("PBS", "_anno.qs"))
sa = qread(paste0("SA", "_anno.qs"))

setwd("~/Project/Lung/Spatial/2_Annotation")
pbs_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/PBS/means_cell_abundance.csv", row.names = 1)
sa_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/SA/means_cell_abundance.csv", row.names = 1)


setwd("~/Project/Lung/Spatial/4_ccc")
data_count = as.matrix(sa@assays$Spatial@layers$counts)
rownames(data_count) = rownames(sa)
colnames(data_count) = colnames(sa)
data_count = rev_gene(data = data_count,
                      data_type = "count",
                      species = "Mouse",
                      geneinfo = geneinfo)

coords = data.frame(spot = colnames(data_count),
                    x = sa@images[["SA"]]@boundaries[["centroids"]]@coords[,1],
                    y = sa@images[["SA"]]@boundaries[["centroids"]]@coords[,2])

obj <- createSpaTalk(st_data = data_count,
                     st_meta = coords,
                     species = "Mouse",
                     if_st_is_sc = F,
                     spot_max_cell = 30)

all(rownames(sa_merged_decov) == colnames(obj@data$rawdata))
rownames(sa_merged_decov) <- gsub("-", "_", rownames(sa_merged_decov))
colnames(sa_merged_decov) = gsub("meanscell_abundance_w_sf_", "", colnames(sa_merged_decov))
# if not true, then run
#rownames(result) <- colnames(obj@data$rawdata)


#Load st----
sc = qread("~/Project/Lung/Spatial/2_Annotation/Cell2loc/reference_signatures/ref_merged_anno.qs")
sc_celltype = gsub(" |/", ".", sc$celltype_anno_clean)


# colnames of result
all(colnames (sa_merged_decov) %in% sc_celltype)
table(sc_celltype)
# if not true, then please make them same!


obj <- dec_celltype(obj, sc_data =as.matrix(sc@assays$SCT@counts), sc_celltype =sc_celltype,  
                    dec_result = as.matrix(sa_merged_decov))
qsave(obj, "sa_spatalk.qs")
dim(sc@assays$SCT@counts)
ncol(t(as.matrix(sc@assays$SCT@counts)))
length(sc$celltype_anno_clean)
demo_dec_result()

obj <- find_lr_path(object = obj, lrpairs = lrpairs, pathways = pathways)
colnames(sa_merged_decov)
obj <- dec_cci(object = obj, 
               celltype_sender = 'γδ.T',
               celltype_receiver = 'LEC')
qsave(obj, "sa_spatalk.qs")

plot_cci_lrpairs(obj,celltype_sender = 'γδ.T',celltype_receiver = "LEC",
                  type = "number")
write.csv(obj@lrpair,"lrpair.csv")

