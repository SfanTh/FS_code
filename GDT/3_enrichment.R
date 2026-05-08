rm(list = ls())
gc()
setwd("~/Project/Lung/3_Enrichment")
library(Seurat)
library(ggplot2)
library(enrichplot)
#var = ls()
#rm(list = var[! var %in% "data.sub"])

data = readRDS("../2_Annotation/data_subsetT_250330.rds")
table(data$group,data$SCT_snn_res.0.3)

#Group into 2 groups based on Trgv6----
setwd("./trgv6_marker_enrich_0820")
data$trgv6 = ifelse(data$SCT_snn_res.0.3 %in% c(0,4,5,6,7,9,10), "trgv6", "non_trgv6")
pdf("./trgv6_umap_250820.pdf", width = 6, height = 5)
DimPlot(data,group.by =  "trgv6", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()

##FindMarker----
Idents(data) = data$trgv6
table(data$trgv6)
marker1 = FindAllMarkers(data, only.pos = T)
write.csv(marker1, "./markers_trgv6_cluster.csv")

##Enrich----
library(clusterProfiler)
library(KEGG.db)
library(org.Mm.eg.db)
library(AnnotationHub)
library(ggplot2)
library(stringr)
library(dplyr)

kegg_res = list()
go_res = list()
#res = "03" #change
marker = marker1 #change
type = unique(data$trgv6) #change

for ( i in type){
  deg = marker %>% filter(cluster == i)  %>% filter(p_val_adj <0.01 & abs(avg_log2FC) > 0.25) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
  
  genelist = deg %>% bitr(fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Mm.eg.db")
  
  ekegg = enrichKEGG(gene = genelist$ENTREZID,
                     keyType = 'kegg', 
                     organism = 'mm',
                     pvalueCutoff = 0.05,
                     #pvalueCutoff = 0.1,   
                     pAdjustMethod= "fdr",
                     qvalueCutoff = 0.2,
                     use_internal_data=T)
  ego = enrichGO(gene = genelist$ENTREZID,
                 'org.Mm.eg.db',
                 keyType = "ENTREZID",
                 ont = "BP",
                 pvalueCutoff = 0.05,  
                 #pvalueCutoff = 0.1,   
                 pAdjustMethod = "fdr",
                 qvalueCutoff = 0.2,
                 minGSSize = 10,
                 maxGSSize = 500)
  kegg_res[[i]] = ekegg
  go_res[[i]] = ego
}

saveRDS(kegg_res, paste0("./trgv6_marker_kegg_res.rds"))
saveRDS(go_res, paste0("./trgv6_marker_go_res.rds"))

##Enrich plot----
for (i in type) {
  if (dim(go_res[[i]])[1]>0) {
    dotplot(go_res[[i]], showCategory = 15, title = paste0(i, "_GO")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./", i, "_DEG_go.jpg"), width = 8, height = 10)
    write.csv(go_res[[i]]@result, paste0("./", i, "_DEG_go.csv"))
  }
  
  if (dim(kegg_res[[i]])[1]>0) {
    dotplot(kegg_res[[i]], showCategory = 15, title = paste0(i, "_KEGG")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./", i, "_DEG_kegg.jpg"), width = 8, height = 10)
    write.csv(kegg_res[[i]]@result, paste0("./", i, "_DEG_kegg.csv"))
  }
}



#Group into 3 groups based on both Trgv6 and SA----
data$trgv6_SA = ifelse(data$SCT_snn_res.0.3 %in% c(0,4,7,9), "trgv6_SA", 
                     ifelse(data$SCT_snn_res.0.3 %in% c(5,6,10), "trgv6","other"))
setwd("../trgv6_SA_marker_enrich_0820")
pdf("./trgv6_SA_umap_250820.pdf", width = 6, height = 5)
DimPlot(data,group.by =  "trgv6_SA", label = T, 
        pt.size = 0.1)& theme(legend.position = "right")+
  theme(plot.margin = margin(t = 20, r = 20, b = 20, l = 20))
dev.off()

##FindMarker (only pos)----
Idents(data) = data$trgv6_SA
table(data$trgv6_SA)
marker1 = FindAllMarkers(data, only.pos = T)
write.csv(marker1, "./ORA/markers_trgv6_SA_cluster.csv")

##Enrich----
library(clusterProfiler)
library(KEGG.db)
library(org.Mm.eg.db)
library(AnnotationHub)
library(ggplot2)
library(stringr)

kegg_res = list()
go_res = list()
#res = "03" #change
marker = marker1 #change
type = unique(data$trgv6_SA) #change

for ( i in type){
  deg = marker %>% filter(cluster == i)  %>% filter(p_val_adj <0.01 & abs(avg_log2FC) > 0.25) %>% top_n(n = 200, wt = avg_log2FC)%>% pull(gene)
  
  genelist = deg %>% bitr(fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Mm.eg.db")
  
  ekegg = enrichKEGG(gene = genelist$ENTREZID,
                     keyType = 'kegg', 
                     organism = 'mm',
                     pvalueCutoff = 0.05,
                     #pvalueCutoff = 0.1,   #notice the p value for Trgv6_SA is 0.1
                     pAdjustMethod= "fdr",
                     qvalueCutoff = 0.2,
                     use_internal_data=T)
  ego = enrichGO(gene = genelist$ENTREZID,
                 'org.Mm.eg.db',
                 keyType = "ENTREZID",
                 ont = "BP",
                 pvalueCutoff = 0.05,  
                 #pvalueCutoff = 0.1,   #notice the p value for Trgv6_SA is 0.1
                 pAdjustMethod = "fdr",
                 qvalueCutoff = 0.2,
                 minGSSize = 10,
                 maxGSSize = 500)
  kegg_res[[i]] = ekegg
  go_res[[i]] = ego
}

saveRDS(kegg_res, paste0("./ORA/trgv6_SA_marker_kegg_res.rds"))
saveRDS(go_res, paste0("./ORA/trgv6_SA_marker_go_res.rds"))

##Enrich plot----
for (i in type) {
  if (dim(go_res[[i]])[1]>0) {
    dotplot(go_res[[i]], showCategory = 15, title = paste0(i, "_GO")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./ORA/", i, "_DEG_go.jpg"), width = 8, height = 10)
    write.csv(go_res[[i]]@result, paste0("./ORA/", i, "_DEG_go.csv"))
  }
  
  if (dim(kegg_res[[i]])[1]>0) {
    dotplot(kegg_res[[i]], showCategory = 15, title = paste0(i, "_KEGG")) +
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./ORA/", i, "_DEG_kegg.jpg"), width = 8, height = 10)
    write.csv(kegg_res[[i]]@result, paste0("./ORA/", i, "_DEG_kegg.csv"))
  }
}

# GSEA----

##FindMarker (pos and neg)----
group_var <- "trgv6"  

Idents(data) <- data@meta.data[[group_var]]
table(Idents(data))

marker2 <- FindAllMarkers(data) #return.thresh = 1)

summary(marker2$p_val_adj)
write.csv(marker2, paste0("./", group_var, "_marker_enrich/GSEA/deg_", group_var, "_cluster.csv"))

##GSEA----
kegg_gse_res <- list()
go_gse_res <- list()

marker <- marker2
type <- unique(Idents(data))  

for (i in type) {
  deg <- marker %>% 
    filter(cluster == i) %>% 
    #filter(p_val_adj < 0.01 & abs(avg_log2FC) > 0.25) %>% 
    arrange(desc(avg_log2FC)) %>% 
    select(gene, avg_log2FC)
  
  genelist <- bitr(deg$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Mm.eg.db")
  genelist <- left_join(genelist, deg, by = c("SYMBOL" = "gene"))
  
  logfclist <- genelist$avg_log2FC
  names(logfclist) <- genelist$ENTREZID
  
  gsekegg <- gseKEGG(
    gene = logfclist,
    keyType = 'kegg', 
    organism = 'mmu', 
    pvalueCutoff = 0.2,
    pAdjustMethod = "fdr",
    use_internal_data = TRUE
  )
  
  gsego <- gseGO(
    gene = logfclist,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = "BP",  
    pvalueCutoff = 0.2
  )
  
  kegg_gse_res[[i]] <- gsekegg
  go_gse_res[[i]] <- gsego
}


saveRDS(kegg_gse_res, paste0("./",group_var,"_marker_enrich/GSEA/",group_var,"_deg_gsekegg_res.rds"))
saveRDS(go_gse_res, paste0("./",group_var,"_marker_enrich/GSEA/",group_var,"_deg_gsego_res.rds"))

##GSEA plot----
for (i in type) {
  if (dim(go_gse_res[[i]])[1]>0) {
    ridgeplot(go_gse_res[[i]], showCategory = 15) +
      ggtitle(paste0(i, "_gseaGO"))+
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./",group_var,"_marker_enrich/GSEA/", i, "_DEG_GSEAgo.jpg"), width = 8, height = 10)
    write.csv(go_gse_res[[i]]@result, paste0("./",group_var,"_marker_enrich/GSEA/", i, "_DEG_GSEAgo.csv"))
  }
  
  if (dim(kegg_gse_res[[i]])[1]>0) {
    ridgeplot(kegg_gse_res[[i]], showCategory = 15) +
      ggtitle(paste0(i, "_gseaKEGG"))+
      scale_y_discrete(labels = function(x) { stringr::str_wrap(x, width = 30) })
    
    ggsave(paste0("./",group_var,"_marker_enrich/GSEA/", i, "_DEG_GSEAkegg.jpg"), width = 8, height = 10)
    write.csv(kegg_gse_res[[i]]@result, paste0("./",group_var,"_marker_enrich/GSEA/", i, "_DEG_GSEAkegg.csv"))
  }
}

## Customized genesets----
gse_res <- list()

marker <- marker2
type <- unique(Idents(data))

for (i in type) {
  deg <- marker %>% 
    filter(cluster == i) %>% 
    #filter(p_val_adj < 0.01 & abs(avg_log2FC) > 0.25) %>% 
    arrange(desc(avg_log2FC)) %>% 
    select(gene, avg_log2FC)
  
  logfclist <- deg$avg_log2FC
  names(logfclist) <- deg$gene
  
  GSE_list = list()
  for (file in gmt_name){
    gmt = read.gmt(paste0("~/Tutorial/GSEA/Mouse/", file))[,c(1,2)]
    
    GSE = GSEA(logfclist, TERM2GENE=gmt, 
              minGSSize = 1,
              pvalueCutoff = 1,
              verbose=FALSE)
    GSE_list[[file]] = GSE
  }
  gse_res[[i]] <- GSE_list

}

saveRDS(gse_res, paste0("./",group_var,"_marker_enrich/GSEA/",group_var,"_deg_gseall_res.rds"))
## TGFB1 genesets----
library(dplyr)
#group_var = "trgv6"
#gse_res = readRDS(paste0("./",group_var,"_marker_enrich/GSEA/",group_var,"_deg_gseall_res.rds"))
for (i in names(gse_res)) {
  GSE_list <- gse_res[[i]]
  
  combined_results <- do.call(rbind, lapply(names(GSE_list), function(x_name) {
    x <- GSE_list[[x_name]]
    if (nrow(x@result) > 0) cbind(x@result, Database = x_name)
  }))
  write.csv(combined_results, 
            paste0("./",group_var,"_marker_enrich/GSEA/", i, "_DEG_GSEAall.csv"),
            row.names = FALSE)
  
  GSE_list_TGFB <- lapply(GSE_list, function(x) 
    x@result$Description[grep("TGFB|TGF_BETA|TRANSFORMING_GROWTH_FACTOR_BETA", x@result$Description, ignore.case = TRUE)]
  )
  
  pdf(file.path("./", paste0(group_var, "_marker_enrich/GSEA/", i, "_GSEA_TGFB.pdf")), width = 8, height = 5)
  
  for (db in names(GSE_list)) {
    tgfb_sets <- GSE_list_TGFB[[db]]
    if (length(tgfb_sets) > 0) {
      for (geneSetID in tgfb_sets) {
        res <- GSE_list[[db]]@result %>% filter(ID == geneSetID)
        nes <- round(res$NES, 3)
        pval <- round(res$pvalue, 3)
        qval <- round(res$qvalue, 3)
        p <- gseaplot2(GSE_list[[db]], 
                       geneSetID = geneSetID,
                       title = paste0("Cluster ", i, ":\n", geneSetID, "\nNES = ", nes, " pval = ", pval, " qval = ", qval),
                       base_size = 12,
                       ES_geom = "line")
        print(p)
      }
    }
  }
  dev.off()
}

# GSEA with fgsea----
source("./3_GSEA.R")

msigdbr_species()
msigdbr_collections() %>% t()

# Define input
category_list <- c("C2", "C5", "H")
group_var = "trgv6_SA" # Replace 
Idents(data) <- data@meta.data[[group_var]]
table(Idents(data))

marker2 <- FindAllMarkers(data, return.thresh = 1)
write.csv(marker2, paste0("./", group_var, "_marker_enrich/GSEA/deg_", group_var, "_cluster.csv"))


marker <- marker2               # Replace 
type <- unique(Idents(data))

# Run pipeline
db_list <- get_fgsea_sets(category_list)
gse_res <- run_all_fgsea(marker, db_list)

# Save GSEA result
saveRDS(gse_res, paste0("./", group_var, "_marker_enrich/GSEA/", group_var, "_deg_gseall_res.rds"))

# Export CSV and generate TGFB enrichment plots
export_gsea_results(gse_res, marker, group_var)
plot_focused_enrichment(
  gse_res, marker, db_list, group_var,
  focused_pathway = "TGFB",
  focused_pathway_pattern = "TGFB|TGF_BETA|TRANSFORMING_GROWTH_FACTOR_BETA"
)



# GSVA----
library(Seurat)
library(GSVA)
library(clusterProfiler)
## group by SCT_snn_res.0.3----

expr = AverageExpression(data,assays = "SCT",group.by = "SCT_snn_res.0.3")

expr  =  as.matrix(expr$SCT)
expr  =  expr[rowSums(expr)>0,] 
expr[1:5,1:5]
gmt_name = list.files("~/Tutorial/GSEA/Mouse/")
ES_list = list()
for (file in gmt_name){
  gmt = read.gmt(paste0("~/Tutorial/GSEA/Mouse/", file))[,c(2,1)]
  gmt_list = unstack(gmt)
  ES = gsva(gsvaParam(expr,gmt_list,maxDiff = T))
  ES_list[[file]] = ES
}


##Top GSVA plot----
library(pheatmap)
ES_plot = ES_list[[4]]
pheatmap(ES_plot, scale = "row",angle_col = "45")
#,color = colorRampPalette(c("navy", "white", "firebrick3"))(50))

ES_scale = pheatmap(ES_plot, scale = "row",angle_col = "45",
                    color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
colSums(ES_scale)
heatmap(ES_scale )
for (i in 1:ncol(ES_plot)){
  df = ES_plot[,i]
}

get_top_n_row_names <- function(mat, n = 5) {
  apply(mat, 2, function(col) {
    top_indices <- order(col, decreasing = TRUE)[1:n]  
    rownames(mat)[top_indices]  
  })
}

ES_list_top = lapply(ES_list, function(x){get_top_n_row_names(x,5)})

pdf("./GSVA/GSVA_subcluster.pdf", width = 25, height = 25)
for (i in 1:4){
  ES_plot_2 = ES_list[[i]]
  name = names(ES_list)[i] %>% str_split_i(.,"\\.",1)
  top = unlist(ES_list_top[[i]])
  ES_plot_2 = ES_plot_2[rownames(ES_plot_2) %in% top,]
  p = pheatmap(ES_plot_2, scale = "row",angle_col = "45",
               cellwidth = 20,cellheight = 20,main = name)#,
               #color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
  print(p)
}
dev.off()

ES_list_TGFB = lapply(ES_list, function(x){rownames(x)[grep("TGFB|TGF_BETA|TRANSFORMING_GROWTH_FACTOR_BETA_PRODUCTION",rownames(x))]})
ES_plot_3 = data.frame()
for (i in 1:4){
  ES_plot_2 = ES_list[[i]]
  name = names(ES_list)[i] %>% str_split_i(.,"\\.",1)
  top = unlist(ES_list_TGFB[[i]])
  ES_plot_2 = ES_plot_2[rownames(ES_plot_2) %in% top,, drop=FALSE]
  ES_plot_3 = rbind(ES_plot_3, ES_plot_2)
}

ES_plot_4 = ES_plot_3[grep("^(REACTOME_|BIOCARTA_|HALLMARK_|GOBP_|WP_)", rownames(ES_plot_3), value = TRUE),]

pdf("./GSVA/GSVA_TGFB.pdf", width = 25, height = 25)
pheatmap(ES_plot_4, scale = "row",angle_col = "45",
         cellwidth = 20,cellheight = 20,main = name)
pheatmap(ES_plot_3, scale = "row",angle_col = "45",
         cellwidth = 20,cellheight = 20,main = name)
dev.off()

## Save----
saveRDS(ES_list, "./GSVA/GSVA_subcluster.rds")

for (i in 1:4){
  ES = ES_list[[i]]
  name = names(ES_list)[i] %>% str_split_i(.,"\\.",1)
  write.csv(ES, paste0("./GSVA/GSVE_subcluster_", name,".csv"))
}
