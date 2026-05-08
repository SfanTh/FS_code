library(Seurat)
library(dplyr)
library(tidyverse)
library(tibble) 
library(msigdbr)
library(fgsea)
library(ggplot2)

# Step 1: Prepare gene sets from MSigDB
get_fgsea_sets <- function(categories, species = "Mus musculus") {
  db_list <- list()
  for (cate in categories) {
    m_df <- msigdbr(species = species, category = cate)
    fgsea_sets <- split(m_df$gene_symbol, m_df$gs_name)
    db_list[[cate]] <- fgsea_sets
  }
  return(db_list)
}

# Step 2: Run fgsea for all clusters
run_all_fgsea <- function(marker, db_list) {
  gse_res <- list()
  type <- unique(marker$cluster)
  
  for (i in type) {
    deg <- marker %>%
      filter(cluster == i) %>%
      arrange(desc(avg_log2FC)) %>%
      select(gene, avg_log2FC) %>%
      deframe()
    
    GSE_list <- lapply(db_list, function(fgsea_sets) {
      fgsea(fgsea_sets, stats = deg, nperm = 1000)
    })
    
    gse_res[[i]] <- GSE_list
  }
  
  return(gse_res)
}

# Step 3: Export combined GSEA results per cluster
export_gsea_results <- function(gse_res, marker, group_var) {
  for (i in names(gse_res)) {
    GSE_list <- gse_res[[i]]
    combined_results <- do.call(rbind, lapply(names(GSE_list), function(db_name) {
      x <- GSE_list[[db_name]]
      if (nrow(x) > 0) cbind(x, Database = db_name)
    }))
    
    if (nrow(combined_results) > 0) {
      combined_results$leadingEdge <- sapply(combined_results$leadingEdge, paste, collapse = ", ")
      write.csv2(combined_results, 
                 file.path(paste0("./", group_var, "_marker_enrich/GSEA/"), 
                           paste0(i, "_DEG_GSEAall.csv")),
                 row.names = TRUE)
    }
  }
}

# Step 4: Plot GSEA enrichment curves for a focused pathway (e.g., TGFB-related)
plot_focused_enrichment <- function(gse_res, marker, db_list, group_var, 
                                    focused_pathway = "TGFB", 
                                    focused_pathway_pattern = "TGFB|TGF_BETA|TRANSFORMING_GROWTH_FACTOR_BETA") {
  for (i in names(gse_res)) {
    deg <- marker %>%
      filter(cluster == i) %>%
      arrange(desc(avg_log2FC)) %>%
      select(gene, avg_log2FC) %>%
      deframe()
    
    pdf(file.path(paste0("./", group_var, "_marker_enrich/GSEA/"), 
                  paste0(i, "_GSEA_", focused_pathway, ".pdf")), width = 5, height = 4)
    
    GSE_list <- gse_res[[i]]
    for (db in names(GSE_list)) {
      fgsea_sets <- db_list[[db]]
      matched_paths <- grep(focused_pathway_pattern, 
                            GSE_list[[db]]$pathway, ignore.case = TRUE, value = TRUE)
      
      for (geneSetID in matched_paths) {
        res <- GSE_list[[db]] %>% filter(pathway == geneSetID)
        if (nrow(res) > 0) {
          p <- plotEnrichment(fgsea_sets[[geneSetID]], deg) +
            labs(title = paste0("Cluster ", i, ":\n", geneSetID, 
                                "\nNES = ", round(res$NES, 3), 
                                " pval = ", round(res$pval, 3), 
                                " padj = ", round(res$padj, 3)))+
            theme(plot.title = element_text(size = 5))
          print(p)
        }
      }
    }
    dev.off()
  }
}

# ------------------- Main workflow -------------------

# Define input
#category_list <- c("C2", "C5", "H")
#group_var = "trgv6" # Replace 
#marker <- marker2               # Replace 
#type <- unique(Idents(data))


# Run pipeline
#db_list <- get_fgsea_sets(category_list)
#gse_res <- run_all_fgsea(marker, db_list)

# Save GSEA result
#saveRDS(gse_res, paste0("./", group_var, "_marker_enrich/GSEA/", group_var, "_deg_gseall_res.rds"))

# Export CSV and generate TGFB enrichment plots
#export_gsea_results(gse_res, marker, group_var)
#plot_focused_enrichment(
#  gse_res, marker, db_list, group_var,
#  focused_pathway = "TGFB",
#  focused_pathway_pattern = "TGFB|TGF_BETA|TRANSFORMING_GROWTH_FACTOR_BETA"
#)
