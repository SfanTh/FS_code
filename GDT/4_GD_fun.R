rm(list = ls())
gc()
setwd("~/Project/Lung/4_GD")

library(Seurat)
library(ggplot2)
library(UpSetR)
library(patchwork)
library(dplyr)
BiocManager::install("UpSetR")

data = readRDS("../2_Annotation/data_subsetT_250330.rds")

# Define TCR chains ----
trgv = c("Trgv1", "Trgv2", "Trgv3", "Trgv4", "Trgv5", "Trgv6", "Trgv7")
trdv = c("Trdv1", "Trdv2-1", "Trdv2-2", "Trdv3", "Trdv4", "Trdv5")

# Function: Create binary expression list for UpSet plot ----
get_expr_list <- function(data, genes, threshold = 2) {
  expr = GetAssayData(data, layer = "counts")[genes, ]
  expr_bin <- t(expr > threshold)
  expr_bin_df <- as.data.frame(expr_bin)
  
  expr_list <- lapply(colnames(expr_bin_df), function(gene){
    rownames(expr_bin_df)[expr_bin_df[[gene]] == 1]
  })
  names(expr_list) <- colnames(expr_bin_df)
  return(expr_list)
}

# Function: Classify cells by max expressed gene ----
classify_max_gene <- function(data, genes, chain_name) {
  expr = GetAssayData(data, layer = "counts")[genes, ]
  
  max_gene <- apply(expr, 2, function(x){
    if(all(x == 0)){
      return("Unclassified")
    } else {
      return(names(x)[which.max(x)])
    }
  })
  
  df_chain <- as.data.frame(table(max_gene))
  colnames(df_chain) <- c(chain_name, "CellCount")
  df_chain[[chain_name]] <- factor(df_chain[[chain_name]], 
                                   levels = sort(as.character(df_chain[[chain_name]])))
  return(list(max_gene = max_gene, df_chain = df_chain))
}

# Function: Plot bar chart for classified cells ----
plot_classified_bar <- function(df_chain, chain_name, pdf_file, height=5, width=8) {
  p <- ggplot(df_chain, aes_string(x = chain_name, y = "CellCount", fill = chain_name)) +
    geom_bar(stat = "identity") +
    theme_test() +
    labs(title = paste("Cells classified by dominant", chain_name, "gene"),
         x = paste(chain_name, "gene"), y = "Number of cells")
  pdf(pdf_file, height = height, width = width)
  print(p)
  dev.off()
}

# Function: Plot stacked percentage bar per group ----
plot_group_pct <- function(data_obj, chain_col, pdf_file, height=5, width=12) {
  meta_df <- data_obj@meta.data
  meta_df$chain = meta_df[[chain_col]]
  
  df_pct <- meta_df %>%
    group_by(group, chain) %>%
    summarise(CellCount = n(), .groups = "drop") %>%
    group_by(group) %>%
    mutate(Percent = CellCount / sum(CellCount) * 100)
  
  p <- ggplot(df_pct, aes(x = group, y = Percent, fill = chain)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_test() +
    labs(title = paste("Percentage of", chain_col, "per Group"),
         x = "Group",
         y = "Percentage of cells") +
    scale_y_continuous(labels = scales::percent_format(scale = 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  pdf(pdf_file, height=height, width=width)
  print(p)
  dev.off()
  return(df_pct)
}

# Function: Plot UMAP ----
plot_umap_split <- function(data_obj, group_by, split_by=NULL, pdf_file, height=5, width=9, label=TRUE, label_size=3) {
  p <- DimPlot(data_obj, group.by = group_by, split.by = split_by, label=label, label.size=label_size)
  pdf(pdf_file, height=height, width=width)
  print(p)
  dev.off()
}

plot_umap_combined <- function(p_list, pdf_file, ncol=3, widths=NULL, height=5, width=20) {
  combined <- wrap_plots(p_list, ncol=ncol, widths=widths)
  pdf(pdf_file, height=height, width=width)
  print(combined)
  dev.off()
}

# UpSet plot example ----
expr_list_trgv <- get_expr_list(data, trgv)
upset(fromList(expr_list_trgv),
      nsets = length(expr_list_trgv),
      sets = names(expr_list_trgv),
      nintersects = 20, 
      mb.ratio = c(0.6,0.4),
      order.by = "freq")

# Classify cells ----
res_trgv <- classify_max_gene(data, trgv, "trgv")
res_trdv <- classify_max_gene(data, trdv, "trdv")

# Plot bar charts ----
plot_classified_bar(res_trgv$df_chain, "trgv", "chain_type_trgv_count.pdf", height=5, width=8)
plot_classified_bar(res_trdv$df_chain, "trdv", "chain_type_trdv_count.pdf", height=5, width=8)

# Combine Trgv and Trdv for metadata ----
df_chain <- data.frame(trgv = res_trgv$max_gene,
                       trdv = res_trdv$max_gene,
                       trgv_trdv = paste(res_trgv$max_gene, res_trdv$max_gene, sep="_"))
data <- AddMetaData(data, df_chain)

# UMAP plots ----
p3 <- DimPlot(data, group.by="trgv", split.by="group")
p4 <- DimPlot(data, group.by="trdv", split.by="group")
combined1 <- p3 + plot_spacer() + p4 + plot_layout(ncol=3, widths=c(1,0,1))

p5 <- DimPlot(data, group.by="trgv_trdv", split.by="group")
combined2 <- p5 + plot_spacer() + plot_layout(ncol=2, widths=c(1,0.7))

pdf("chain_type_umap_split.pdf", height=5, width=20)
print(combined1)
print(combined2)
dev.off()

# Plot percentages ----
df_pct_all <- plot_group_pct(data, "trgv_trdv", "chain_type_pct_2groups.pdf", height=5, width=12)
write.csv(df_pct_all, "chain_type_pct_2groups.csv")

# Subset classified cells ----
data$classified = !grepl("Unclassified", data$trgv_trdv)
data_classified = subset(data, subset=classified)

df_pct_classified <- plot_group_pct(data_classified, "trgv_trdv", 
                                    "chain_type_classified_pct_2groups.pdf", height=5, width=12)
write.csv(df_pct_classified, "chain_type_classified_pct_2groups.csv")
