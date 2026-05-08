rm(list = ls())
gc()
setwd("~/Project/Lung/4_GD")

library(Seurat)
library(ggplot2)
library(UpSetR)
library(patchwork)
library(reshape2)
library(scales)
library(dplyr)
library(qs)
BiocManager::install("UpSetR")

data = readRDS("../2_Annotation/data_subsetT_250330.rds")

trgv = c("Trgv1", "Trgv2", "Trgv3", "Trgv4", "Trgv5", "Trgv6", "Trgv7")
trdv = c("Trdv1", "Trdv2-1", "Trdv2-2", "Trdv3", "Trdv4", "Trdv5")

trgv %in% rownames(data)
trdv %in% rownames(data)

# Create binary expression matrix for Trgv genes ----
expr = GetAssayData(data, layer = "counts")[trgv, ]
expr_bin <- t(expr > 2)
expr_bin_df <-  as.data.frame(expr_bin)

expr_list <- lapply(colnames(expr_bin_df), function(gene){
  rownames(expr_bin_df)[expr_bin_df[[gene]] == 1]
})
names(expr_list) <- colnames(expr_bin_df)

# Plot UpSet plot for Trgv expression ----
upset(fromList(expr_list),
      nsets = length(expr_list),
      sets = colnames(expr_bin_df),
      nintersects = 20, 
      mb.ratio = c(0.6,0.4),
      order.by = "freq")

# Classify cells by max expression gene ----
chain_type <- "Trgv"
expr = GetAssayData(data, layer = "counts")[trdv, ]

max_gene <- apply(expr, 2, function(x){
  if(all(x == 0)){
    return("Unclassified")
  } else {
    return(names(x)[which.max(x)])
  }
})

table_chain <- table(max_gene)
table_chain <- sort(table_chain, decreasing = TRUE)
df_chain <- as.data.frame(table_chain)
colnames(df_chain) <- c(chain_type, "CellCount")
print(df_chain)

df_chain[[chain_type]] <- factor(df_chain[[chain_type]], levels = sort(as.character(df_chain[[chain_type]])))
p2 = ggplot(df_chain, aes_string(x = chain_type, y = "CellCount", fill = chain_type)) +
  geom_bar(stat = "identity") +
  theme_test() +
  labs(title = paste("Cells classified by dominant", chain_type, "gene"),
       x = paste(chain_type, "gene"), y = "Number of cells")
pdf("chain_type_count.pdf", height = 5, width = 8)
print(p2)
dev.off()

# Combine Trgv and Trdv into metadata ----
df_chain_trdv = max_gene
df_chain_trgv = max_gene
df_chain = data.frame(trdv = df_chain_trdv,
                      trgv = df_chain_trgv,
                      trgv_trdv = paste(df_chain_trgv,df_chain_trdv,sep = "_"))
table(df_chain$trgv, df_chain$trdv)

data = AddMetaData(data, df_chain)
qsave(data, "data_chain.qs")

# Create crosstab of Trgv and Trdv ----
crosstable <- table(df_chain$trgv, df_chain$trdv)

# Convert to long format
df_long <- melt(crosstable)
colnames(df_long) <- c("Trgv", "Trdv", "Count")

# Row normalization
df_long <- df_long %>%
  group_by(Trgv) %>%
  mutate(RowNorm = Count / sum(Count)) %>%
  ungroup()

# Column normalization
df_long <- df_long %>%
  group_by(Trdv) %>%
  mutate(ColNorm = Count / sum(Count)) %>%
  ungroup()

# Heatmap p1: count only
p1 <- ggplot(df_long, aes(x = Trdv, y = Trgv, fill = Count)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "grey95", high = "steelblue") +
  theme_minimal() +
  labs(title = "Heatmap p1: count", x = "Trdv", y = "Trgv", fill = "Count") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Heatmap p2: count with numbers
p2 <- ggplot(df_long, aes(x = Trdv, y = Trgv, fill = Count)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Count), color = "black") +
  scale_fill_gradient(low = "grey95", high = "steelblue") +
  theme_minimal() +
  labs(title = "Heatmap p2: count with numbers", x = "Trdv", y = "Trgv", fill = "Count") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Heatmap p3: row normalized
p3 <- ggplot(df_long, aes(x = Trdv, y = Trgv, fill = RowNorm)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "grey95", high = "steelblue") +
  theme_minimal() +
  labs(title = "Heatmap p3: row normalized", x = "Trdv", y = "Trgv", fill = "Row frac") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Heatmap p4: column normalized
p4 <- ggplot(df_long, aes(x = Trdv, y = Trgv, fill = ColNorm)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "grey95", high = "steelblue") +
  theme_minimal() +
  labs(title = "Heatmap p4: column normalized", x = "Trdv", y = "Trgv", fill = "Col frac") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Save as PDF
pdf("trgv_trdv_heatmaps.pdf", height = 5, width = 5.5)
print(p1)
print(p2)
print(p3)
print(p4)
dev.off()


# Plot UMAP colored by chain ----
p3 = DimPlot(data, group.by = "trgv", label = T, label.size = 3)+ NoLegend()
p4 = DimPlot(data, group.by = "trdv", label = T, label.size = 3)+ NoLegend()
p5 = DimPlot(data, group.by = "trgv_trdv", label = T, label.size = 3)+ NoLegend()
pdf("chain_type_umap_nolegend.pdf", height = 5, width = 5)
print(p3)
print(p4)
print(p5)
dev.off()

# Plot UMAP split by group ----
p3 = DimPlot(data, group.by = "trgv", split.by = "group", label = T, label.size = 3)+NoLegend()
p4 = DimPlot(data, group.by = "trdv", split.by = "group", label = T, label.size = 3)+NoLegend()
p5 = DimPlot(data, group.by = "trgv_trdv", split.by = "group", label = T, label.size = 3)+NoLegend()
pdf("chain_type_umap_split_nolenged.pdf", height = 5, width = 9)
print(p3)
print(p4)
print(p5)
dev.off()

# Combine UMAP plots with spacing ----
p3 = DimPlot(data, group.by = "trgv", split.by = "group") 
p4 = DimPlot(data, group.by = "trdv", split.by = "group")
combined1 <- p3 + plot_spacer() + p4 + 
  plot_layout(ncol = 3, widths = c(1, 0, 1))

p5 = DimPlot(data, group.by = "trgv_trdv", split.by = "group")
combined2 <- p5 + plot_spacer() + 
  plot_layout(ncol = 2, widths = c(1, 0.7)) 
pdf("chain_type_umap_split.pdf", height = 5, width = 20)
print(combined1)
print(combined2)
dev.off()

# Calculate percentage of cells per group ----
library(dplyr)
meta_df <- data@meta.data
meta_df$chain = meta_df$trgv_trdv

df_pct <- meta_df %>%
  group_by(group, chain) %>%
  summarise(CellCount = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(Percent = CellCount / sum(CellCount) * 100)

p11 = ggplot(df_pct, aes(x = group, y = Percent, fill = chain)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_test() +
  labs(title = "Percentage of Trgv/Trdv per Group",
       x = "Group",
       y = "Percentage of cells") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
pdf("chain_type_pct_2groups.pdf", height = 5, width = 15)
print(p11)
dev.off()

write.csv(df_pct, "chain_type_pct_2groups.csv")

# Subset classified cells ----
data$classified = !grepl("Unclassified", data$trgv_trdv)
data_classified = subset(data, subset = classified)
#qsave(data_classified, "data_classified_chain.qs")

table(data_classified$trgv, data_classified$trdv)

# Plot UMAP for classified cells ----
p6 = DimPlot(data_classified, group.by = "trgv", split.by = "group") 
p7 = DimPlot(data_classified, group.by = "trdv", split.by = "group")
combined1 <- p6 + plot_spacer() + p7 + 
  plot_layout(ncol = 3, widths = c(1, 0, 1))

p8 = DimPlot(data_classified, group.by = "trgv_trdv", split.by = "group")
combined2 <- p8 + plot_spacer() + 
  plot_layout(ncol = 2, widths = c(1, 0.9)) 
pdf("chain_type_classified_umap_split.pdf", height = 5, width = 20)
print(combined1)
print(combined2)
dev.off()

# Calculate percentage of classified cells per group ----
meta_df <- data_classified@meta.data

plot_chain_pct <- function(meta_df, chain_col, title, min_cells = 100) {
  meta_df$chain <- meta_df[[chain_col]]
  
  # 统计每个 chain 在每个 group 的细胞数
  df_count <- meta_df %>%
    group_by(group, chain) %>%
    summarise(CellCount = n(), .groups = "drop")
  
  # 将 CellCount < min_cells 的归为 Other
  df_count <- df_count %>%
    mutate(chain = ifelse(CellCount < min_cells, "Other", chain))
  
  # 重新计算百分比
  df_pct <- df_count %>%
    group_by(group, chain) %>%
    summarise(CellCount = sum(CellCount), .groups = "drop") %>%
    group_by(group) %>%
    mutate(Percent = CellCount / sum(CellCount) * 100)
  
  p <- ggplot(df_pct, aes(x = group, y = Percent, fill = chain)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_test() +
    labs(title = title,
         x = "Group",
         y = "Percentage of cells") +
    scale_y_continuous(labels = percent_format(scale = 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  return(p)
}

# 生成图
p9 <- plot_chain_pct(meta_df,min_cells = 0, "trgv", "Percentage of Trgv per Group")
p10 <- plot_chain_pct(meta_df, min_cells = 0,"trdv", "Percentage of Trdv per Group")
p11 <- plot_chain_pct(meta_df,min_cells = 0, "trgv_trdv", "Percentage of Trgv_Trdv per Group")
p12 <- plot_chain_pct(meta_df,min_cells = 100, "trgv_trdv", "Percentage of Trgv_Trdv per Group")

combined12 <- p12 + plot_spacer() + 
  plot_layout(ncol = 2, widths = c(1, 4.3))
pdf("chain_type_classified_pct_2groups.pdf", height = 5, width = 12)
print(p9+p10+p11)
print(combined12)
dev.off()

write.csv(df_pct, "chain_type_classified_pct_2groups.csv")
