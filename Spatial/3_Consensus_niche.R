rm(list = ls())
library(compositions)
library(tidyverse)
library(clustree)
library(uwot)
library(scran)
library(cluster)
#BiocManager::install("compositions")

setwd("~/Project/Lung/Spatial/2_Annotation")
pbs_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/PBS/means_cell_abundance.csv", row.names = 1)
sa_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/SA/means_cell_abundance.csv", row.names = 1)

setwd("../3_colocation/Consensus")
table(colnames(pbs_merged_decov) == colnames(sa_merged_decov))
integrated_compositions = rbind(pbs_merged_decov, sa_merged_decov)

colnames(integrated_compositions) <- gsub(
  pattern = "^meanscell_abundance_w_sf_",
  replacement = "",
  x = colnames(integrated_compositions)
)

library(dplyr)
library(purrr)
k_vect = 2:20
p = 0.8
n_iter = 100
expr = t(integrated_compositions)

consensus_list <- map(k_vect, function(k){
  message("Running k = ", k)
  
  # 初始化共识矩阵
  consensus_matrix <- matrix(0, ncol(expr), ncol(expr))
  colnames(consensus_matrix) <- colnames(expr)
  rownames(consensus_matrix) <- colnames(expr)
  
  for(i in seq_len(n_iter)){
    # ① 随机子采样
    sampled <- sample(colnames(expr), size = floor(ncol(expr) * p))
    
    # ② 对子集聚类（方法可以换）
    cl <- kmeans(t(expr[, sampled]), centers = k, iter.max = n_iter)$cluster
    
    # ③ 更新共识矩阵：同一个 cluster → 累加 1
    for(c in unique(cl)){
      members <- names(cl[cl == c])
      consensus_matrix[members, members] <-
        consensus_matrix[members, members] + 1
    }
  }
  
  # 归一化（除以迭代次数）
  consensus_matrix <- consensus_matrix / n_iter
  
  list(k = k, consensus = consensus_matrix)
})

pac_score <- function(consensus_matrix){
  cm <- consensus_matrix[upper.tri(consensus_matrix)]
  mean(cm > 0.1 & cm < 0.9)
}

pac_list <- map_dbl(consensus_list, ~ pac_score(.x$consensus))
names(pac_list) <- k_vect

## CDF----
consensus_CDF <- function(M){
  x <- M[upper.tri(M)]
  ecdf(x)
}

CDF_list <- lapply(consensus_list, function(x){
  consensus_CDF(x$consensus)
})

colors <- colorRampPalette(c("steelblue", "firebrick"))(length(k_vect))

plot(NULL, xlim=c(0,1), ylim=c(0,1),
     xlab="Consensus index", ylab="CDF",
     main="Consensus CDF Curves")

for (i in seq_along(k_vect)){
  curve <- CDF_list[[i]]
  xs <- seq(0,1,by=0.01)
  ys <- curve(xs)
  lines(xs, ys, col=colors[i], lwd=2)
}
legend("bottomright", legend=k_vect, col=colors, lty=1)

AUC <- function(CDF){
  xs <- seq(0, 1, by=0.01)
  mean(CDF(xs))
}

AUC_values <- sapply(CDF_list, AUC)
Delta_AUC <- c(NA, diff(AUC_values))  # Δ(k)

plot(k_vect, Delta_AUC, type="b", pch=16,
     xlab="k", ylab="Delta AUC",
     main="Delta Area Curve")

## Plot----
best_k <- 4

best_idx <- which(k_vect == best_k)

# 提取共识矩阵
best_consensus <- consensus_list[[best_idx]]$consensus

# 用层次聚类
hc <- hclust(as.dist(1 - best_consensus), method = "average")

# 得到最终 cluster（niche）
final_clusters <- cutree(hc, k = best_k)

# 变成 data.frame
niche_label <- tibble(
  spot_id = names(final_clusters),
  niche = paste0("niche_", final_clusters)
)

##UMAP----
comp_umap <- uwot::umap(integrated_compositions)
comp_umap <- as.data.frame(comp_umap)
colnames(comp_umap) <- c("V1","V2")
comp_umap$spot_id <- rownames(integrated_compositions)

comp_umap <- comp_umap %>%
  left_join(niche_label, by = "spot_id")

ggplot(comp_umap, aes(V1, V2, color = niche)) +
  ggrastr::geom_point_rast(size = 0.07) +
  theme_classic() +
  labs(title = paste("UMAP - best k =", best_k))

integrated_compositions$spot_id <- rownames(integrated_compositions)
integrated_compositions = integrated_compositions %>%
  left_join(niche_label, by = "spot_id")

library(tidyverse)

# ----------------------------
# 1. 整理数据：长表形式
# ----------------------------
plot_df <- integrated_compositions %>%
  # pivot_longer 只对 cell type 做长表
  pivot_longer(
    cols = -c(spot_id, niche), 
    names_to = "cell_type",
    values_to = "ct_prop"
  )

# ----------------------------
# 2. 绘图：每个 cell type 一个小提琴图
# ----------------------------

plt <- plot_df %>%
  ggplot(aes(x = niche, y = ct_prop, fill = niche)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.4) +
  geom_boxplot(width = 0.1, outlier.size = 0.5, alpha = 0.1) +
  theme_classic() +
  xlab("Niche") +
  ylab("Cell type proportion") +
  facet_wrap(~cell_type, scales = "free_y") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.text = element_text(size = 10)
  )

plt
cairo_pdf("niche_vln_k4.pdf", height = 9, width = 12)
plt
dev.off()

##Heatmap----
library(dplyr)
library(tidyr)
library(ggplot2)
library(pheatmap)

# 假设 integrated_compositions 的列结构：
# [spot_id | niche | celltype1 | celltype2 | ... ]

# 1. 计算每个 niche 中，各细胞类型的中位数
median_mat <- integrated_compositions %>%
  group_by(niche) %>%
  summarise(across(-spot_id, median)) %>%   # 除 spot_id 以外所有列取中位数
  as.data.frame()

# 把 niche 设置成 rownames
rownames(median_mat) <- median_mat$niche
median_mat$niche <- NULL

# 2. 转成 matrix
mat <- as.matrix(median_mat)

# 3.绘制热图
p = pheatmap(
  mat,
  scale = "column",            # 可选，让每行进行标准化
  clustering_method = "ward.D2",
  border_color = NA,
  fontsize_row = 10,
  fontsize_col = 10,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100)
)

cairo_pdf("niche_heatmap_k4.pdf", height = 3.3, width = 7)
print(p)
dev.off()


# Function----
run_consensus_analysis <- function(best_k,
                                   integrated_compositions,
                                   consensus_list,
                                   k_vect) {
  
  message(">>> Running pipeline for k = ", best_k)
  
  integrated_compositions <- integrated_compositions %>%
    dplyr::select(-any_of(c("spot_id", "niche")))
  # 1. 提取 cluster label（niche）
  
  best_idx <- which(k_vect == best_k)
  best_consensus <- consensus_list[[best_idx]]$consensus
  
  hc <- hclust(as.dist(1 - best_consensus), method = "average")
  final_clusters <- cutree(hc, k = best_k)
  
  niche_label <- tibble(
    spot_id = names(final_clusters),
    niche = paste0("niche_", final_clusters)
  )
  
  
  # 2. 整合 niche 到 compositions
  
  integrated_compositions$spot_id <- rownames(integrated_compositions)
  comp <- integrated_compositions %>%
    left_join(niche_label, by = "spot_id")
  
  
  # 3. UMAP
  
  comp_umap <- uwot::umap(integrated_compositions[, setdiff(colnames(integrated_compositions),
                                                            c("spot_id","niche"))])
  
  comp_umap <- as.data.frame(comp_umap)
  colnames(comp_umap) <- c("V1","V2")
  comp_umap$spot_id <- rownames(integrated_compositions)
  
  comp_umap <- comp_umap %>% 
    left_join(niche_label, by = "spot_id")
  
  umap_plot <- ggplot(comp_umap, aes(V1, V2, color = niche)) +
    ggrastr::geom_point_rast(size = 0.07) +
    theme_classic() +
    labs(title = paste("UMAP - best k =", best_k))
  
  
  # 4. Violin plot
  
  plot_df <- comp %>%
    pivot_longer(
      cols = -c(spot_id, niche),
      names_to = "cell_type",
      values_to = "ct_prop"
    )
  
  plt <- plot_df %>%
    ggplot(aes(x = niche, y = ct_prop, fill = niche)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.4) +
    geom_boxplot(width = 0.1, outlier.size = 0.5, alpha = 0.1) +
    theme_classic() +
    xlab("Niche") +
    ylab("Cell type proportion") +
    facet_wrap(~cell_type, scales = "free_y") +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      strip.text = element_text(size = 10)
    ) +
    labs(title = paste("Niche Cell Proportions Violin – k =", best_k))
  
  
  # 5. Heatmap
  
  median_mat <- comp %>%
    group_by(niche) %>%
    summarise(across(-spot_id, median)) %>%
    as.data.frame()
  
  rownames(median_mat) <- median_mat$niche
  median_mat$niche <- NULL
  
  mat <- as.matrix(median_mat)
  
  p <- pheatmap(
    mat,
    scale = "column",
    clustering_method = "ward.D2",
    border_color = NA,
    fontsize_row = 10,
    fontsize_col = 10,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    silent = TRUE
  )
  
  return(list(
    umap = umap_plot,
    violin = plt,
    heatmap = p,
    niche_label = niche_label
  ))
}

## function k = 4----
res4 <- run_consensus_analysis(
  best_k = 4,
  integrated_compositions = integrated_compositions,
  consensus_list = consensus_list,
  k_vect = k_vect
)

# 保存 violin
cairo_pdf("niche_vln_k4.pdf", width = 12, height = 9)
print(res4$violin)
dev.off()

# 保存 heatmap
cairo_pdf("niche_heatmap_k4.pdf", width = 3.3, height = 3)
print(res4$heatmap)
dev.off()

## function k = 7----
res7 <- run_consensus_analysis(
  best_k = 7,
  integrated_compositions = integrated_compositions,
  consensus_list = consensus_list,
  k_vect = k_vect
)

cairo_pdf("niche_vln_k7.pdf", width = 18, height = 9)
print(res7$violin)
dev.off()

cairo_pdf("niche_heatmap_k7.pdf", width = 7, height = 3.8)
print(res7$heatmap)
dev.off()

dev.new()
