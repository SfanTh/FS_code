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

setwd("../3_colocation")
table(colnames(pbs_merged_decov) == colnames(sa_merged_decov))
integrated_compositions = rbind(pbs_merged_decov, sa_merged_decov)

colnames(integrated_compositions) <- gsub(
  pattern = "^meanscell_abundance_w_sf_",
  replacement = "",
  x = colnames(integrated_compositions)
)
#integrated_compositions = integrated_compositions

k_vect <- c(10, 20,30,40,50)
k_vect <- set_names(k_vect, paste0("k_",k_vect))

cluster_info <- map(k_vect, function(k){
  print(k)
  print("Generating SNN")
  snn_graph <- scran::buildSNNGraph(x = t(integrated_compositions %>% as.data.frame() %>% as.matrix()), k = k)
  print("Louvain clustering")
  clust.louvain <- igraph::cluster_louvain(snn_graph)
  clusters <- tibble(cluster = clust.louvain$membership,
                     spot_id = rownames(integrated_compositions))
})

cluster_info <- cluster_info %>% 
  enframe() %>%
  unnest() %>%
  pivot_wider(names_from = name,
              values_from = cluster)

apply(cluster_info, 2, max)

k_vect <- set_names(names(k_vect))

subsampling_mean_ss <- map(k_vect, function(k){
  print(k)
  
  cluster_info_summary <- cluster_info %>%
    group_by_at(k) %>%
    summarize(ncells = floor(n() * 0.3))
  
  cells <- cluster_info %>%
    dplyr::select_at(c("spot_id", k)) %>%
    group_by_at(k) %>%
    nest() %>%
    left_join(cluster_info_summary) %>%
    mutate(data = map(data, ~ .x[[1]])) %>%
    mutate(selected_cells = map2(data, ncells, function(dat,n){
      sample(dat, n)
    })) %>%
    pull(selected_cells) %>%
    unlist()
  
  dist_mat <- dist(integrated_compositions[cells, ])
  
  k_vect <- purrr::set_names(cluster_info[[k]], cluster_info[["spot_id"]])[cells]
  
  sil <- cluster::silhouette(x = k_vect, dist = dist_mat)
  
  mean(sil[, 'sil_width'])
  
})

subsampling_mean_ss <- enframe(subsampling_mean_ss) %>% 
  unnest() %>%
  dplyr::filter()

niche_resolution <- dplyr::filter(subsampling_mean_ss, 
                                  value == max(value)) %>%
  pull(name)

comp_umap <- uwot::umap(integrated_compositions)
comp_umap <- as.data.frame(comp_umap)
colnames(comp_umap) <- c("V1","V2")
comp_umap$row_id <- rownames(integrated_compositions)
comp_umap$niche <- cluster_info[[niche_resolution]]

plt <- comp_umap %>%
  ggplot(aes(x = V1, y = V2, 
             color = as.character(niche))) +
  ggrastr::geom_point_rast(size = 0.1) +
  theme_classic() +
  xlab("UMAP1") +
  ylab("UMAP2") +
  guides(colour = guide_legend(override.aes = list(size=4)))

plot(plt)

cts <- set_names(colnames(integrated_compositions))


walk(cts, function(ct){
  
  plot_df <- comp_umap %>%
    mutate(ct_prop = integrated_compositions[ , ct])
  
  plt <- plot_df %>%
    ggplot(aes(x = V1, y = V2, 
               color = ct_prop)) +
    ggrastr::geom_point_rast(size = 0.07) +
    theme_classic() +
    ggtitle(ct) +
    xlab("UMAP1") +
    ylab("UMAP2")
  
  plot(plt)
  
})

dev.off()

cluster_info <- comp_umap %>%
  dplyr::select(c("row_id","niche")) %>%
  dplyr::rename("niche" = niche) %>%
  dplyr::mutate(ct_niche = paste0("niche_", niche))

niche_summary_pat <- integrated_compositions %>%
  as.data.frame() %>%
  rownames_to_column("row_id") %>%
  pivot_longer(-row_id,values_to = "ct_prop", 
               names_to = "cell_type") %>%
  left_join(cluster_info) %>%
  mutate(orig.ident = strsplit(row_id, "[..]") %>%
           map_chr(., ~ .x[1])) %>%
  group_by(orig.ident, ct_niche, cell_type) %>%
  summarize(median_ct_prop = median(ct_prop))

niche_summary <- niche_summary_pat %>%
  ungroup() %>%
  group_by(ct_niche, cell_type) %>%
  summarise(patient_median_ct_prop = median(median_ct_prop))

# Data manipulation to have clustered data

niche_summary_mat <- niche_summary %>%
  pivot_wider(values_from = patient_median_ct_prop, 
              names_from =  cell_type, values_fill = 0) %>%
  column_to_rownames("ct_niche") %>%
  as.matrix()

niche_order <- hclust(dist(niche_summary_mat))
niche_order <- niche_order$labels[niche_order$order]

ct_order <- hclust(dist(t(niche_summary_mat)))
ct_order <- ct_order$labels[ct_order$order]

# Find characteristic cell types of each niche
# We have per patient the proportion of each cell-type in each niche

run_wilcox_up <- function(prop_data){
  
  prop_data_group <- prop_data[["ct_niche"]] %>%
    unique() %>%
    set_names()
  
  map(prop_data_group, function(g){
    
    test_data <- prop_data %>%
      mutate(test_group = ifelse(ct_niche == g,
                                 "target", "rest")) %>%
      mutate(test_group = factor(test_group,
                                 levels = c("target", "rest")))
    
    wilcox.test(median_ct_prop ~ test_group, 
                data = test_data,
                alternative = "greater") %>%
      broom::tidy()
  }) %>% enframe("ct_niche") %>%
    unnest()
  
}

wilcoxon_res <- niche_summary_pat %>%
  ungroup() %>%
  group_by(cell_type) %>%
  nest() %>%
  mutate(wres = map(data, run_wilcox_up)) %>%
  dplyr::select(wres) %>%
  unnest() %>%
  ungroup() %>%
  mutate(p_corr = p.adjust(p.value))

wilcoxon_res <- wilcoxon_res %>%
  mutate(significant = ifelse(p_corr <= 0.01, "*", ""))

library(R.utils)
mkdirs("niche_mapping")
write.table(niche_summary_pat, file = "./niche_mapping/niche_summary_pat.txt", 
            col.names = T, row.names = F, quote = F, sep = "\t")

write.table(wilcoxon_res, file = "./niche_mapping/wilcoxon_res_cells_niches.txt", 
            col.names = T, row.names = F, quote = F, sep = "\t")

mean_ct_prop_plt <- niche_summary %>%
  left_join(wilcoxon_res, by = c("ct_niche", "cell_type")) %>%
  mutate(cell_type = factor(cell_type, levels = ct_order),
         ct_niche = factor(ct_niche, levels = niche_order)) %>%
  ungroup() %>%
  group_by(cell_type) %>%
  mutate(scaled_pat_median = (patient_median_ct_prop - mean(patient_median_ct_prop))/sd(patient_median_ct_prop)) %>%
  ungroup() %>%
  ggplot(aes(x = cell_type, y = ct_niche, fill = scaled_pat_median)) +
  geom_tile() +
  geom_text(aes(label = significant)) +
  theme_test()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 12),
        legend.position = "bottom",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        axis.text.y = element_text(size=12)) +
  scale_fill_gradient(high = "#ffd89b", low = "#19547b")


# Finally describe the proportions of those niches in all the data
cluster_counts <- cluster_info %>%
  dplyr::select_at(c("row_id", "ct_niche")) %>%
  group_by(ct_niche) %>%
  summarise(nspots = length(ct_niche)) %>%
  mutate(prop_spots = nspots/sum(nspots))

write_csv(cluster_counts, file = "./niche_mapping/niche_prop_summary.csv")

barplts <- cluster_counts %>%
  mutate(ct_niche = factor(ct_niche, levels = niche_order)) %>%
  ggplot(aes(y = ct_niche, x = prop_spots)) +
  geom_bar(stat = "identity") +
  theme_classic() + ylab("") +
  theme(axis.text.y = element_blank(),
        plot.margin = unit(c(1, 1, 1, 1), "cm"),
        axis.text.x = element_text(size=12)) 

niche_summary_plt <- cowplot::plot_grid(mean_ct_prop_plt, barplts, align = "hv", axis = "tb",rel_widths = c(7, 3))

cairo_pdf("./niche_mapping/characteristic_ct_niches.pdf", height = 5, width = 12)

plot(niche_summary_plt)

dev.off()

cairo_pdf(file = "./niche_mapping/niche_summary_pat.pdf", height = 15, width = 8)
niche_summary_pat %>%
  ggplot(aes(x = ct_niche, y  = median_ct_prop)) +
  geom_boxplot() +
  theme_test()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  facet_wrap(.~cell_type, ncol = 3,scales = "free_y")
dev.off()

# neighbor composition---
library(FNN) 
k <- 10   # number of nearest neighbors
w_self <- 0.5
w_neighbors <- 0.5

# ---- find nearest neighbors for each spot ----
coords = pbs@images$PBS@image
nn_info <- get.knn(coords, k = k)

neighbor_idx <- nn_info$nn.index   # matrix: spot × k

# ---- initialize output matrix ----
new_comps <- compositions * 0

# ---- compute new composition for each spot ----
for(i in 1:nrow(compositions)){
  
  self_vec <- compositions[i, ]
  
  neigh_vec <- compositions[neighbor_idx[i, ], , drop = FALSE]
  neigh_mean <- colMeans(neigh_vec)
  
  new_comps[i, ] <- 
    w_self * self_vec +
    w_neighbors * neigh_mean
}

# ---- keep rownames ----
rownames(new_comps) <- rownames(compositions)
