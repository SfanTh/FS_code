rm(list = ls())
setwd("~/Project/Lung/Spatial/2_Annotation")
pbs_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/PBS/q05_cell_abundance.csv", row.names = 1)
sa_merged_decov = read.csv("./Cell2loc_merged/cell2location_map/SA/q05_cell_abundance.csv", row.names = 1)

hist(pbs_merged_decov$q05cell_abundance_w_sf_γδ.T)
hist(sa_merged_decov$q05cell_abundance_w_sf_γδ.T)

normalize_to_proportion <- function(cell2loc_matrix) {
  
  prop_matrix <- cell2loc_matrix / rowSums(cell2loc_matrix)
 
  prop_matrix[is.na(prop_matrix)] <- 0
  return(prop_matrix)
}

pbs_prop = normalize_to_proportion(pbs_merged_decov)
sa_prop = normalize_to_proportion(sa_merged_decov)

hist(pbs_prop$q05cell_abundance_w_sf_γδ.T)
hist(sa_prop$q05cell_abundance_w_sf_γδ.T)

library(ggplot2)
library(gridExtra)

hist_data <- data.frame(
  Abundance = c(pbs_prop$q05cell_abundance_w_sf_γδ.T, 
                sa_prop$q05cell_abundance_w_sf_γδ.T),
  Sample = rep(c("PBS", "SA"), 
               c(length(pbs_prop$q05cell_abundance_w_sf_γδ.T), 
                 length(sa_prop$q05cell_abundance_w_sf_γδ.T)))
)

library(patchwork)


p1 <- ggplot(hist_data, aes(x = Abundance, fill = Sample)) +
  geom_histogram(alpha = 0.6, position = "identity", bins = 30) +
  labs(title = "Overlay Histograms", x = "q05 Abundance", y = "Count") +
  theme_minimal() +
  scale_fill_manual(values = c("PBS" = "#1f77b4", "SA" = "#ff7f0e"))


p2 <- ggplot(hist_data, aes(x = Abundance, fill = Sample)) +
  geom_histogram(bins = 30, color = "white") +
  facet_wrap(~ Sample, ncol = 2) +
  labs(title = "Faceted Histograms", x = "q05 Abundance", y = "Count") +
  theme_minimal() +
  scale_fill_manual(values = c("PBS" = "#1f77b4", "SA" = "#ff7f0e"))


p3 <- ggplot(hist_data, aes(x = Sample, y = Abundance, fill = Sample)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 0.5, alpha = 0.3) +
  labs(title = "Boxplot Comparison", x = "", y = "q05 Abundance") +
  theme_minimal() +
  scale_fill_manual(values = c("PBS" = "#1f77b4", "SA" = "#ff7f0e"))


p4 <- ggplot(hist_data, aes(x = Abundance, color = Sample)) +
  geom_density(size = 1) +
  labs(title = "Density Curves", x = "q05 Abundance", y = "Density") +
  theme_minimal() +
  scale_color_manual(values = c("PBS" = "#1f77b4", "SA" = "#ff7f0e"))


(p1 + p2) / (p3 + p4) +
  plot_annotation(title = "Comprehensive Comparison of γδ T Cells q05 Abundance",
                  subtitle = "PBS vs SA Samples",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16)))


sum(pbs_merged_decov$q05cell_abundance_w_sf_γδ.T)/ sum(pbs_merged_decov)
sum(sa_merged_decov$q05cell_abundance_w_sf_γδ.T)/ sum(sa_merged_decov)



