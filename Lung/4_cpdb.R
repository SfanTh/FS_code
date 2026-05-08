
setwd("~/Project/Lung/Lung/4_CCC")
library(Seurat)
library(dplyr)
library(ggplot2)
library(qs)
source("~/CCC/supple_function/ConvertMouse-HumanGene0917.R")

data = qread("../2_Annotation/anno_characterized.qs") 
table(data$Minorcelltype)
table(data$group)

# 查看每组数量
table(data$group)

# CellPhoneDB 需要的数据位于 RNA assay（若不是，请改为对应的 Assay）
DefaultAssay(data) <- "RNA"

# 获取表达矩阵
expr <- GetAssayData(data, slot = "data")  # normalized data，也可用 "counts" 看需要

# 遍历每个 group 导出文件
for (g in unique(data$group)) {
  message("Processing group: ", g)
  
  # 选择该组的细胞
  cells_use <- colnames(data)[data$group == g]
  
  # 生成 meta.txt —— 每行：Cell Barcode \t Cell Type
  meta <- data.frame(
    Cell = cells_use,
    cell_type = data$Minorcelltype[cells_use],
    stringsAsFactors = FALSE
  )
  
  # 导出 meta.txt
  write.table(meta, paste0("meta_", g, ".txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  
  # 生成 counts.txt —— 行是 gene，列是细胞
  counts <- expr[, cells_use]
  counts <- as.data.frame(as.matrix(counts))
  rownames(counts) = pull(ConvertMouseGeneToHuman(rownames(counts)), Homo_symbol_filled) %>% make.unique()
  
  # 导出 counts.txt
  write.table(counts, paste0("counts_", g, ".txt"),
              sep = "\t", quote = FALSE, row.names = TRUE)
}

library(ktplots)
library(dplyr)
library(ggplot2)
# SA组
sa_means <- read.delim("./out/SA_result/statistical_analysis_means_10_19_2025_103942.txt", sep = "\t", check.names = FALSE)
sa_pvals <- read.delim("./out/SA_result/statistical_analysis_pvalues_10_19_2025_103942.txt", sep = "\t", check.names = FALSE)

# PBS组（示例路径）
pbs_means <- read.delim("./out/PBS_result/statistical_analysis_means_10_19_2025_103849.txt", sep = "\t", check.names = FALSE)
pbs_pvals <- read.delim("./out/PBS_result/statistical_analysis_pvalues_10_19_2025_103849.txt", sep = "\t", check.names = FALSE)

meta <- data.frame(
  cell = colnames(data),
  cell_type = data$Minorcelltype
)

idents <- meta$cell_type

# ==============================
# 🧊 (1) 通讯数量热图（heatmap）
# ==============================

p_heat_sa <- plot_cpdb_heatmap(
  means = sa_means,
  pvals = sa_pvals,
  idents = idents,
  pval_cutoff = 0.05,
  keep_significant_only = TRUE,
  title = "Significant interactions - SA"
)

p_heat_pbs <- plot_cpdb_heatmap(
  means = pbs_means,
  pvals = pbs_pvals,
  idents = idents,
  pval_cutoff = 0.05,
  keep_significant_only = TRUE,
  title = "Significant interactions - PBS"
)


pdf("CPDB_Heatmap_TwoGroups.pdf", width=6, height=6)
print(p_heat_sa)
grid::grid.newpage()
print(p_heat_pbs)
dev.off()

# ==============================
# 🎨 (2) 气泡图（dotplot）
# ==============================
target_cell <- "GD T cell"
p_dot_sa <- plot_cpdb(
  means = sa_means,
  pvals = sa_pvals,
  scdata = data,
  celltype_key = "Minorcelltype",  # meta列名
  cell_type1 = target_cell ,                 # 默认即可
  cell_type2 = "."                  # 默认即可
)

p_dot_pbs <- plot_cpdb(
  means = pbs_means,
  pvals = pbs_pvals,
  scdata = data,
  celltype_key = "Minorcelltype",  # meta列名
  cell_type1 = target_cell ,                 # 默认即可
  cell_type2 = "."                  # 默认即可
)

pdf("CPDB_Dotplot_TwoGroups.pdf", width=14, height=7)
(p_dot_pbs | p_dot_sa) + plot_layout(guides = "collect")
dev.off()

# ==============================
# 🧬 (3) 只展示 γδ T cell 相关通讯的 dotplot
# ==============================

target_cell <- "GD T cell"  # 注意与 meta 中的名字完全一致

table_dot_sa_gd <- plot_cpdb(
  means = sa_means,
  pvals = sa_pvals,
  scdata = data,
  celltype_key = "Minorcelltype",
  cell_type1 = target_cell,
  cell_type2 = ".",
  return_table = T, 
  keep_significant_only = T,
  keep_id_cp_interaction = F
)
write.csv(table_dot_sa_gd, "table_sa_gd.csv")
table_dot_pbs_gd <- plot_cpdb(
  means = pbs_means,
  pvals = pbs_pvals,
  scdata = data,
  celltype_key = "Minorcelltype",
  cell_type1 = target_cell,
  cell_type2 = ".",
  return_table = T
)
write.csv(table_dot_pbs_gd, "table_pbs_gd.csv")

plot_dot_sa_gd <- plot_cpdb(
  means = sa_means,
  pvals = sa_pvals,
  scdata = data,
  celltype_key = "Minorcelltype",
  cell_type1 = target_cell,
  cell_type2 = ".",
  return_table = F, 
  keep_significant_only = T,
  keep_id_cp_interaction = F
)

pdf("CPDB_GDTcell_Dotplot_TwoGroups.pdf", width=14, height=7)
(p_dot_pbs_gd | p_dot_sa_gd) + plot_layout(guides = "collect")
dev.off()




