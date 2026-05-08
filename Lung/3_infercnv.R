rm(list = ls())
setwd("/home/wangweiqi/Project/Lung/Lung/2_Infercnv")
library(Seurat)
library(dplyr)
library(ggplot2)
library(qs)
data = qread("../1_Preprocess/data_filt_regress.qs")

annotations = data.frame(id = colnames(data),
                         cy = data)

infercnv_obj = CreateInfercnvObject(raw_counts_matrix= data@assays$RNA$counts,
                                    annotations_file= ,
                                    delim="\t",
                                    gene_order_file="gene_ordering_file.txt",
                                    ref_group_names=c("normal"))