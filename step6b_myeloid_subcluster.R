#!/usr/bin/env Rscript
# step6b: 髓系区室亚聚类（簇 10 + 12 + 13 + 24）
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(harmony)})
BASE <- "/home/luhf/mpxv"
obj  <- readRDS(file.path(BASE, "results/annotated_final.rds"))

mye <- subset(obj, subset = RNA_snn_res.0.8 %in% c("10","12","13","24"))
cat("髓系细胞数:", ncol(mye), "\n")

mye <- NormalizeData(mye, verbose = FALSE)
mye <- FindVariableFeatures(mye, nfeatures = 2000, verbose = FALSE)
mye <- ScaleData(mye, features = VariableFeatures(mye), verbose = FALSE)
mye <- RunPCA(mye, npcs = 20, verbose = FALSE)
mye <- RunHarmony(mye, group.by.vars = "orig.ident", dims = 1:20, verbose = FALSE)
mye <- RunUMAP(mye, reduction = "harmony", dims = 1:20, verbose = FALSE)
mye <- FindNeighbors(mye, reduction = "harmony", dims = 1:20, verbose = FALSE)
mye <- FindClusters(mye, resolution = 1.0, verbose = FALSE)

p1 <- DimPlot(mye, label = TRUE, pt.size = 0.4) + NoLegend()
p2 <- DimPlot(mye, group.by = "stage", pt.size = 0.4)
p3 <- DimPlot(mye, group.by = "infection", pt.size = 0.4)
ggsave(file.path(BASE, "results/fig_myeloid_UMAP.png"), (p1 + p2 + p3),
       width = 18, height = 6, dpi = 150)

MYE_MARKERS <- c("LYZ","CD14","FCGR3A","LST1","VCAN","S100A8","S100A9",
  "CD68","CD163","MRC1","MSR1","C1QA","C1QB","C1QC","LILRB4",
  "CSF3R","FCGR3B","MPO","S100A12","ELANE",
  "TPSAB1","TPSB2","CPA3","KIT","MS4A2","HDC",
  "CD1C","FCER1A","CLEC10A","CD207","CD1A",
  "CLEC9A","XCR1","CADM1","IL3RA","TCF4","CLEC4C",
  "CCR7","LAMP3","FSCN1","MKI67","TOP2A",
  "CD79A","MS4A1","CD3D","NKG7")
have <- MYE_MARKERS[MYE_MARKERS %in% rownames(mye)]
p_dot <- DotPlot(mye, features = have) +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","blue","red"))
ggsave(file.path(BASE, "results/fig_myeloid_dotplot.png"), p_dot,
       width = 18, height = 8, dpi = 150)
write.csv(p_dot$data, file.path(BASE, "results/fig_myeloid_dotplot_data.csv"),
          row.names = FALSE)

markers <- FindAllMarkers(mye, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, test.use = "wilcox")
write.csv(markers, file.path(BASE, "results/myeloid_cluster_markers.csv"),
          row.names = FALSE)
write.csv(as.data.frame.matrix(table(mye$RNA_snn_res.0.8, mye$seurat_clusters)),
          file.path(BASE, "results/myeloid_old2new_mapping.csv"))
write.csv(as.data.frame.matrix(table(mye$seurat_clusters, mye$infection)),
          file.path(BASE, "results/myeloid_clusters_by_infection.csv"))

saveRDS(mye, file.path(BASE, "results/myeloid_subclustered.rds"))
cat("\n完成: myeloid_subclustered.rds\n")
