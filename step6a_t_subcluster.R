#!/usr/bin/env Rscript
# step6a: T/NK 区室亚聚类（簇 6 + 21）
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(harmony)})
BASE <- "/home/luhf/mpxv"
obj  <- readRDS(file.path(BASE, "results/annotated_final.rds"))

t <- subset(obj, subset = RNA_snn_res.0.8 %in% c("6","21"))
cat("T/NK 细胞数:", ncol(t), "\n")

t <- NormalizeData(t, verbose = FALSE)
t <- FindVariableFeatures(t, nfeatures = 2000, verbose = FALSE)
t <- ScaleData(t, features = VariableFeatures(t), verbose = FALSE)
t <- RunPCA(t, npcs = 20, verbose = FALSE)
t <- RunHarmony(t, group.by.vars = "orig.ident", dims = 1:20, verbose = FALSE)
t <- RunUMAP(t, reduction = "harmony", dims = 1:20, verbose = FALSE)
t <- FindNeighbors(t, reduction = "harmony", dims = 1:20, verbose = FALSE)
t <- FindClusters(t, resolution = 0.6, verbose = FALSE)

p1 <- DimPlot(t, label = TRUE, pt.size = 0.4) + NoLegend()
p2 <- DimPlot(t, group.by = "stage", pt.size = 0.4)
p3 <- DimPlot(t, group.by = "infection", pt.size = 0.4)
ggsave(file.path(BASE, "results/fig_T_UMAP.png"), (p1 + p2 + p3),
       width = 18, height = 6, dpi = 150)

T_MARKERS <- c("CD3D","CD3E","TRAC","CD4","IL7R","CCR7","SELL","LEF1",
  "CD8A","CD8B","FOXP3","IL2RA","CTLA4","GZMB","GZMK","PRF1","NKG7","GNLY",
  "PDCD1","HAVCR2","LAG3","TIGIT","TRDC","TRGC1","TRGC2",
  "KLRD1","KLRF1","FCGR3A","MKI67","TOP2A","CD79A","MS4A1")
have <- T_MARKERS[T_MARKERS %in% rownames(t)]
p_dot <- DotPlot(t, features = have) +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","blue","red"))
ggsave(file.path(BASE, "results/fig_T_dotplot.png"), p_dot,
       width = 16, height = 7, dpi = 150)
write.csv(p_dot$data, file.path(BASE, "results/fig_T_dotplot_data.csv"),
          row.names = FALSE)

markers <- FindAllMarkers(t, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, test.use = "wilcox")
write.csv(markers, file.path(BASE, "results/T_cluster_markers.csv"),
          row.names = FALSE)
write.csv(as.data.frame.matrix(table(t$seurat_clusters, t$infection)),
          file.path(BASE, "results/T_clusters_by_infection.csv"))

saveRDS(t, file.path(BASE, "results/T_subclustered.rds"))
cat("\n完成: T_subclustered.rds\n")
