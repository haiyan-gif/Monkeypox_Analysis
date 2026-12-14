#!/usr/bin/env Rscript
# ============================================================
# step5: 细胞注释（8.8万细胞）
# 流程: Harmony批次校正 -> 聚类 -> marker表 + 经典皮肤marker可视化
# 输出: UMAP/DotPlot/热图 各出 PNG+PDF，DotPlot底层数据表CSV
# 用法: screen挂后台 ~/r_env/bin/Rscript step5_annotation.R
# 预计: 2-4小时（FindAllMarkers是瓶颈）
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(harmony)
})

BASE <- "/home/luhf/mpxv"
obj  <- readRDS(file.path(BASE, "results/merged_all_9samples.rds"))
DefaultAssay(obj) <- "RNA"

cat("细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")

# ---------- 1. 标准聚类 ----------
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = 3000)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", dims = 1:30)
obj <- RunUMAP(obj,  dims = 1:30, reduction = "harmony")
obj <- FindNeighbors(obj, dims = 1:30, reduction = "harmony")
obj <- FindClusters(obj, resolution = 0.8)
obj <- FindClusters(obj, resolution = 0.4)

save_figs <- function(plot, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), plot,
         width = w, height = h, dpi = 150)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), plot,
         width = w, height = h)
}

p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident", pt.size = 0.1)
p2 <- DimPlot(obj, reduction = "umap", group.by = "RNA_snn_res.0.8",
              label = TRUE, pt.size = 0.1) + NoLegend()
p3 <- DimPlot(obj, reduction = "umap", group.by = "stage", pt.size = 0.1)
save_figs(p1 + p2 + p3, "fig_UMAP_overview", 18, 6)
cat("UMAP 已存 (PNG+PDF)\n")

# ---------- 2. FindAllMarkers ----------
Idents(obj) <- "RNA_snn_res.0.8"
markers <- FindAllMarkers(obj, only.pos = TRUE,
                          min.pct = 0.25, logfc.threshold = 0.25,
                          test.use = "wilcox")
write.csv(markers, file.path(BASE, "results/all_cluster_markers.csv"),
          row.names = FALSE)
cat("marker 表已存:", nrow(markers), "行\n")

# ---------- 3. 经典marker DotPlot + 底层数据表 ----------
CANONICAL <- c(
  "KRT1","KRT5","KRT10","KRT14","KRT15","KRT16","KRT17","DSC1","LOR",
  "COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","FAP",
  "PECAM1","VWF","CDH5","KDR","ECSCR",
  "RGS5","ACTA2","MCAM","CSPG4",
  "CD3D","CD3E","TRAC","CD8A","CD4","NKG7","GNLY","KLRD1",
  "CD79A","MS4A1","CD19","MZB1","JCHAIN","XBP1",
  "LYZ","S100A8","S100A9","FCGR3A","LST1","VCAN",
  "CD68","CD163","MRC1","MSR1","C1QA","C1QB","C1QC",
  "CD1C","FCER1A","CLEC10A","CLEC9A","XCR1","CADM1",
  "IL3RA","CLEC4C","TCF4","IRF7",
  "CCR7","LAMP3","FSCN1","CD207","CD1A",
  "LILRB4","S100A12","CSF3R","FCGR3B",
  "TPSAB1","TPSB2","CPA3","MS4A2","KIT",
  "KRT19","KRT7","KRT8","KRT18","SCN9A","S100B","PLP1",
  "MKI67","TOP2A","STMN1"
)

have <- CANONICAL[CANONICAL %in% rownames(obj)]
missing <- setdiff(CANONICAL, have)
if (length(missing)) cat("矩阵中缺失的marker:", paste(missing, collapse = ", "), "\n")

p_dot <- DotPlot(obj, features = have) +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","red"))
save_figs(p_dot, "fig_marker_dotplot", 20, 8)

# ★ DotPlot 底层数据表（与图严格对应：pct.exp=表达百分比, avg.exp=平均表达）
dot_data <- p_dot$data
write.csv(dot_data, file.path(BASE, "results/fig_marker_dotplot_data.csv"),
          row.names = FALSE)
cat("DotPlot 数据表已存:", nrow(dot_data), "行\n")

top5 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5)
sel  <- unique(top5$gene[top5$gene %in% rownames(obj)])
p_hm <- DoHeatmap(obj, features = sel, size = 3) + NoLegend()
save_figs(p_hm, "fig_marker_heatmap", 14, 10)

saveRDS(obj, file.path(BASE, "results/annotated_clusters.rds"))
cat("\n完成:\n")
cat("  fig_UMAP_overview.png/.pdf\n")
cat("  fig_marker_dotplot.png/.pdf + fig_marker_dotplot_data.csv  <- 发我核定\n")
cat("  fig_marker_heatmap.png/.pdf\n")
cat("  all_cluster_markers.csv\n")
cat("  annotated_clusters.rds\n")
