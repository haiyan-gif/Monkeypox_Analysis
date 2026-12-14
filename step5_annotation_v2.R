#!/usr/bin/env Rscript
# ============================================================
# step5 v2: 细胞注释（合并版：我们的流程 + Gemini版的合理改进）
# 改进: percent.mt回归 / marker下采样加速 / cluster均值热图 / 感染状态UMAP / 黑素marker
# 修正: 用RNA assay聚类(DecontRNA仅5个样本有) / infection列名 / pheatmap存图方式
# 输出: 全部图 PNG+PDF + DotPlot数据表 + marker表
# 用法: screen挂后台 ~/r_env/bin/Rscript step5_annotation_v2.R
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(harmony)
  library(pheatmap)
})

BASE <- "/home/luhf/mpxv"
obj  <- readRDS(file.path(BASE, "results/merged_all_9samples.rds"))
DefaultAssay(obj) <- "RNA"

# 补算线粒体百分比（Gemini版用了它但对象里没有，会报错）
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

cat("细胞数:", ncol(obj), " | 基因数:", nrow(obj), "\n")

save_figs <- function(plot, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), plot,
         width = w, height = h, dpi = 300)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), plot,
         width = w, height = h)
}

# ---------- 1. 预处理 + Harmony ----------
obj <- NormalizeData(obj, verbose = FALSE)
obj <- JoinLayers(obj)  # v5合并对象必须join layers
obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
# 病毒基因剔出HVG（仅1个，对PCA影响微乎其微，剔了更干净）
VariableFeatures(obj) <- setdiff(VariableFeatures(obj), grep("^MPXV", VariableFeatures(obj), value = TRUE))
obj <- ScaleData(obj, features = VariableFeatures(obj),
                 vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", dims = 1:30, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, reduction = "harmony", verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, reduction = "harmony", verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.4, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.8, verbose = FALSE)
cat("聚类完成\n")

# ---------- 2. UMAP 全景（含感染状态）----------
p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident", pt.size = 0.1) + ggtitle("Sample")
p2 <- DimPlot(obj, reduction = "umap", group.by = "stage", pt.size = 0.1) + ggtitle("Stage")
p3 <- DimPlot(obj, reduction = "umap", group.by = "RNA_snn_res.0.4",
              label = TRUE, pt.size = 0.1) + NoLegend() + ggtitle("Res 0.4")
p4 <- DimPlot(obj, reduction = "umap", group.by = "RNA_snn_res.0.8",
              label = TRUE, pt.size = 0.1) + NoLegend() + ggtitle("Res 0.8")

# ★ 列名修正: step4 的标签列叫 infection（不是 viral_status）
lev <- c("confident","rescued","ambient_like","negative")
cols <- c("confident"="#D95F02","rescued"="#7570B3","ambient_like"="#E7298A","negative"="#66A61E")
obj$infection <- factor(obj$infection, levels = lev)
p5 <- DimPlot(obj, reduction = "umap", group.by = "infection", pt.size = 0.1,
              cols = cols) + ggtitle("Infection Status")

save_figs((p1 + p2 + p5) / (p3 + p4), "fig_UMAP_overview", 18, 12)
cat("UMAP 全景已存 (含感染状态)\n")

# ---------- 3. FindAllMarkers（下采样加速，每簇上限1000细胞）----------
Idents(obj) <- "RNA_snn_res.0.8"
set.seed(42)
cells_keep <- unlist(lapply(split(colnames(obj), Idents(obj)),
                            function(x) if (length(x) > 1000) sample(x, 1000) else x))
obj_sub <- subset(obj, cells = cells_keep)
markers <- FindAllMarkers(obj_sub, only.pos = TRUE,
                          min.pct = 0.25, logfc.threshold = 0.25,
                          test.use = "wilcox", verbose = FALSE)
write.csv(markers, file.path(BASE, "results/all_cluster_markers.csv"),
          row.names = FALSE)
cat("marker 表已存:", nrow(markers), "行\n")
rm(obj_sub); gc()

# ---------- 4. DotPlot + 数据表（+黑素细胞marker）----------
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
  "KRT19","KRT7","KRT8","KRT18",
  "PMEL","TYR","MLANA",
  "SCN9A","S100B","PLP1",
  "MKI67","TOP2A","STMN1"
)
have <- CANONICAL[CANONICAL %in% rownames(obj)]
missing <- setdiff(CANONICAL, have)
if (length(missing)) cat("缺失 marker:", paste(missing, collapse = ", "), "\n")

p_dot <- DotPlot(obj, features = have, group.by = "RNA_snn_res.0.8") +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","blue","red")) +
  theme(axis.text.x = element_text(size = 8))
save_figs(p_dot, "fig_marker_dotplot", 22, 9)
write.csv(p_dot$data, file.path(BASE, "results/fig_marker_dotplot_data.csv"),
          row.names = FALSE)
cat("DotPlot + 数据表已存\n")

# ---------- 5. Cluster 均值热图（pheatmap，用filename参数存图）----------
top5 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5)
sel  <- unique(top5$gene[top5$gene %in% rownames(obj)])
avg  <- AverageExpression(obj, features = sel, group.by = "RNA_snn_res.0.8")$RNA
avg  <- t(scale(t(avg)))
pheatmap(avg, cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, show_colnames = TRUE,
         main = "Top Marker Average Expression (Z-score)",
         filename = file.path(BASE, "results/fig_marker_heatmap.pdf"),
         width = 12, height = 10)
pheatmap(avg, cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, show_colnames = TRUE,
         main = "Top Marker Average Expression (Z-score)",
         filename = file.path(BASE, "results/fig_marker_heatmap.png"),
         width = 12, height = 10)
cat("热图已存\n")

saveRDS(obj, file.path(BASE, "results/annotated_clusters.rds"))
cat("\n全部完成。发我核定的三样:\n")
cat("  fig_marker_dotplot.pdf + fig_marker_dotplot_data.csv + all_cluster_markers.csv\n")
