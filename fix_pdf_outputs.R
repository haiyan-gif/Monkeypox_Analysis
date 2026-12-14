#!/usr/bin/env Rscript
# 补全缺失的 PDF 矢量图（读已存对象重绘，不重算）
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2)})
BASE <- "E:/mpxv_windows_input_20261021/results"

# ---- 1. T 区室 UMAP + DotPlot PDF ----
t <- readRDS(file.path(BASE, "T_subclustered.rds"))
T_MARKERS <- c("CD3D","CD3E","TRAC","CD4","IL7R","CCR7","SELL","LEF1",
  "CD8A","CD8B","FOXP3","IL2RA","CTLA4","GZMB","GZMK","PRF1","NKG7","GNLY",
  "PDCD1","HAVCR2","LAG3","TIGIT","TRDC","TRGC1","TRGC2",
  "KLRD1","KLRF1","FCGR3A","MKI67","TOP2A","CD79A","MS4A1")
have <- T_MARKERS[T_MARKERS %in% rownames(t)]
p1 <- DimPlot(t, label = TRUE, pt.size = 0.4) + NoLegend()
p2 <- DotPlot(t, features = have) +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","blue","red"))
ggsave(file.path(BASE, "fig_T_UMAP.pdf"), p1, width = 7, height = 6)
ggsave(file.path(BASE, "fig_T_dotplot.pdf"), p2, width = 16, height = 7)
rm(t); gc()

# ---- 2. 髓系区室 UMAP + DotPlot PDF ----
mye <- readRDS(file.path(BASE, "myeloid_subclustered.rds"))
MYE_MARKERS <- c("LYZ","CD14","FCGR3A","LST1","VCAN","S100A8","S100A9",
  "CD68","CD163","MRC1","MSR1","C1QA","C1QB","C1QC","LILRB4",
  "CSF3R","FCGR3B","MPO","S100A12","ELANE",
  "TPSAB1","TPSB2","CPA3","KIT","MS4A2","HDC",
  "CD1C","FCER1A","CLEC10A","CD207","CD1A",
  "CLEC9A","XCR1","CADM1","IL3RA","TCF4","CLEC4C",
  "CCR7","LAMP3","FSCN1","MKI67","TOP2A",
  "CD79A","MS4A1","CD3D","NKG7")
have2 <- MYE_MARKERS[MYE_MARKERS %in% rownames(mye)]
p3 <- DimPlot(mye, label = TRUE, pt.size = 0.4) + NoLegend()
p4 <- DotPlot(mye, features = have2) +
  RotatedAxis() + scale_color_gradientn(colors = c("lightgrey","blue","red"))
ggsave(file.path(BASE, "fig_myeloid_UMAP.pdf"), p3, width = 7, height = 6)
ggsave(file.path(BASE, "fig_myeloid_dotplot.pdf"), p4, width = 18, height = 8)
rm(mye); gc()

# ---- 3. fig9_2 DEG 计数图 PDF ----
deg <- read.csv(file.path(BASE, "step9_DEG_infected_vs_bystander.csv"))
top_summary <- deg %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cell_type, dir = ifelse(avg_log2FC > 0, "up_in_infected","down_in_infected")) %>%
  summarise(n = n(), .groups = "drop")
p5 <- ggplot(top_summary, aes(x = cell_type, y = n, fill = dir)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = c("down_in_infected"="#2166AC","up_in_infected"="#B2182B")) +
  labs(y = "Significant DEGs (FDR<0.05)", x = "", fill = "") +
  theme_bw() + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(BASE, "fig9_2_DEG_counts.pdf"), p5, width = 8, height = 8)

cat("PDF 补全完成: fig_T_UMAP/dotplot + fig_myeloid_UMAP/dotplot + fig9_2\n")
