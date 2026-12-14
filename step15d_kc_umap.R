#!/usr/bin/env Rscript
# step15d: KC 亚型注释 UMAP + 细胞数表
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
kc <- readRDS(file.path(RES, "KC_pseudotime.rds"))
kc$cell_type_fine <- factor(as.character(kc$cell_type_fine),
  levels = c("KC_Basal_KRT15","KC_Cycling","KC_Spinous","KC_Granular",
             "KC_Basal_Activated","KC_Spinous_Activated","KC_Activated_Inflamed",
             "KC_Basal_KRT17","KC_Inflammatory"))
p <- DimPlot(kc, group.by = "cell_type_fine", label = TRUE, repel = TRUE,
             pt.size = 0.15, label.size = 3.5) +
  scale_color_manual(values = c(KC_Basal_KRT15="#1B5E20", KC_Cycling="#2196F3",
    KC_Spinous="#FF9800", KC_Granular="#9C27B0", KC_Basal_Activated="#8BC34A",
    KC_Spinous_Activated="#FF5722", KC_Activated_Inflamed="#D95F02",
    KC_Basal_KRT17="#66A61E", KC_Inflammatory="#FFC107")) +
  ggtitle("Keratinocyte subtypes (n = 59,915)") +
  theme(legend.position = "right")
ggsave(file.path(RES, "fig15_0_KC_subtype_UMAP.png"), p, width = 11, height = 8, dpi = 200)
ggsave(file.path(RES, "fig15_0_KC_subtype_UMAP.pdf"), p, width = 11, height = 8)
write.csv(as.data.frame(table(kc$cell_type_fine)),
          file.path(RES, "figure_tables/fig15_0_KC_subtype_counts_table.csv"),
          row.names = FALSE)
cat("done\n")
