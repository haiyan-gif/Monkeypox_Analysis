#!/usr/bin/env Rscript
# ============================================================
# step10c_m1m2 (从 step10c 拆出): 巨噬细胞 M1/M2 module score
# 需要 Seurat 环境 (annotated_fine.rds); Linux r_env 或 Windows 主R 均可
# 用法: ~/r_env/bin/Rscript step10c_m1m2.R
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(patchwork)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Normal","Vesicle","Pustule","Crust")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
obj <- readRDS(file.path(RES, "annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis & cell_type_fine %in% c("Mac_inflammatory","Mac_M2","Monocytes"))
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)
M1 <- c("IL1B","TNF","CXCL9","CXCL10","CXCL11","CD80","CD86","IL6","IL23A","NOS2","SOD2","GBP1","GBP4","STAT1","IRF1","TLR4","CD40","NFKB1","RELA","PTGS2")
M2 <- c("CD163","MRC1","MS4A4A","FOLR2","MERTK","C1QA","C1QB","C1QC","IL10","TGFB1","ARG1","MMP9","VEGFA","PDGFB","CD206","STAB1","LYVE1","MARCO","IL4R","TGFB3")
m1 <- intersect(M1, rownames(obj)); m2 <- intersect(M2, rownames(obj))
cat("M1 基因命中:", length(m1), " M2 基因命中:", length(m2), "\n")
obj <- AddModuleScore(obj, features = list(m1), name = "M1score", assay = "RNA")
obj <- AddModuleScore(obj, features = list(m2), name = "M2score", assay = "RNA")
md <- obj@meta.data
p2 <- ggplot(md, aes(x = cell_type_fine, y = M1score1, fill = stage)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "M1 module score", fill = "Stage", title = "M1 polarization score across macrophage states") +
  theme_bw() +
  ggplot(md, aes(x = cell_type_fine, y = M2score1, fill = stage)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "M2 module score", fill = "Stage", title = "M2 polarization score across macrophage states") +
  theme_bw() +
  plot_layout(ncol = 2)
save_figs(p2, "fig10c_2_M1_M2_macrophage_score", 12, 6)
write.csv(md %>% group_by(cell_type_fine, stage) %>%
            summarise(M1_mean=round(mean(M1score1),3), M2_mean=round(mean(M2score1),3),
                      M1_M2_ratio=round(mean(M1score1)/(mean(M2score1)+1e-6),3), n=n(), .groups="drop"),
          file.path(OUT, "fig10c_2_M1M2_score_table.csv"), row.names=FALSE)
cat("完成: fig10c_2_M1_M2_macrophage_score\n")
