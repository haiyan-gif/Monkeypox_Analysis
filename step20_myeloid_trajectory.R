#!/usr/bin/env Rscript
# ============================================================
# step20: 髓系细胞拟时轨迹 (Monocle3)
# 主线: Monocytes -> Mac_inflammatory / Mac_M2; 中性粒/DC 自然成分支
# 回答: 单核-巨噬分化过程中的病毒载量分布与 ISG 激活梯度
# 设计: 每类型降采样 <=2000; 根=Monocytes; 人基因用 DecontRNA(若有)否则 RNA
# 环境: micromamba run -p ~/r_cc Rscript step20_myeloid_trajectory.R
# 预计: 20-40 分钟
# ============================================================
suppressPackageStartupMessages({
  library(monocle3); library(Seurat); library(dplyr); library(ggplot2)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Normal","Vesicle","Pustule","Crust")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")

## 髓系细胞类型 (Mast_cells 与单核-巨噬不同源, 默认排除, 可自行加回)
MYE_TYPES <- c("Monocytes","Mac_inflammatory","Mac_M2","Neutrophils",
               "cDC2_LC_mix","Langerhans","MigDC")
## ★ 修正: pDC 已剔除 (Excluded_lowconf_pDC, 低置信注释), 不参与髓系轨迹

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
## 旧版对象 graph 矩阵缺行名, SeuratObject 5.x subset 时报错, 先清除
obj@graphs$RNA_nn <- NULL
obj@graphs$RNA_snn <- NULL
obj <- subset(obj, subset = use_in_analysis & cell_type_fine %in% MYE_TYPES)
obj$stage <- factor(as.character(obj$stage), levels = stages)
cat("髓系细胞总数:", ncol(obj), "\n")

## 降采样: 每类型每期 <=2000
set.seed(42)
md <- obj@meta.data
md$cell_id <- rownames(md)   ## dplyr 管道会丢行名, 显式保存细胞 ID
keep <- md %>% group_by(cell_type_fine, stage) %>%
  slice_sample(n = 2000) %>% ungroup() %>% pull(cell_id)
obj <- subset(obj, cells = keep)
cat("降采样后:", ncol(obj), "\n")

## ISG module score (RNA assay)
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)
obj <- AddModuleScore(obj, features = list(intersect(ISG, rownames(obj))),
                      name = "ISGscore", assay = "RNA")

## ---- 构建 cds ----
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
fd <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
cd <- obj@meta.data[, c("stage","cell_type_fine","infected_final","k","ISGscore1")]
cd$log_k <- log10(cd$k + 1)
cds <- new_cell_data_set(counts, cell_metadata = cd, gene_metadata = fd)

## ---- 预处理 + 轨迹 ----
set.seed(42)
cds <- preprocess_cds(cds, num_dim = 50)
cds <- reduce_dimension(cds, reduction_method = "UMAP")
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds, use_partition = TRUE)
## 根细胞: Monocytes (取前100个作为根集合, Monocle3 自动确定主根节点)
pr_cells <- colnames(cds)[colData(cds)$cell_type_fine == "Monocytes"]
cds <- order_cells(cds, reduction_method = "UMAP",
                   root_cells = pr_cells[1:min(100, length(pr_cells))])
colData(cds)$pseudotime <- pseudotime(cds)

saveRDS(cds, file.path(RES, "step20_myeloid_cds.rds"))

## ---- fig20_1: 轨迹 UMAP (细胞类型 + 拟时) ----
p1 <- plot_cells(cds, color_cells_by = "cell_type_fine", show_trajectory_graph = TRUE,
                 label_cell_groups = TRUE, cell_size = 0.6, label_groups_by_cluster = FALSE) +
  ggtitle("Myeloid differentiation trajectory (Monocle3)") + theme_bw()
p2 <- plot_cells(cds, color_cells_by = "pseudotime", show_trajectory_graph = TRUE,
                 cell_size = 0.6) + ggtitle("Pseudotime") + theme_bw()
save_figs(p1 + p2, "fig20_1_myeloid_trajectory", 13, 6)

## ---- fig20_2: 轨迹上色 stage / 感染 / 病毒载量 / ISG ----
p3 <- plot_cells(cds, color_cells_by = "stage", show_trajectory_graph = TRUE, cell_size = 0.6) + theme_bw()
p4 <- plot_cells(cds, color_cells_by = "infected_final", show_trajectory_graph = TRUE, cell_size = 0.6) + theme_bw()
p5 <- plot_cells(cds, color_cells_by = "log_k", show_trajectory_graph = TRUE, cell_size = 0.6) +
  scale_color_viridis_c(name = "log10(viral UMI+1)") + theme_bw()
p6 <- plot_cells(cds, color_cells_by = "ISGscore1", show_trajectory_graph = TRUE, cell_size = 0.6) +
  scale_color_gradientn(colors = c("#2166AC","white","#B2182B"), name = "ISG score") + theme_bw()
save_figs((p3 + p4) / (p5 + p6), "fig20_2_trajectory_multicolor", 13, 12)

## ---- fig20_3: pseudotime x 细胞类型 x 分期 箱线图 ----
pt_df <- as.data.frame(colData(cds)) %>%
  mutate(cell_type_fine = factor(as.character(cell_type_fine), levels = MYE_TYPES))
p7 <- ggplot(pt_df, aes(x = stage, y = pseudotime, fill = stage)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  facet_wrap(~ cell_type_fine, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "Monocle3 pseudotime", title = "Myeloid differentiation pseudotime across lesion stages") +
  theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save_figs(p7, "fig20_3_pseudotime_by_stage", 12, 7)
write.csv(pt_df %>% group_by(cell_type_fine, stage) %>%
            summarise(pt_mean=round(mean(pseudotime),2), pt_median=round(median(pseudotime),2),
                      n=n(), .groups="drop"),
          file.path(OUT, "fig20_3_pseudotime_by_stage_table.csv"), row.names=FALSE)

## ---- fig20_4: 感染髓系细胞的 pseudotime ~ 病毒载量 ~ ISG 梯度 ----
inf_df <- pt_df %>% filter(infected_final & k >= 2)
p8 <- ggplot(inf_df, aes(x = log_k, y = ISGscore1, color = pseudotime)) +
  geom_point(size = 0.6, alpha = 0.6) +
  facet_wrap(~ cell_type_fine, ncol = 4, scales = "free_y") +
  scale_color_viridis_c(name = "Pseudotime") +
  geom_smooth(method = "loess", color = "grey30", se = FALSE, linewidth = 0.6, inherit.aes = FALSE,
              aes(x = log_k, y = ISGscore1)) +
  labs(x = "log10(viral UMI + 1)", y = "ISG module score",
       title = "Viral load - ISG gradient along myeloid pseudotime (infected cells)") +
  theme_bw() + theme(axis.text = element_text(size = 7))
save_figs(p8, "fig20_4_viralload_ISG_pseudotime_gradient", 13, 9)

## 汇总: 各类型感染细胞的 Spearman (k x pseudotime), (k x ISG), (pseudotime x ISG)
grad <- inf_df %>% group_by(cell_type_fine) %>%
  summarise(rho_k_pt    = round(cor(log_k, pseudotime, method="spearman"), 2),
            rho_k_ISG   = round(cor(log_k, ISGscore1, method="spearman"), 2),
            rho_pt_ISG  = round(cor(pseudotime, ISGscore1, method="spearman"), 2),
            n_inf = n(), .groups = "drop")
write.csv(grad, file.path(RES, "step20_myeloid_gradient_summary.csv"), row.names=FALSE)
print(grad)

cat("\n完成: fig20_1~4 + step20_myeloid_cds.rds + 两个表\n")
cat("判读: 若 rho_pt_ISG 在 Mac 亚型显著为正 -> ISG 沿分化梯度递增;\n")
cat("      若 rho_k_pt 为负且 rho_k_ISG 在 Neutrophils 异常 -> 病毒载量与分化解耦.\n")
