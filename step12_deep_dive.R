#!/usr/bin/env Rscript
# ============================================================
# step12: 深度挖掘三件套
#   ① 逐细胞类型 fgsea 通路富集 (感染 vs 旁观) —— 每类细胞的应答故事
#   ② 病毒载量-宿主反应剂量效应 —— k (病毒UMI) vs ISG score
#   ③ 具名招募轴 —— L-R 对四期轨迹 (谁在用哪个分子招谁)
# 用法: micromamba run -p ~/r_cc Rscript step12_deep_dive.R
# 预计: 20-40 分钟
# ============================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(fgsea); library(msigdbr)
})
BASE <- "/home/luhf/mpxv"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=300)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")
COLS <- c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")

# ============ ① fgsea 逐细胞类型 ============
gmt_lines <- readLines("/home/luhf/mpxv/pyscenic/hallmark.gmt")
hallmark <- setNames(lapply(gmt_lines, function(l) setdiff(strsplit(l, "\t")[[1]][-c(1,2)], "")), sapply(strsplit(gmt_lines, "\t"), function(x) x[1]))
cat("Hallmark 通路数:", length(hallmark), "\n")

deg <- read.csv(file.path(BASE, "results/step9_DEG_infected_vs_bystander.csv"),
                stringsAsFactors = FALSE)
res_all <- list()
for (ct in unique(deg$cell_type)) {
  d <- deg %>% filter(cell_type == ct) %>% arrange(desc(avg_log2FC))
  if (nrow(d) < 200) next
  ranks <- setNames(d$avg_log2FC, d$gene)
  set.seed(42)
  fg <- tryCatch(fgsea(pathways = hallmark, stats = ranks,
                       minSize = 10, maxSize = 500, nperm = 1000),
                 error = function(e) NULL)
  if (is.null(fg)) next
  fg$cell_type <- ct
  res_all[[ct]] <- fg %>% select(pathway, NES, pval, padj, cell_type)
}
gsea_df <- do.call(rbind, res_all)
write.csv(gsea_df, file.path(BASE, "results/step12_gsea_by_celltype.csv"),
          row.names = FALSE)

# 显著通路 NES 热图 (选变化最大的30条)
top_pw <- gsea_df %>% group_by(pathway) %>%
  summarise(m = max(abs(NES), na.rm = TRUE), .groups = "drop") %>%
  top_n(30, m) %>% pull(pathway)
hm <- gsea_df %>% filter(pathway %in% top_pw) %>%
  mutate(sig = ifelse(padj < 0.05, "*", ""))
p1 <- ggplot(hm, aes(x = cell_type, y = pathway, fill = NES)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sig), size = 4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       name = "NES", limits = c(-3, 3)) +
  labs(x = "", y = "", title = "Hallmark pathway response to infection (NES, infected vs bystander)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                     axis.text.y = element_text(size = 8))
save_figs(p1, "fig12_1_gsea_heatmap", 12, 11)

# 髓系+KC 的 top 通路条形图(详细版)
focus_ct <- c("Neutrophils","Mac_inflammatory","Mac_M2","Monocytes",
              "KC_Activated_Inflamed","KC_Basal_Activated","Langerhans","CD8_T_effector")
top_tab <- gsea_df %>%
  filter(cell_type %in% focus_ct, padj < 0.05) %>%
  group_by(cell_type) %>% slice_max(abs(NES), n = 6, with_ties = FALSE)
p2 <- ggplot(top_tab, aes(x = reorder(pathway, NES), y = NES, fill = NES > 0)) +
  geom_col() + coord_flip() + facet_wrap(~ cell_type, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("TRUE"="#B2182B","FALSE"="#2166AC"), guide = "none") +
  labs(x = "", y = "NES", title = "Top significant pathways per cell type") +
  theme_bw() + theme(axis.text.y = element_text(size = 7))
save_figs(p2, "fig12_1b_gsea_top_by_type", 15, 9)

# ============ ② 病毒载量-宿主反应剂量效应 ============
obj <- readRDS(file.path(BASE, "results/step9_object_with_ISG.rds"))
md <- obj@meta.data %>% filter(infected_final, k >= 2)
ct_ok <- md %>% count(cell_type_fine) %>% filter(n >= 30) %>% pull(cell_type_fine)
md <- md %>% filter(cell_type_fine %in% ct_ok)
rho <- md %>% group_by(cell_type_fine) %>%
  summarise(rho = round(cor(k, ISG_score1, method = "spearman"), 2),
            n = n(), .groups = "drop")
write.csv(rho, file.path(BASE, "results/step12_viralload_ISG_correlation.csv"),
          row.names = FALSE)
p3 <- ggplot(md, aes(x = k, y = ISG_score1)) +
  geom_point(size = 0.4, alpha = 0.3, color = "grey60") +
  geom_smooth(method = "loess", color = "#D95F02", se = TRUE) +
  facet_wrap(~ cell_type_fine, scales = "free", ncol = 5) +
  geom_text(data = rho, aes(x = Inf, y = Inf, label = paste0("rho=", rho)),
            hjust = 1.1, vjust = 1.5, inherit.aes = FALSE, size = 3) +
  scale_x_log10() +
  labs(x = "Viral UMIs per cell (log10)", y = "ISG module score",
       title = "Viral load - host response coupling (infected cells)") +
  theme_bw() + theme(axis.text = element_text(size = 7))
save_figs(p3, "fig12_2_viralload_ISG_dose", 14, 12)

# ============ ③ 具名招募轴 ============
lr <- read.csv(file.path(BASE, "results/step10_all_LR_pairs.csv"),
               stringsAsFactors = FALSE)
lr$stage <- factor(lr$stage, levels = stages)
AXIS <- c("CXCL8_CXCR2","CXCL1_CXCR2","CXCL2_CXCR2","CCL2_CCR2","CCL5_CCR5",
          "CXCL10_CXCR3","CCL20_CCR6","IL1B_IL1R1","TNF_TNFRSF1A","IL6_IL6R",
          "CSF1_CSF1R","SPP1_CD44","OSM_OSMR","TGFB1_TGFBR1")
lr$pair <- paste(lr$ligand, lr$receptor, sep = "_")
lr$pair_label <- paste0(lr$source, "\u2192", lr$target, "\n", lr$ligand, "-", lr$receptor)
axis_df <- lr %>% filter(pair %in% AXIS) %>%
  group_by(stage, source, target, pair, pathway_name) %>%
  summarise(prob = sum(prob), .groups = "drop")
write.csv(axis_df, file.path(BASE, "results/step12_recruitment_axes.csv"), row.names = FALSE)

# 按 pair 分面, 每条 sender->receiver 一条线
axis_df$combo <- paste0(axis_df$source, "→", axis_df$target, " (", axis_df$pair, ")")
p4 <- ggplot(axis_df, aes(x = stage, y = prob, group = combo, color = combo)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2) +
  facet_wrap(~ pair, scales = "free_y", ncol = 5) +
  labs(x = "", y = "Communication probability", color = "Sender→Receiver") +
  theme_bw() + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
                     axis.text.y = element_text(size = 6))
save_figs(p4, "fig12_3_recruitment_axes", 15, 11)

# 单独大图: KC->髓系 招募轴 (论文候选)
kc_axes <- axis_df %>% filter(grepl("^KC", source) & !grepl("^KC", target))
p5 <- ggplot(kc_axes, aes(x = stage, y = prob, group = combo, color = target)) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  facet_wrap(~ pair, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c(Neutrophils="#D7301F",Monocytes="#2166AC",
                                Mac_M2="#1B9E77",Mac_inflammatory="#E6AB02",
                                `NK_cells`="#7570B3",CD8_T_effector="#66A61E")) +
  labs(x = "", y = "Communication probability", color = "Receiver",
       title = "KC-to-immune recruitment axes across stages") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_figs(p5, "fig12_3b_KC_recruitment_focus", 13, 9)

cat("\n完成: fig12_1/1b/2/3/3b + 三个csv\n")
print(rho)
