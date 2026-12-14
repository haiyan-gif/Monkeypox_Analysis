#!/usr/bin/env Rscript
# ============================================================
# step19b: fig19_1 的统计检验补丁 —— Bystander vs Normal 的 ISG score Wilcoxon 检验
# 输出: step19b_ISG_bystander_vs_normal_wilcox.csv (含 p / BH-p / delta)
#       fig19_1b_bystander_vs_normal_ISG_sig.pdf/png (带显著性星号)
# 环境: ~/r_env/bin/Rscript step19b_ISG_stats.R (~10分钟)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
## 旧版对象 graph 矩阵缺行名, SeuratObject 5.x subset 时报错, 先清除
obj@graphs$RNA_nn <- NULL
obj@graphs$RNA_snn <- NULL
obj <- subset(obj, subset = use_in_analysis)
obj$stage <- factor(as.character(obj$stage), levels=c("Normal","Vesicle","Pustule","Crust"))
DefaultAssay(obj) <- "RNA"

obj$group_byst <- ifelse(obj$stage == "Normal", "Normal",
                  ifelse(!obj$infected_final, "Bystander", NA_character_))
obj <- subset(obj, cells = colnames(obj)[!is.na(obj$group_byst)])
obj$group_byst <- factor(obj$group_byst, levels=c("Normal","Bystander"))

obj <- NormalizeData(obj, verbose = FALSE)
obj <- AddModuleScore(obj, features = list(intersect(ISG, rownames(obj))),
                      name = "ISG_by", assay = "RNA")
md <- obj@meta.data %>% filter(!is.na(ISG_by1))

## ---- 每细胞类型: Wilcoxon (Bystander vs Normal) + BH ----
stats <- md %>%
  group_by(cell_type_fine) %>%
  filter(n() >= 30, sum(group_byst=="Bystander") >= 30, sum(group_byst=="Normal") >= 10) %>%
  summarise(
    n_normal    = sum(group_byst == "Normal"),
    n_bystander = sum(group_byst == "Bystander"),
    mean_normal    = round(mean(ISG_by1[group_byst=="Normal"]), 3),
    mean_bystander = round(mean(ISG_by1[group_byst=="Bystander"]), 3),
    delta = round(mean(ISG_by1[group_byst=="Bystander"]) - mean(ISG_by1[group_byst=="Normal"]), 3),
    p_value = tryCatch(wilcox.test(ISG_by1[group_byst=="Bystander"],
                                   ISG_by1[group_byst=="Normal"])$p.value,
                       error = function(e) NA),
    .groups = "drop") %>%
  mutate(p_adj = p.adjust(p_value, "BH"),
         sig = cut(p_adj, c(-1, 1e-4, 1e-3, 1e-2, 5e-2, 1),
                   labels = c("****","***","**","*","ns")),
         log10p = -log10(p_adj))
write.csv(stats, file.path(RES, "step19b_ISG_bystander_vs_normal_wilcox.csv"),
          row.names = FALSE)
cat("检验完成:", nrow(stats), "个细胞类型; 显著(FDR<0.05):", sum(stats$p_adj<0.05, na.rm=TRUE), "\n")
print(stats %>% arrange(desc(delta)) %>% select(cell_type_fine, delta, p_adj, sig))

## ---- 更新版 fig19_1b: 箱线图 + 显著性标注 (手动星号, 不依赖 ggpubr) ----
## 只保留进入检验的类型, 未通过过滤的(低质量簇/小n类型)不画, 避免 factor 产生 NA 行
md <- md %>% filter(cell_type_fine %in% stats$cell_type_fine)
md$cell_type_fine <- factor(md$cell_type_fine,
                            levels = stats %>% arrange(delta) %>% pull(cell_type_fine))
ymax <- md %>% group_by(cell_type_fine, group_byst) %>%
  summarise(y = quantile(ISG_by1, 0.995, na.rm = TRUE), .groups = "drop")
ylab_pos <- ymax %>% group_by(cell_type_fine) %>% summarise(ypos = max(y), .groups = "drop")

p <- ggplot(md, aes(x = cell_type_fine, y = ISG_by1, fill = group_byst)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(values = c(Normal="#66A61E", Bystander="#7570B3")) +
  geom_text(data = ylab_pos %>% left_join(stats, by = "cell_type_fine"),
            aes(x = cell_type_fine, y = ypos + 0.06, label = sig),
            inherit.aes = FALSE, size = 3.2, color = "#B2182B") +
  labs(x = "", y = "ISG module score", fill = "",
       title = "Bystander cells in lesions vs matched cells in normal skin",
       subtitle = "Bystander = MPXV lesion cells not classified as infected; Wilcoxon, BH-adjusted; stars on the right") +
  theme_bw() + theme(axis.text.y = element_text(size = 7), legend.position = "top")
ggsave(file.path(RES, "fig19_1b_bystander_vs_normal_ISG_sig.png"), p, width = 9.5, height = 11, dpi = 200)
ggsave(file.path(RES, "fig19_1b_bystander_vs_normal_ISG_sig.pdf"), p, width = 9.5, height = 11)
cat("\n完成: fig19_1b + step19b_ISG_bystander_vs_normal_wilcox.csv\n")
