#!/usr/bin/env Rscript
# ============================================================
# step5c v2: QC 小提琴图 + 每样本汇总表 (补充材料用)
# ★ 过滤已在 step4 完成 (nFeature>=200 & percent.mt<=25), 本脚本只做展示:
#   (1) fig_QC: 每样本 nCount_RNA / nFeature_RNA / percent.mt 分布 (虚线=过滤阈值)
#   (2) 每样本 QC 指标汇总表
# 用法: ~/r_env/bin/Rscript step5c_qc_violin.R（几分钟）
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
obj  <- readRDS(file.path(RES, "annotated_fine.rds"))
md   <- obj@meta.data
SAMPLE_ORDER <- c("NC_1","NC_2","NC_3","MPXV_2","MPXV_5","MPXV_1","MPXV_6","MPXV_3","MPXV_4")
md$orig.ident <- factor(md$orig.ident, levels = SAMPLE_ORDER)
STAGE_COLS <- c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")

p1 <- ggplot(md, aes(x = orig.ident, y = nCount_RNA, fill = stage)) +
  geom_violin(scale = "width", linewidth = 0.2) + scale_y_log10() +
  scale_fill_manual(values = STAGE_COLS) +
  labs(y = "RNA counts per cell (log10)", x = "") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p2 <- ggplot(md, aes(x = orig.ident, y = nFeature_RNA, fill = stage)) +
  geom_violin(scale = "width", linewidth = 0.2) + scale_y_log10() +
  geom_hline(yintercept = 200, linetype = 2, color = "red") +
  scale_fill_manual(values = STAGE_COLS) +
  labs(y = "Detected genes per cell (log10)", x = "") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
p3 <- ggplot(md, aes(x = orig.ident, y = percent.mt, fill = stage)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_hline(yintercept = 25, linetype = 2, color = "red") +
  scale_fill_manual(values = STAGE_COLS) +
  labs(y = "Mitochondrial fraction (%)", x = "") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

ggsave(file.path(RES, "fig_QC_counts_genes_per_cell.png"),
       p1 / p2 / p3, width = 9, height = 12, dpi = 300)
ggsave(file.path(RES, "fig_QC_counts_genes_per_cell.pdf"),
       p1 / p2 / p3, width = 9, height = 12)

qc_tab <- md %>% group_by(orig.ident, stage) %>%
  summarise(n = n(), median_counts = round(median(nCount_RNA)),
            median_genes = round(median(nFeature_RNA)),
            median_mt = round(median(percent.mt), 2),
            max_mt = round(max(percent.mt), 2), .groups = "drop")
write.csv(qc_tab, file.path(RES, "fig_QC_counts_genes_per_cell_table.csv"),
          row.names = FALSE)
cat("完成: fig_QC (虚线=过滤阈值 200基因/25%MT, 分布为过滤后细胞) + 每样本QC表\n")
