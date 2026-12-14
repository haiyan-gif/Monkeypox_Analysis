#!/usr/bin/env Rscript
# ★ 修正: Immune 分组移除 pDC (已剔除为 Excluded_lowconf_pDC)
# ============================================================
# step16e: fig16_1 热图分组版 (KC / Stromal / Immune 三张)
# 输入: figure_tables/fig16_1_regulon_by_celltype_table.csv (v5 主脚本已生成)
# 输出: fig16_1a/b/c_regulon_heatmap_{keratinocytes,stromal,immune}.pdf/png
# 用法: ~/r_env/bin/Rscript /home/luhf/mpxv/scripts/step16e_heatmap_groups.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)

ct_mean <- read.csv(file.path(OUT, "fig16_1_regulon_by_celltype_table.csv"),
                    stringsAsFactors = FALSE)
cat("输入:", nrow(ct_mean), "行, ", length(unique(ct_mean$regulon)), "个regulon\n")

groups <- list(
  Keratinocytes = c("KC_Basal_KRT15", "KC_Basal_KRT17", "KC_Basal_Activated",
                    "KC_Spinous", "KC_Spinous_Activated", "KC_Granular",
                    "KC_Cycling", "KC_Activated_Inflamed", "KC_Inflammatory",
                    "Epithelial_Stem_KRT15", "Appendage_Cycling",
                    "SweatDuct", "SweatGland", "SweatGland_KIT"),
  Stromal = c("Fibroblast", "Endothelium", "Pericyte_SMC", "Melanocyte"),
  Immune = c("B_cells", "CD4_T_naive_TCM", "CD8_T_effector", "Cytotoxic_gdT_NK",
             "gdT_TRDC", "gdT_TRGC2", "T_cycling_CTL", "T_effector",
             "Treg_effector", "Treg_resting", "NK_cells",
             "cDC2_LC_mix", "Langerhans", "MigDC", "Monocytes",
             "Mac_inflammatory", "Mac_M2", "Neutrophils", "Mast_cells")
)

plot_heat <- function(cts, title, fname) {
  sub <- ct_mean %>% filter(cell_type %in% cts)
  if (nrow(sub) == 0) { cat("跳过(无数据):", fname, "\n"); return(invisible(NULL)) }
  hm <- sub %>%
    group_by(regulon) %>%
    mutate(z = as.numeric(scale(m))) %>%
    ungroup()
  ## 行序: 按组内跨类型方差降序
  reg_order <- sub %>%
    group_by(regulon) %>%
    summarise(v = var(m), .groups = "drop") %>%
    arrange(desc(v)) %>%
    pull(regulon)
  hm$regulon   <- factor(hm$regulon, levels = rev(reg_order))
  hm$cell_type <- factor(hm$cell_type, levels = cts)
  n_reg <- length(reg_order)
  h <- max(3.5, 0.28 * n_reg + 1.5)
  w <- max(5, 0.55 * length(cts) + 2.5)
  p <- ggplot(hm, aes(x = cell_type, y = regulon, fill = z)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         name = "row z-score") +
    labs(x = "", y = "", title = title,
         caption = "Row-wise z-score of mean regulon AUC within each panel.") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 9),
          axis.text.y = element_text(size = 8),
          plot.title = element_text(size = 12, face = "bold"))
  ggsave(file.path(RES, paste0(fname, ".png")), p, width = w, height = h, dpi = 200)
  ggsave(file.path(RES, paste0(fname, ".pdf")), p, width = w, height = h)
  write.csv(hm %>% select(regulon, cell_type, m, z) %>% arrange(regulon, cell_type),
            file.path(OUT, paste0(fname, "_table.csv")), row.names = FALSE)
  cat("完成:", fname, " regulons:", n_reg, " size:", w, "x", h, "\n")
}

plot_heat(groups$Keratinocytes,
          "Regulon activity across keratinocytes & appendage epithelium",
          "fig16_1a_regulon_heatmap_keratinocytes")
plot_heat(groups$Stromal,
          "Regulon activity across stromal cells",
          "fig16_1b_regulon_heatmap_stromal")
plot_heat(groups$Immune,
          "Regulon activity across immune cells: T/NK/B + myeloid",
          "fig16_1c_regulon_heatmap_immune")
cat("\n全部完成: fig16_1a/b/c 热图\n")
