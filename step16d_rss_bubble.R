#!/usr/bin/env Rscript
# ★ 修正: Immune 分组移除 pDC (已剔除为 Excluded_lowconf_pDC)
# ============================================================
# step16d: fig16_2 RSS 气泡图分组版 (替代大 facet 条形图, 便于排版)
# 输入: step16_rss_by_celltype.csv (v5 主脚本已生成, 本脚本不重算 RSS)
# 输出: fig16_2a_rss_bubble_keratinocytes.pdf / fig16_2b_stromal.pdf / fig16_2c_immune.pdf
# 用法: ~/r_env/bin/Rscript /home/luhf/mpxv/scripts/step16d_rss_bubble.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)

rss <- read.csv(file.path(RES, "step16_rss_by_celltype.csv"),
                stringsAsFactors = FALSE) %>%
  filter(!is.na(rss))

## 三组细胞归类 (与皮肤单细胞图谱上皮/基质/免疫三分一致)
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
stopifnot(all(unlist(groups) %in% rss$cell_type))

TOPN <- 5   # 每个细胞类型展示的 regulon 数

plot_bubble <- function(cts, title, fname, w, h) {
  sub <- rss %>% filter(cell_type %in% cts)
  top <- sub %>%
    group_by(cell_type) %>%
    slice_max(order_by = rss, n = TOPN) %>%
    ungroup()
  reg_order <- top %>%
    group_by(regulon) %>%
    summarise(m = max(rss), .groups = "drop") %>%
    arrange(m) %>%
    pull(regulon)
  top$regulon   <- factor(top$regulon, levels = reg_order)
  top$cell_type <- factor(top$cell_type, levels = cts)
  lo  <- min(top$rss, na.rm = TRUE)   # 色阶下限=该组最小值, 上限=1
  mid <- lo + (1 - lo) / 2
  p <- ggplot(top, aes(x = cell_type, y = regulon, size = rss, color = rss)) +
    geom_point() +
    scale_size_continuous(range = c(2.5, 7), name = "RSS") +
    scale_color_gradient2(low = "#2166AC", mid = "#F4A582", high = "#B2182B",
                          midpoint = mid, limits = c(lo, 1),
                          oob = scales::squish, name = "RSS") +
    labs(x = "", y = "", title = title,
         caption = paste0("Color scale is adaptive per panel (", sprintf("%.3f", lo), "-1.000); ",
                          "bubble size and color both encode RSS.")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 9),
          axis.text.y = element_text(size = 9),
          panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
          plot.title = element_text(size = 12, face = "bold"))
  ggsave(file.path(RES, paste0(fname, ".png")), p, width = w, height = h, dpi = 200)
  ggsave(file.path(RES, paste0(fname, ".pdf")), p, width = w, height = h)
  write.csv(top %>% select(regulon, cell_type, rss) %>% arrange(cell_type, desc(rss)),
            file.path(OUT, paste0(fname, "_table.csv")), row.names = FALSE)
  cat("完成:", fname, " regulons:", length(reg_order), "\n")
}

plot_bubble(groups$Keratinocytes,
            paste0("Regulon specificity across keratinocytes & appendage epithelium (top ", TOPN, " per type)"),
            "fig16_2a_rss_bubble_keratinocytes", 9, 6.5)
plot_bubble(groups$Stromal,
            paste0("Regulon specificity across stromal cells (top ", TOPN, " per type)"),
            "fig16_2b_rss_bubble_stromal", 6.5, 5)
plot_bubble(groups$Immune,
            paste0("Regulon specificity across immune cells: T/NK/B + myeloid (top ", TOPN, " per type)"),
            "fig16_2c_rss_bubble_immune", 11, 6.5)
cat("\n全部完成: fig16_2a/b/c 气泡图\n")
