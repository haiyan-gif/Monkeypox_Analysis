#!/usr/bin/env Rscript
# ============================================================
# step8 v2: 主分析
# ★ 修正: UMAP 标题细胞数动态化 (pDC 剔除后总数变化) —— 感染率 × 细胞类型 × 四分期（论文核心图表）
# 输出: 三联统计表 + 感染率热图/柱状图 + 病毒载量图 + UMAP
# 用法: ~/r_env/bin/Rscript step8_main_analysis.R（约10-20分钟）
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(tidyr)
})
BASE <- "/home/luhf/mpxv"
obj <- readRDS(file.path(BASE, "results/annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
cat("入分析细胞:", ncol(obj), "\n")

obj$stage <- factor(obj$stage, levels = c("Normal","Vesicle","Pustule","Crust"))
obj$cell_type_fine <- factor(obj$cell_type_fine)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}

# ============ 1. 核心三联表: 细胞类型 × 分期 × 感染 ============
core <- obj@meta.data %>%
  group_by(cell_type_fine, stage) %>%
  summarise(n_total = n(),
            n_infected = sum(infected_final),
            rate = round(100 * n_infected / n_total, 2),
            median_viral_umi_infected = round(median(k[infected_final]), 1),
            .groups = "drop")
write.csv(core, file.path(BASE, "results/main_infection_rate_by_type_stage.csv"),
          row.names = FALSE)

# 总览版（不分期）
overall <- obj@meta.data %>%
  group_by(cell_type_fine) %>%
  summarise(n_total = n(),
            n_infected = sum(infected_final),
            rate = round(100 * n_infected / n_total, 2), .groups = "drop") %>%
  arrange(desc(rate))
write.csv(overall, file.path(BASE, "results/main_infection_rate_overall.csv"),
          row.names = FALSE)

# 卡方检验：感染率是否因细胞类型而异
tab <- table(obj$cell_type_fine, obj$infected_final)
chi <- chisq.test(tab)
cat("\n卡方检验: 感染率与细胞类型关联 χ² =",
    round(chi$statistic,1), "p =", format.pval(chi$p.value), "\n")

# ============ 2. 图1: 各细胞类型总感染率柱状图 ============
p1 <- ggplot(overall, aes(x = reorder(cell_type_fine, rate), y = rate)) +
  geom_col(fill = "#D95F02") + coord_flip() +
  geom_text(aes(label = paste0(rate, "% (", n_infected, "/", n_total, ")")),
            hjust = -0.05, size = 2.8) +
  ylim(0, max(overall$rate) * 1.25) +
  labs(x = "", y = "感染率 (%)", title = "猴痘病毒感染率按细胞类型（总体）") +
  theme_bw()
save_figs(p1, "fig8_1_infection_rate_by_type", 8, 10)

# ============ 3. 图2: 细胞类型 × 分期 感染率热图 ============
p2 <- ggplot(core, aes(x = stage, y = cell_type_fine, fill = rate)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(n_total >= 30, rate, NA)), size = 2.6) +
  scale_fill_gradientn(colors = c("white","#FEB24C","#D7301F"), name = "感染率%") +
  labs(x = "", y = "", title = "感染率: 细胞类型 × 病程分期") +
  theme_bw() + theme(axis.text.y = element_text(size = 7))
save_figs(p2, "fig8_2_infection_rate_heatmap", 8, 11)

# ============ 4. 图3: 感染细胞的病毒载量 (median k) ============
vl <- core %>% filter(n_infected >= 5)
p3 <- ggplot(vl, aes(x = stage, y = cell_type_fine, fill = median_viral_umi_infected)) +
  geom_tile(color = "white") +
  geom_text(aes(label = median_viral_umi_infected), size = 2.6) +
  scale_fill_gradientn(colors = c("white","#74A9CF","#023858"), name = "中位病毒UMI") +
  labs(x = "", y = "", title = "感染细胞病毒载量中位数 (细胞类型 × 分期)") +
  theme_bw() + theme(axis.text.y = element_text(size = 7))
save_figs(p3, "fig8_3_viral_load_heatmap", 8, 11)

# ============ 5. 图4: KC vs 免疫 vs 基质大类的感染率轨迹 ============
major <- obj@meta.data %>%
  group_by(cell_type_major, stage) %>%
  summarise(rate = round(100 * sum(infected_final) / n(), 2),
            .groups = "drop")
p4 <- ggplot(major, aes(x = stage, y = rate, group = cell_type_major,
                        color = cell_type_major)) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  labs(y = "感染率 (%)", color = "", title = "各大谱系感染率随病程变化") +
  theme_bw()
save_figs(p4, "fig8_4_major_lineage_trajectory", 8, 6)

# ============ 6. 图5: 精细注释 UMAP ============
p5 <- DimPlot(obj, group.by = "cell_type_fine", label = TRUE,
              repel = TRUE, pt.size = 0.1) +
  NoLegend() + ggtitle(sprintf("精细细胞类型图谱（%s 细胞）", format(ncol(obj), big.mark = ",")))
save_figs(p5, "fig8_5_UMAP_fine_annotation", 10, 9)

# ============ 7. 髓系专题表（你论文的核心人群）==========
mye_types <- c("Neutrophils","Mac_M2","Mac_inflammatory","Monocytes",
               "pDC","Langerhans","Mast_cells","MigDC","cDC2_LC_mix","B_cells")
mye_tab <- core %>% filter(cell_type_fine %in% mye_types)
write.csv(mye_tab, file.path(BASE, "results/main_myeloid_focus_table.csv"),
          row.names = FALSE)

cat("\n===== 感染率总览 (top) =====\n")
print(head(overall, 15))
cat("\n===== 髓系专题表 =====\n")
print(mye_tab)
cat("\n输出: main_*.csv ×3 + fig8_1~5 (PNG+PDF)\n")
