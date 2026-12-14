#!/usr/bin/env Rscript
# ============================================================
# step15b v2: KC 拟时趋势图 + 全部 fig15 的图-表对齐输出
#   fig15_4 / fig15_5 趋势图 (新增)
#   figure_tables/ 下补齐 fig15_1~5 五张图的对应数据表
# 用法: micromamba run -p ~/r_cc Rscript step15b_pt_trend.R
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")

kc <- readRDS(file.path(RES, "KC_pseudotime.rds"))
md <- kc@meta.data %>%
  mutate(stage = factor(stage, levels = stages),
         cell_type_fine = as.character(cell_type_fine))

# ============ fig15_4: 拟时主线趋势 ============
tr <- md %>% filter(!is.na(pseudotime)) %>%
  group_by(stage) %>%
  summarise(all_mean = mean(pseudotime), all_sem = sd(pseudotime)/sqrt(n()),
            n_all = n(), .groups = "drop") %>%
  left_join(
    md %>% filter(infected_final, !is.na(pseudotime)) %>%
      group_by(stage) %>%
      summarise(inf_mean = mean(pseudotime), inf_sem = sd(pseudotime)/sqrt(n()),
                n_inf = n(), .groups = "drop"),
    by = "stage") %>% filter(!is.na(stage))
write.csv(tr, file.path(OUT, "fig15_4_pseudotime_trend_table.csv"), row.names = FALSE)

p4 <- ggplot(tr) +
  geom_ribbon(aes(x = stage, ymin = all_mean - all_sem, ymax = all_mean + all_sem, group = 1),
              fill = "grey70", alpha = 0.4) +
  geom_line(aes(x = stage, y = all_mean, group = 1), color = "grey30", linewidth = 1.2) +
  geom_point(aes(x = stage, y = all_mean), color = "grey30", size = 3) +
  geom_ribbon(aes(x = stage, ymin = inf_mean - inf_sem, ymax = inf_mean + inf_sem, group = 1),
              fill = "#D95F02", alpha = 0.25) +
  geom_line(aes(x = stage, y = inf_mean, group = 1), color = "#D95F02", linewidth = 1.5) +
  geom_point(aes(x = stage, y = inf_mean), color = "#D95F02", size = 3.5) +
  geom_text(aes(x = stage, y = inf_mean, label = paste0("n=", n_inf)),
            vjust = -1.6, color = "#D95F02", size = 3) +
  scale_x_discrete(drop = FALSE) +
  labs(x = "", y = "KC differentiation pseudotime",
       title = "KC differentiation trajectory across lesion stages",
       subtitle = "Grey: all KC | Orange: infected KC (mean +/- SEM)") +
  theme_bw() + theme(legend.position = "none")
save_figs(p4, "fig15_4_pseudotime_stage_trend", 7, 6)

# ============ fig15_5: 亚型拟时成熟度趋势 ============
KC_ORDER <- c("KC_Basal_KRT15","KC_Basal_KRT17","KC_Basal_Activated",
              "KC_Inflammatory","KC_Spinous","KC_Spinous_Activated",
              "KC_Granular","KC_Cycling","KC_Activated_Inflamed")
tr5 <- md %>% filter(!is.na(pseudotime), cell_type_fine %in% KC_ORDER) %>%
  mutate(cell_type_fine = factor(cell_type_fine, levels = KC_ORDER)) %>%
  group_by(cell_type_fine, stage) %>%
  summarise(m = mean(pseudotime), sem = sd(pseudotime)/sqrt(n()),
            median = median(pseudotime), n = n(), .groups = "drop")
write.csv(tr5, file.path(OUT, "fig15_5_KC_subtype_pt_trend_table.csv"), row.names = FALSE)

p5 <- ggplot(tr5, aes(x = stage, y = m, group = cell_type_fine, color = cell_type_fine)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  geom_errorbar(aes(ymin = m - sem, ymax = m + sem), width = 0.15, linewidth = 0.5) +
  scale_color_manual(values = c(KC_Basal_KRT15="#1B5E20", KC_Basal_KRT17="#66A61E",
                                KC_Basal_Activated="#8BC34A", KC_Inflammatory="#FFC107",
                                KC_Spinous="#FF9800", KC_Spinous_Activated="#FF5722",
                                KC_Granular="#9C27B0", KC_Cycling="#2196F3",
                                KC_Activated_Inflamed="#D95F02")) +
  labs(x = "", y = "Pseudotime", color = "KC subtype",
       title = "Differentiation maturity of KC subtypes across stages") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_figs(p5, "fig15_5_KC_subtype_pt_trend", 9, 6)

# ============ fig15_1 表: 各KC亚型拟时概览 ============
t1 <- md %>% filter(!is.na(pseudotime)) %>%
  group_by(cell_type_fine) %>%
  summarise(mean_pt = round(mean(pseudotime), 2), median_pt = round(median(pseudotime), 2),
            sd_pt = round(sd(pseudotime), 2), n = n(), .groups = "drop") %>%
  arrange(mean_pt)
write.csv(t1, file.path(OUT, "fig15_1_pseudotime_by_celltype_table.csv"), row.names = FALSE)

# ============ fig15_2 表: 分期 x 感染 拟时分布 ============
t2 <- md %>% filter(!is.na(pseudotime)) %>%
  group_by(stage, infected_final) %>%
  summarise(mean_pt = round(mean(pseudotime), 2), median_pt = round(median(pseudotime), 2),
            sd_pt = round(sd(pseudotime), 2), n = n(), .groups = "drop")
write.csv(t2, file.path(OUT, "fig15_2_pt_by_stage_infection_table.csv"), row.names = FALSE)

# ============ fig15_3 表: 各期病毒载量-拟时相关 ============
t3 <- md %>% filter(infected_final, k >= 2, !is.na(pseudotime)) %>%
  group_by(stage) %>%
  summarise(spearman_rho = round(cor(pseudotime, k, method = "spearman"), 3),
            n = n(),
            p_value = tryCatch(cor.test(pseudotime, k, method = "spearman", exact = FALSE)$p.value,
                               error = function(e) NA), .groups = "drop")
write.csv(t3, file.path(OUT, "fig15_3_viralload_pt_correlation_table.csv"), row.names = FALSE)

# ============ 统计表: 各期 vs Normal ============
stat <- md %>% filter(!is.na(pseudotime)) %>%
  group_by(stage) %>%
  summarise(p_vs_normal = tryCatch(
    wilcox.test(pseudotime, md$pseudotime[md$stage == "Normal"], exact = FALSE)$p.value,
    error = function(e) NA),
    mean_pt = round(mean(pseudotime), 2), .groups = "drop") %>%
  mutate(fdr = p.adjust(p_vs_normal, "BH"))
write.csv(stat, file.path(OUT, "fig15_4_pt_stage_stats_table.csv"), row.names = FALSE)
print(stat)

cat("\n完成: fig15_4 + fig15_5 + figure_tables/ 下 6 张表\n")
