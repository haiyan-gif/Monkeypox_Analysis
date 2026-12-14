#!/usr/bin/env Rscript
# ============================================================
# step21: 病毒 UMI 分布全览
#   表1: 每 stage x cell_type: 感染/非感染细胞数 + 感染率
#   表2: 每 stage x cell_type: k=1 / 2 / 3 / >3 的细胞数 (绝对数)
#   表3: 同上, stage 内行百分比 (分布)
# 环境: ~/r_env/bin/Rscript step21_viral_umi_distribution.R (1分钟内)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(tidyr)})
BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Normal","Vesicle","Pustule","Crust")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
md <- obj@meta.data %>%
  mutate(stage = factor(as.character(stage), levels = stages),
         k_bin = cut(k, breaks = c(-1, 0, 1, 2, 3, Inf),
                     labels = c("0", "1", "2", "3", ">3")))

## ---- 表1: 感染/非感染计数与感染率 ----
t1 <- md %>% group_by(stage, cell_type_fine) %>%
  summarise(n_total = n(),
            n_infected = sum(infected_final),
            n_bystander = n() - sum(infected_final),
            infection_rate_pct = round(100 * n_infected / n(), 2),
            .groups = "drop")
write.csv(t1, file.path(RES, "step21_infection_counts_by_stage_celltype.csv"), row.names = FALSE)

## ---- 表2: k 档绝对数 (stage x cell_type 宽表) ----
t2 <- md %>% group_by(stage, cell_type_fine, k_bin) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = k_bin, values_from = n, values_fill = 0) %>%
  arrange(stage, cell_type_fine)
write.csv(t2, file.path(RES, "step21_viral_UMI_distribution_wide.csv"), row.names = FALSE)

## ---- 表3: k 档在 stage 内的分布 (行百分比) ----
t3 <- md %>% group_by(stage, k_bin) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(stage) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  pivot_wider(id_cols = stage, names_from = k_bin,
              values_from = c(n, pct), values_fill = 0)
write.csv(t3, file.path(RES, "step21_viral_UMI_distribution_by_stage.csv"), row.names = FALSE)

cat("===== 表3: 各期病毒UMI分布 =====\n"); print(t3)
cat("\n===== 表1 预览 (Pustule) =====\n")
print(t1 %>% filter(stage == "Pustule") %>% arrange(desc(infection_rate_pct)) %>% head(12))
cat("\n完成: step21_*.csv ×3\n")
