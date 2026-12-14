#!/usr/bin/env Rscript
# ============================================================
# step26_heatmaps_fix.R : rebuild diff_heatmap_* (7张, ggplot瓦片版)
# 输入: results/step22_cellchat_{tag}.rds (6组网络, step22b已存)
# 输出: results/heatmaps/diff_heatmap_*.png/.pdf (覆盖损坏版)
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
dir.create(file.path(RES, "heatmaps"), showWarnings = FALSE)

tags <- c("Vesicle_infected","Vesicle_bystander","Pustule_infected",
          "Pustule_bystander","Crust_infected","Crust_bystander")
cc <- setNames(lapply(tags, function(t)
  readRDS(file.path(RES, sprintf("step22_cellchat_%s.rds", t)))), tags)

draw_diff <- function(A, B, fname, ttl) {
  wa <- cc[[A]]@net$weight
  wb <- cc[[B]]@net$weight
  ct <- intersect(rownames(wa), rownames(wb))
  d <- (wa[ct, ct] - wb[ct, ct]) %>%
    as.data.frame() %>%
    tibble::rownames_to_column("sender") %>%
    pivot_longer(-sender, names_to = "receiver", values_to = "diff") %>%
    dplyr::filter(sender != receiver)
  p <- ggplot(d, aes(receiver, sender, fill = diff)) +
    geom_tile(color = "white", linewidth = 0.1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         name = paste0(A, " -\n", B)) +
    labs(title = ttl, x = "Receiver", y = "Sender") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
  ggsave(file.path(RES, "heatmaps", paste0(fname, ".png")), p, width = 11, height = 9, dpi = 300)
  ggsave(file.path(RES, "heatmaps", paste0(fname, ".pdf")), p, width = 11, height = 9)
  cat("OK:", fname, "\n")
}

pairs <- list(
  c("Vesicle_infected","Vesicle_bystander","diff_heatmap_Vesicle_Inf_vs_Bys","Vesicle: infected vs bystander"),
  c("Pustule_infected","Pustule_bystander","diff_heatmap_Pustule_Inf_vs_Bys","Pustule: infected vs bystander"),
  c("Crust_infected","Crust_bystander","diff_heatmap_Crust_Inf_vs_Bys","Crust: infected vs bystander"),
  c("Vesicle_infected","Pustule_infected","diff_heatmap_Vesicle_vs_Pustule_infected","Infected: Vesicle vs Pustule"),
  c("Pustule_infected","Crust_infected","diff_heatmap_Pustule_vs_Crust_infected","Infected: Pustule vs Crust"),
  c("Vesicle_bystander","Pustule_bystander","diff_heatmap_Vesicle_vs_Pustule_bystander","Bystander: Vesicle vs Pustule"),
  c("Pustule_bystander","Crust_bystander","diff_heatmap_Pustule_vs_Crust_bystander","Bystander: Pustule vs Crust")
)
for (p in pairs) draw_diff(p[1], p[2], p[3], p[4])
cat("heatmaps 全部重建完成\n")
