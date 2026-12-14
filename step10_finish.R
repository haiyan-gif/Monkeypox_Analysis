#!/usr/bin/env Rscript
# ============================================================
# step10 收尾: 修 rankNet 通路不齐 bug + 补出剩余图表/表格
# 直接读取已完成的四期 CellChat 对象，不重算网络（几分钟）
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(dplyr); library(ggplot2)
})
BASE <- "/home/luhf/mpxv"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}

# ---- 加载四期对象 ----
stages <- c("Normal","Vesicle","Pustule","Crust")
cc_list <- lapply(stages, function(st)
  readRDS(file.path(BASE, sprintf("results/step10_cellchat_%s.rds", st))))
names(cc_list) <- stages
merged <- mergeCellChat(cc_list, add.names = stages)

# ---- 关键修复: 取四期共有通路，避开 rankNet 的矩阵错位 bug ----
common_paths <- Reduce(intersect, lapply(cc_list, function(cc) cc@netP$pathways))
cat("四期共有通路数:", length(common_paths), "\n")

# ---- fig10_1 重出（保险起见统一风格）----
p1 <- compareInteractions(merged, show.legend = FALSE, measure = "count")
p2 <- compareInteractions(merged, show.legend = FALSE, measure = "weight")
save_figs(p1 + p2, "fig10_1_interaction_count_strength", 12, 5)

# ---- fig10_2 通路排序（限共有通路）----
p3 <- rankNet(merged, mode = "comparison", stacked = TRUE, do.stat = TRUE,
              pathways = common_paths)
save_figs(p3, "fig10_2_pathway_ranknet", 10, 12)

# ---- fig10_3 差异网络图 ----
for (pair in list(c("Pustule","Normal"), c("Crust","Normal"), c("Crust","Pustule"))) {
  nm <- paste0(pair[1], "_vs_", pair[2])
  pdf(file.path(BASE, sprintf("results/fig10_3_diffnet_%s.pdf", nm)), width = 12, height = 12)
  netVisual_diffInteraction(merged, weight.scale = TRUE, measure = "weight",
                            comparison = pair)
  dev.off()
}

# ---- fig10_4 趋化因子轴（限共有）----
PATHWAYS <- c("CXCL","CCL","IL6","TNF","IFN-II","BAFF","MIF")
paths_have <- PATHWAYS[PATHWAYS %in% common_paths]
cat("趋化因子轴中共有通路:", paste(paths_have, collapse = ", "), "\n")
p4 <- rankNet(merged, mode = "comparison", stacked = FALSE,
              pathways = paths_have, do.stat = TRUE)
save_figs(p4, "fig10_4_chemokine_axis_ranknet", 10, 7)

# ---- 表7: 各期通路通讯 ----
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]], slot = "netP") %>% as.data.frame()
  write.csv(df, file.path(BASE, sprintf("results/step10_pathway_communication_%s.csv", st)),
            row.names = FALSE)
}

# ---- 表8: 全部 L-R 对（带分期）----
lr_all <- data.frame()
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]]) %>% as.data.frame()
  df$stage <- st
  lr_all <- rbind(lr_all, df)
}
write.csv(lr_all, file.path(BASE, "results/step10_all_LR_pairs.csv"), row.names = FALSE)

cat("\n收尾完成: fig10_1~4 + 通路表×4 + LR总表\n")
