#!/usr/bin/env Rscript
# ============================================================
# step10b (新增, 两步法之二步): 纯 CellChat 环境建四期网络
# 环境: Windows 旧 Matrix 1.5.4 + CellChat 环境 (与 step22b 同一环境)
#   只用 CellChat/dplyr/ggplot2/tidyr/igraph, 不加载 Seurat
# 建网配方: 与验证过的 step22b_network.R 完全一致 (triMean)
# 运行前: 把 BASE 改成本地结果目录; 确保 step10_prep.rds 已传过来
# ============================================================
.libPaths(c("~/Rlib_old", .libPaths()))   # Windows 上改为你的旧库路径; 不需要则删除本行
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr); library(igraph)
})
BASE <- "E:/mpxv_results_v2"   # ★ 改成你的本地结果目录
RES  <- file.path(BASE, "results")
stages <- c("Normal","Vesicle","Pustule","Crust")

groups <- readRDS(file.path(RES, "step10_prep.rds"))
cc_list <- list()
for (st in names(groups)) {
  g <- groups[[st]]
  cat(sprintf("===== 建网 %s: %d 细胞, %d 类型 =====\n", st, ncol(g$counts), length(levels(g$meta$cell_type_fine))))
  cc <- tryCatch({
    cc0 <- createCellChat(object = g$counts, meta = g$meta, group.by = "cell_type_fine")
    cc0@DB <- CellChatDB.human
    cc0 <- subsetData(cc0)
    cc0 <- identifyOverExpressedGenes(cc0)
    cc0 <- identifyOverExpressedInteractions(cc0)
    cc0 <- computeCommunProb(cc0, type = "triMean")
    cc0 <- filterCommunication(cc0, min.cells = 10)
    cc0 <- computeCommunProbPathway(cc0)
    cc0 <- aggregateNet(cc0)
    cc0 <- netAnalysis_computeCentrality(cc0, slot.name = "netP")
    cc0
  }, error = function(e) { cat("建网失败:", st, conditionMessage(e), "\n"); NULL })
  if (is.null(cc)) next
  cc_list[[st]] <- cc
  saveRDS(cc, file.path(RES, sprintf("step10_cellchat_%s.rds", st)))
  cat("完成:", st, " 互作数:", sum(cc@net$count), "\n\n")
}
saveRDS(cc_list, file.path(RES, "step10_cellchat_list.rds"))
cat("\n完成: step10_cellchat_{stage}.rds x", length(cc_list), "\n")
