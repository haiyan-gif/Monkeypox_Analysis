#!/usr/bin/env Rscript
# ============================================================
# step10: CellChat 细胞通讯分析（四分期比较）
# 设计: 按stage拆对象 -> 各期建CellChat网络 -> mergeCellChat比较
# 重点: 趋化因子(CXCL/CCL)信号轴随病程的 rewiring
# 用法: screen挂后台 ~/r_env/bin/Rscript step10_cellchat.R
# 预计: 3-6小时（计算量大，过夜跑）
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(dplyr); library(ggplot2)
  library(patchwork); library(circlize)
})
BASE <- "/home/luhf/mpxv"
options(stringsAsFactors = FALSE)

obj <- readRDS(file.path(BASE, "results/annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
DefaultAssay(obj) <- "RNA"
obj$stage <- factor(obj$stage, levels = c("Normal","Vesicle","Pustule","Crust"))
cat("细胞数:", ncol(obj), "\n")

# ---- 0. 抽样控制: 每类型每期最多 2500 细胞 ----
set.seed(42)
md <- obj@meta.data
idx <- unlist(tapply(seq_len(nrow(md)), paste(md$stage, md$cell_type_fine), function(i) sample(i, min(2500, length(i)))))
keep <- md[idx, ]
obj <- subset(obj, cells = rownames(keep))
cat("抽样后:", ncol(obj), "\n")

# ---- 1. 逐期构建 CellChat ----
stages <- levels(obj$stage)
cc_list <- list()
for (st in stages) {
  cat(sprintf("\n===== 构建 %s 的 CellChat 网络 =====\n", st))
  sub <- subset(obj, subset = stage == st)
  sub <- NormalizeData(sub, verbose = FALSE)

  cc <- createCellChat(object = GetAssayData(sub, assay = "RNA", layer = "counts"),
                       meta = sub@meta.data, group.by = "cell_type_fine")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- projectData(cc, PPI.human)
  cc <- computeCommunProb(cc, raw.use = FALSE, population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc_list[[st]] <- cc
  saveRDS(cc, file.path(BASE, sprintf("results/step10_cellchat_%s.rds", st)))
}

# ---- 2. 合并比较 ----
merged <- mergeCellChat(cc_list, add.names = names(cc_list))
saveRDS(merged, file.path(BASE, "results/step10_cellchat_merged.rds"))

save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}

# ---- 3. 图1: 通讯数量与强度总览（逐期）----
p1 <- compareInteractions(merged, show.legend = FALSE, group = c(1,2,3,4), measure = "count")
p2 <- compareInteractions(merged, show.legend = FALSE, group = c(1,2,3,4), measure = "weight")
save_figs(p1 + p2, "fig10_1_interaction_count_strength", 12, 5)

# ---- 4. 图2: 通路信息流排序（差异性）----
p3 <- rankNet(merged, mode = "comparison", stacked = TRUE, do.stat = TRUE)
save_figs(p3, "fig10_2_pathway_ranknet", 10, 12)

# ---- 5. 图3: 差异互作网络图 (Pustule vs Normal, Crust vs Normal) ----
for (pair in list(c("Pustule","Normal"), c("Crust","Normal"), c("Crust","Pustule"))) {
  nm <- paste0(pair[1], "_vs_", pair[2])
  pdf(file.path(BASE, sprintf("results/fig10_3_diffnet_%s.pdf", nm)), width = 12, height = 12)
  par(mfrow = c(1,2))
  netVisual_diffInteraction(merged, weight.scale = TRUE, measure = "weight",
                            sources.use = NULL, targets.use = NULL,
                            comparison = c(pair[1], pair[2]))
  title(main = nm)
  dev.off()
}

# ---- 6. 图4: 趋化因子轴专题 (CXCL, CCL, IL6, TNF, IFN) ----
PATHWAYS <- c("CXCL","CCL","IL6","TNF","IFN-II","BAFF","MIF")
pathways_have <- PATHWAYS[PATHWAYS %in% merged@netP$pathways]
p4 <- rankNet(merged, mode = "comparison", stacked = FALSE,
              sources.use = NULL, pathways = pathways_have, do.stat = TRUE)
save_figs(p4, "fig10_4_chemokine_axis_ranknet", 10, 7)

# ---- 7. 表: 各期 top 通路通讯矩阵 ----
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]], slot = "netP") %>%
    as.data.frame()
  write.csv(df, file.path(BASE, sprintf("results/step10_pathway_communication_%s.csv", st)),
            row.names = FALSE)
}

# ---- 8. 表: 关键配体-受体对（按信息流行）----
lr_all <- data.frame()
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]]) %>% as.data.frame()
  df$stage <- st
  lr_all <- rbind(lr_all, df)
}
write.csv(lr_all, file.path(BASE, "results/step10_all_LR_pairs.csv"), row.names = FALSE)

cat("\n完成: step10_cellchat_merged.rds + fig10_1~4 + 通路/LR表\n")
cat("提示: 网络图单独PDF(fig10_3系列), 其余PNG+PDF双格式\n")
