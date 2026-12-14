# ★ v2: CellChat-only 版 (移除 Seurat 与 M1/M2 段; M1/M2 见 step10c_m1m2.R, 在 Seurat 环境跑)
#!/usr/bin/env Rscript
# ============================================================
# step10c: CellChat 经典图表补全
#   (1) 各期总览 circle 图 (通讯数量+强度)
#   (2) 关键趋化信号 (CXCL/CCL/MIF/IL6/TNF/IFN-II) 分期 chord 图
#   (3) KC->髓系 关键 LR 分期对比气泡图 (netVisual_bubble)
#   (4) 四角色中心性表 (sender/receiver/mediator/influencer) —— 对应 network_centrality 热图的数据源
#   (5) 巨噬细胞 M1/M2 module score (按亚型 x 分期)
# 输入: results/step10_cellchat_{stage}.rds ×4 (step10 已产出, 不重算网络)
# 环境: ~/r_env/bin/Rscript step10c_cellchat_classic_figs.R
# ============================================================
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(patchwork)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Normal","Vesicle","Pustule","Crust")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}

cc_list <- lapply(stages, function(st) readRDS(file.path(RES, sprintf("step10_cellchat_%s.rds", st))))
names(cc_list) <- stages
merged <- mergeCellChat(cc_list, add.names = stages)

## ---- (1) 各期总览 circle (底层 netVisual_circle 直画矩阵, 绕开 signaling 解析) ----
max_w <- max(sapply(cc_list, function(x) max(x@net$weight)))
max_c <- max(sapply(cc_list, function(x) max(x@net$count)))
for (st in stages) {
  cc <- cc_list[[st]]
  vw <- as.numeric(table(cc@idents))
  nm <- levels(cc@idents)
  pdf(file.path(RES, sprintf("fig10c_circle_%s.pdf", st)), width = 11, height = 11)
  par(mfrow = c(1, 2))
  netVisual_circle(cc@net$count,  vertex.weight = vw, weight.scale = TRUE,
                   edge.weight.max = max_c, label.edge = FALSE,
                   title.name = paste0(st, " - interaction count"))
  netVisual_circle(cc@net$weight, vertex.weight = vw, weight.scale = TRUE,
                   edge.weight.max = max_w, label.edge = FALSE,
                   title.name = paste0(st, " - interaction weight"))
  dev.off()
  cat("完成 circle:", st, "\n")
}

## ---- (2) 关键趋化信号分期 chord (合并对象, 每期一页) ----
KEY_SIGNALS <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II")
for (sig in KEY_SIGNALS) {
  have <- sapply(cc_list, function(cc) sig %in% cc@netP$pathways)
  if (sum(have) < 2) next
  pdf(file.path(RES, sprintf("fig10c_chord_%s_by_stage.pdf", sig)), width = 14, height = 4)
  par(mfrow = c(1, 4))
  for (st in stages) {
    if (sig %in% cc_list[[st]]@netP$pathways) {
      tryCatch({
        netVisual_aggregate(cc_list[[st]], signaling = sig, layout = "chord",
                            edge.weight.max = max(sapply(cc_list[have], function(x)
                              max(x@netP$prob[, , sig], na.rm = TRUE))))
        title(main = st)
      }, error = function(e) { plot.new(); title(main = paste0(st, " (error)")) })
    } else { plot.new(); title(main = paste0(st, " (none)")) }
  }
  dev.off()
  cat("完成 chord:", sig, "\n")
}

## ---- (3) KC->髓系 LR 分期气泡图 ----
tryCatch({
  pdf(file.path(RES, "fig10c_bubble_KC_to_myeloid.pdf"), width = 10, height = 7)
  netVisual_bubble(merged, sources.use = grep("^KC", levels(cc_list[[1]]@idents), value = TRUE),
                   targets.use = c("Monocytes","Mac_inflammatory","Mac_M2","Neutrophils","NK_cells","CD8_T_effector"),
                   comparison = c(1,2,3,4), angle.x = 45, remove.isolate = TRUE)
  dev.off()
  cat("完成 bubble\n")
}, error = function(e) cat("bubble 跳过:", conditionMessage(e), "\n"))
cat("完成 bubble\n")

## ---- (4) 四角色中心性表 (现场重算 centrality + 位置对齐, 绕开旧对象结构) ----
grab <- function(centr, slot, n) {
  x <- centr[[slot]]
  if (is.null(x)) return(rep(NA_real_, n))
  if (is.list(x) && !is.null(x[["senders"]])) x <- x[["senders"]]
  v <- as.numeric(x)
  if (length(v) >= n) return(v[seq_len(n)])   ## centrality 按 idents 顺序排列
  c(v, rep(NA_real_, n - length(v)))
}
cent_all <- data.frame()
for (st in stages) {
  cc <- netAnalysis_computeCentrality(cc_list[[st]], slot.name = "netP")
  ct <- levels(cc@idents); n <- length(ct)
  centr <- cc@netP$centr
  cent_all <- rbind(cent_all,
    data.frame(stage = st, cell_type = ct,
               outdegree  = grab(centr, "outdeg", n),
               indegree   = grab(centr, "indeg", n),
               mediator   = grab(centr, "flowbet", n),
               influencer = grab(centr, "info", n)))
  cat("完成 centrality:", st, "\n")
}
cent_all <- cent_all %>% mutate(across(outdegree:influencer, ~round(.x, 4)))
write.csv(cent_all, file.path(RES, "step10c_centrality_four_roles.csv"), row.names = FALSE)
cat("完成 centrality 表:", nrow(cent_all), "行\n")

## fig10c_1: 关键角色 heatmap 重绘 (ggplot 版, 比 netVisual_heatmap 易排版)
cent_long <- cent_all %>%
  select(stage, cell_type, outdegree, indegree, mediator, influencer) %>%
  tidyr::pivot_longer(outdegree:influencer, names_to = "role", values_to = "importance") %>%
  mutate(stage = factor(stage, levels = stages),
         role = recode(role, outdegree = "Sender", indegree = "Receiver",
                       mediator = "Mediator", influencer = "Influencer"))
p1 <- ggplot(cent_long, aes(x = cell_type, y = role, fill = importance)) +
  geom_tile(color = "white") +
  facet_wrap(~ stage, ncol = 2) +
  scale_fill_gradient(low = "white", high = "#006837", name = "Importance") +
  labs(x = "", y = "", title = "CellChat network centrality (four roles) by stage") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7),
        axis.text.y = element_text(size = 8), strip.text = element_text(size = 10, face = "bold"))
save_figs(p1, "fig10c_1_centrality_heatmap", 12, 8)

cat("\n全部完成: fig10c_circle/chord/bubble/centrality\n")
