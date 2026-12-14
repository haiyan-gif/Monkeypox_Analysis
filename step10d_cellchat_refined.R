# ★ v2: 移除未使用的 Seurat 加载, 可在纯 CellChat (旧Matrix) 环境运行
#!/usr/bin/env Rscript
# ============================================================
# step10d: CellChat 图表精修版 (解决拥挤 + centrality NA + LR 表)
#   (1) major 大类聚合 circle 图 (6 组, 可读)
#   (2) 关键信号 chord: 只画 KC/基质 -> 免疫细胞 (招募轴, 节点减半)
#   (3) centrality: igraph 手算四角色 (绕开 CellChat 内部结构)
#        Sender=加权出度 Receiver=加权入度 Mediator=流介数 Influencer=特征向量中心性
#   (4) 每期 top50 LR 表 + KC/基质->髓系 top30 表 (全列)
# 环境: micromamba run -p ~/r_cc Rscript step10d_cellchat_refined.R
# ============================================================
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(igraph)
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

## ---- 大类映射 ----
KC_SET <- c(grep("^KC", cc_list[[1]]@idents, value = TRUE),
            "Epithelial_Stem_KRT15","Appendage_Cycling","SweatDuct","SweatGland","SweatGland_KIT")
STROMA_SET <- c("Fibroblast","Endothelium","Pericyte_SMC","Melanocyte")
MYELOID_SET <- c("Monocytes","Mac_inflammatory","Mac_M2","Neutrophils","Mast_cells",
                 "cDC2_LC_mix","Langerhans","MigDC","pDC")
LYMPHOID_SET <- c("B_cells","CD4_T_naive_TCM","CD8_T_effector","Cytotoxic_gdT_NK",
                  "gdT_TRDC","gdT_TRGC2","T_cycling_CTL","T_effector",
                  "Treg_effector","Treg_resting","NK_cells")
MAJOR <- c(setNames(rep("Epithelium", length(KC_SET)), KC_SET),
           setNames(rep("Stroma", length(STROMA_SET)), STROMA_SET),
           setNames(rep("Myeloid", length(MYELOID_SET)), MYELOID_SET),
           setNames(rep("Lymphoid", length(LYMPHOID_SET)), LYMPHOID_SET))
MAJOR_LEVELS <- c("Epithelium","Stroma","Myeloid","Lymphoid")

## ---- (1) major 聚合 circle ----
max_w <- max(sapply(cc_list, function(x) max(x@net$weight)))
max_c <- max(sapply(cc_list, function(x) max(x@net$count)))
for (st in stages) {
  cc <- cc_list[[st]]
  w  <- cc@net$weight; c_ <- cc@net$count
  g  <- MAJOR[rownames(w)]
  w_m <- t(rowsum(t(rowsum(w, g)), g))
  c_m <- t(rowsum(t(rowsum(c_, g)), g))
  vw <- table(cc@meta$cell_type_fine)[rownames(w)] %>% tapply(g, sum)
  vw <- as.numeric(vw[rownames(w_m)])
  pdf(file.path(RES, sprintf("fig10d_circle_major_%s.pdf", st)), width = 9, height = 9)
  par(mfrow = c(1, 2))
  netVisual_circle(c_m, vertex.weight = vw, weight.scale = TRUE,
                   edge.weight.max = max_c, label.edge = FALSE,
                   title.name = paste0(st, " - count (major classes)"))
  netVisual_circle(w_m, vertex.weight = vw, weight.scale = TRUE,
                   edge.weight.max = max_w, label.edge = FALSE,
                   title.name = paste0(st, " - weight (major classes)"))
  dev.off()
  cat("完成 major circle:", st, "\n")
}

## ---- (2) 招募轴 chord: KC/基质 -> 免疫细胞 ----
KEY_SIGNALS <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II")
SEND_SET <- c(KC_SET, STROMA_SET)
RECV_SET <- c(MYELOID_SET, LYMPHOID_SET)
for (sig in KEY_SIGNALS) {
  have <- sapply(cc_list, function(cc) sig %in% cc@netP$pathways)
  if (sum(have) < 1) next
  pdf(file.path(RES, sprintf("fig10d_chord_%s_recruitment_by_stage.pdf", sig)),
      width = 16, height = 4.5)
  par(mfrow = c(1, 4))
  for (st in stages) {
    if (sig %in% cc_list[[st]]@netP$pathways) {
      tryCatch({
        netVisual_aggregate(cc_list[[st]], signaling = sig, layout = "chord",
                            sources.use = SEND_SET, targets.use = RECV_SET)
        title(main = paste0(st, " (KC/Stroma -> Immune)"))
      }, error = function(e) { plot.new(); title(main = paste0(st, " (error)")) })
    } else { plot.new(); title(main = paste0(st, " (none)")) }
  }
  dev.off()
  cat("完成 chord:", sig, "\n")
}

## ---- (3) centrality: igraph 手算 ----
cent_all <- data.frame()
for (st in stages) {
  w <- cc_list[[st]]@net$weight
  gg <- graph_from_adjacency_matrix(w, mode = "directed", weighted = TRUE, diag = FALSE)
  cent_all <- rbind(cent_all, data.frame(
    stage = st, cell_type = rownames(w),
    sender     = round(strength(gg, mode = "out"), 4),
    receiver   = round(strength(gg, mode = "in"), 4),
    mediator   = round(betweenness(gg, directed = TRUE, weights = 1/E(gg)$weight,
                                   normalized = TRUE), 4),
    influencer = round(eigen_centrality(gg, directed = TRUE, weights = E(gg)$weight)$vector, 4)))
  cat("完成 centrality:", st, "\n")
}
write.csv(cent_all, file.path(RES, "step10d_centrality_four_roles.csv"), row.names = FALSE)

cent_long <- cent_all %>%
  tidyr::pivot_longer(sender:influencer, names_to = "role", values_to = "importance") %>%
  mutate(stage = factor(stage, levels = stages),
         role = factor(role, levels = c("sender","receiver","mediator","influencer"),
                       labels = c("Sender","Receiver","Mediator","Influencer")))
p1 <- ggplot(cent_long, aes(x = cell_type, y = role, fill = importance)) +
  geom_tile(color = "white") +
  facet_wrap(~ stage, ncol = 2) +
  scale_fill_gradient(low = "white", high = "#006837", name = "Importance") +
  labs(x = "", y = "", title = "CellChat network centrality by stage (igraph-computed)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 6.5),
        strip.text = element_text(size = 10, face = "bold"))
save_figs(p1, "fig10d_1_centrality_heatmap", 12, 8)

## ---- (4) LR 表: 每期全量 (所有检测到的通讯对, 全列) ----
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]]) %>% as.data.frame()
  df$stage <- st
  ## 全网络全量
  write.csv(df, file.path(OUT, sprintf("step10d_LR_all_%s.csv", st)), row.names = FALSE)
  ## 招募轴子集 (KC/基质 -> 髓系), 同样全量
  kc_mye <- df %>% filter(source %in% SEND_SET, target %in% MYELOID_SET)
  write.csv(kc_mye, file.path(OUT, sprintf("step10d_LR_KCStroma_to_myeloid_%s.csv", st)),
            row.names = FALSE)
  cat(sprintf("完成 LR 表: %s (全量 %d 对; 招募轴 %d 对)\n", st, nrow(df), nrow(kc_mye)))
}
cat("\n全部完成: fig10d (major circle / recruitment chord / centrality / LR tables)\n")
