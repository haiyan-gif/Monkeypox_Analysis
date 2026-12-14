#!/usr/bin/env Rscript
# ============================================================
# step22b: 建网+画图 (旧 Matrix 1.5.4 环境, 只用 CellChat, 不加载 Seurat)
#   输入: step22_prep.rds (step22a 产出)
# 环境: micromamba run -p ~/r_cc ~/r_cc/bin/Rscript step22b_network.R
# 预计: 40-80分钟
# ============================================================
.libPaths(c("~/Rlib_old", .libPaths()))
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr); library(igraph)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Vesicle","Pustule","Crust")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
groups <- readRDS(file.path(RES, "step22_prep.rds"))

cc_list <- list()
for (tag in names(groups)) {
  g <- groups[[tag]]
  cat(sprintf("===== 建网 %s: %d 细胞, %d 类型 =====\n", tag, ncol(g$counts), length(levels(g$meta$cell_type_fine))))
  cc <- tryCatch({
    cc0 <- createCellChat(object = g$counts, meta = g$meta, group.by = "cell_type_fine")
    cc0@DB <- CellChatDB.human
    cc0 <- subsetData(cc0)
    cc0 <- identifyOverExpressedGenes(cc0)
    cc0 <- identifyOverExpressedInteractions(cc0)
    cc0 <- computeCommunProb(cc0, raw.use = FALSE, population.size = TRUE)
    cc0 <- filterCommunication(cc0, min.cells = 10)
    cc0 <- computeCommunProbPathway(cc0)
    cc0 <- aggregateNet(cc0)
    cc0
  }, error = function(e) { cat("建网失败:", tag, conditionMessage(e), "\n"); NULL })
  if (is.null(cc)) next
  cc_list[[tag]] <- cc
  saveRDS(cc, file.path(RES, sprintf("step22_cellchat_%s.rds", tag)))
  cat("完成:", tag, " 互作数:", sum(cc@net$count), "\n\n")
}

## ---- (1) 通讯总量对比 ----
ov <- bind_rows(lapply(names(cc_list), function(tag) {
  parts <- strsplit(tag, "_")[[1]]
  data.frame(stage = parts[1], state = parts[2],
             n_interactions = sum(cc_list[[tag]]@net$count),
             total_weight = round(sum(cc_list[[tag]]@net$weight), 3))
}))
write.csv(ov, file.path(RES, "step22_interaction_overview.csv"), row.names = FALSE)
p1 <- ggplot(ov, aes(x = stage, y = n_interactions, fill = state)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(infected = "#D95F02", bystander = "grey70")) +
  labs(x = "", y = "Number of interactions", fill = "",
       title = "Cell-cell communication: infected vs bystander cells") +
  theme_bw()
save_figs(p1, "fig22_1_interaction_count_infected_vs_bystander", 7, 5.5)
cat("完成 fig22_1\n")

## ---- (2) 模块流差值热图 ----
MODS <- list(
  KC_Basal = c("KC_Basal_KRT15","KC_Basal_KRT17","KC_Basal_Activated"),
  KC_Spinous = c("KC_Spinous","KC_Spinous_Activated","KC_Granular","KC_Cycling"),
  KC_Inflammatory = c("KC_Activated_Inflamed","KC_Inflammatory"),
  Appendage = c("Epithelial_Stem_KRT15","Appendage_Cycling","SweatDuct","SweatGland","SweatGland_KIT"),
  Stroma = c("Fibroblast","Endothelium","Pericyte_SMC","Melanocyte"),
  MacMono = c("Monocytes","Mac_inflammatory","Mac_M2"),
  Neutrophils = "Neutrophils",
  DC = c("cDC2_LC_mix","Langerhans","MigDC","pDC","Mast_cells"),
  T_B = c("CD4_T_naive_TCM","CD8_T_effector","T_cycling_CTL","T_effector",
          "Treg_effector","Treg_resting","B_cells"),
  NK_gdT = c("NK_cells","Cytotoxic_gdT_NK","gdT_TRDC","gdT_TRGC2"))
MOD_LEVELS <- names(MODS)
GMAP <- setNames(rep(MOD_LEVELS, lengths(MODS)), unlist(MODS))
agg_mod <- function(cc) {
  w <- cc@net$weight
  g <- GMAP[rownames(w)]
  t(rowsum(t(rowsum(w, g)), g))
}
flow_diff <- list()
for (st in stages) {
  if (!all(paste0(st, "_", c("infected","bystander")) %in% names(cc_list))) next
  w_i <- agg_mod(cc_list[[paste0(st, "_infected")]])
  w_b <- agg_mod(cc_list[[paste0(st, "_bystander")]])
  d <- w_i[MOD_LEVELS, MOD_LEVELS] - w_b[MOD_LEVELS, MOD_LEVELS]
  flow_diff[[st]] <- as.data.frame(as.table(d)) %>%
    transmute(source = factor(Var1, levels = MOD_LEVELS),
              target = factor(Var2, levels = MOD_LEVELS), diff = Freq, stage = st)
}
fd <- bind_rows(flow_diff) %>% mutate(stage = factor(stage, levels = stages))
p2 <- ggplot(fd, aes(x = target, y = source, fill = diff)) +
  geom_tile(color = "white") +
  facet_wrap(~ stage, ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Infected -\nBystander") +
  labs(x = "Receiver module", y = "Sender module",
       title = "Differential inter-module communication: infected minus bystander cells",
       subtitle = "Red = stronger in infected; blue = stronger in bystander") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), axis.text.y = element_text(size = 8))
save_figs(p2, "fig22_2_module_flow_diff_infected_vs_bystander", 15, 5.5)
write.csv(fd, file.path(OUT, "fig22_2_module_flow_diff_table.csv"), row.names = FALSE)
cat("完成 fig22_2\n")

## ---- (3) 关键通路 flow 对比 ----
KEY <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II","BAFF","LIGHT")
pw <- bind_rows(lapply(names(cc_list), function(tag) {
  prob <- cc_list[[tag]]@netP$prob
  pw_names <- dimnames(prob)[[3]]
  fl <- data.frame(pathway = pw_names, flow = apply(prob, 3, sum), stringsAsFactors = FALSE)
  parts <- strsplit(tag, "_")[[1]]
  fl$stage <- parts[1]; fl$state <- parts[2]
  fl
}))
write.csv(pw, file.path(RES, "step22_pathway_flow_all.csv"), row.names = FALSE)
p3 <- ggplot(pw %>% filter(pathway %in% KEY), aes(x = pathway, y = flow, fill = state)) +
  geom_col(position = "dodge") +
  facet_wrap(~ stage, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c(infected = "#D95F02", bystander = "grey70")) +
  labs(x = "", y = "Information flow", fill = "",
       title = "Key pathway information flow: infected vs bystander") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_figs(p3, "fig22_3_pathway_flow_infected_vs_bystander", 13, 5)
cat("完成 fig22_3\n")

## ---- (4) LR 表 ----
for (tag in names(cc_list)) {
  df <- subsetCommunication(cc_list[[tag]]) %>% as.data.frame()
  parts <- strsplit(tag, "_")[[1]]
  df$stage <- parts[1]; df$state <- parts[2]
  df$log10_prob <- round(log10(df$prob), 2)
  write.csv(df, file.path(OUT, sprintf("step22_LR_all_%s.csv", tag)), row.names = FALSE)
}
cat("完成 LR 表\n全部完成: fig22_1~3 + 全套表\n")
