#!/usr/bin/env Rscript
# ============================================================
# step22: 感染 vs 旁观 分期 CellChat (双因素: stage x infection_state)
#   回答: 感染细胞与旁观细胞的通讯程序有何不同?
#   分组: Vesicle/Pustule/Crust x infected/bystander = 6 组网络
#         (Normal 无感染细胞, 仅 bystander 基线)
#   注意: Vesicle 感染细胞少(~500), 该组网络会稀疏, min.cells=10 过滤
# 环境: micromamba run -p ~/r_cc Rscript step22_cellchat_infected_bystander.R
# 预计: 40-80分钟 (瓶颈是 computeCommunProb x6)
# 环境: 需优先加载旧版 Matrix 1.5.4 (Rlib_old), 绕开 Matrix>=1.6 与 CellChat 的兼容bug
# ============================================================
.libPaths(c("~/Rlib_old", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(dplyr); library(ggplot2); library(tidyr)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Vesicle","Pustule","Crust")
states <- c("infected","bystander")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
## 旧版对象 graph 矩阵缺行名, 先清除
obj@graphs$RNA_nn <- NULL
obj@graphs$RNA_snn <- NULL
obj <- subset(obj, subset = use_in_analysis & stage %in% stages)
obj$stage <- factor(as.character(obj$stage), levels = stages)
DefaultAssay(obj) <- "RNA"
obj$state <- ifelse(obj$infected_final, "infected", "bystander")

## 降采样: 每 stage x state x cell_type <= 1500
set.seed(42)
md <- obj@meta.data
md$cell_id <- rownames(md)
keep <- md %>% group_by(stage, state, cell_type_fine) %>%
  slice_sample(n = 1500) %>% ungroup() %>% pull(cell_id)
obj <- subset(obj, cells = keep)

## ---- 逐组建网 ----
cc_list <- list()
for (st in stages) {
  for (state in states) {
    tag <- paste0(st, "_", state)
    cells <- colnames(obj)[obj$stage == st & obj$state == state]
    if (length(cells) < 200) { cat("跳过(细胞过少):", tag, length(cells), "\n"); next }
    sub <- subset(obj, cells = cells)
    sub <- NormalizeData(sub, verbose = FALSE)
    ## 过滤细胞数 <10 的类型: 稀疏组会让 computeCommunProb 聚合崩溃
    ok_types <- names(which(table(sub$cell_type_fine) >= 10))
    sub <- subset(sub, subset = cell_type_fine %in% ok_types)
    sub$cell_type_fine <- factor(as.character(sub$cell_type_fine), levels = ok_types)  ## 重设factor, levels=保留类型, 防空组
    if (ncol(sub) < 200 || length(ok_types) < 5) {
      cat("跳过(过滤后过少):", tag, ncol(sub), "细胞", length(ok_types), "类型\n"); next
    }
    cat(sprintf("===== 建网 %s: %d 细胞, %d 类型 =====\n", tag, ncol(sub), length(ok_types)))
    cc <- tryCatch({
      cc0 <- createCellChat(object = GetAssayData(sub, layer = "counts", assay = "RNA"),
                            meta = sub@meta.data, group.by = "cell_type_fine")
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
}

## ---- (1) 通讯总量对比: infected vs bystander ----
ov <- bind_rows(lapply(names(cc_list), function(tag) {
  cc <- cc_list[[tag]]
  parts <- strsplit(tag, "_")[[1]]
  data.frame(stage = parts[1], state = parts[2],
             n_interactions = sum(cc@net$count),
             total_weight = round(sum(cc@net$weight), 3))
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

## ---- (2) 模块流差值热图 (infected - bystander) ----
MODS <- list(
  KC_Basal = c("KC_Basal_KRT15","KC_Basal_KRT17","KC_Basal_Activated"),
  KC_Spinous = c("KC_Spinous","KC_Spinous_Activated","KC_Granular","KC_Cycling"),
  KC_Inflammatory = c("KC_Activated_Inflamed","KC_Inflammatory"),
  Appendage = c("Epithelial_Stem_KRT15","Appendage_Cycling","SweatDuct","SweatGland","SweatGland_KIT"),
  Stroma = c("Fibroblast","Endothelium","Pericyte_SMC","Melanocyte"),
  MacMono = c("Monocytes","Mac_inflammatory","Mac_M2"),
  Neutrophils = "Neutrophils",
  DC = c("cDC2_LC_mix","Langerhans","Mast_cells"),
  T_B = c("CD4_T","CD8_T","Treg","B_cells"),
  NK_gdT = c("NK_cells","gdT"))
MOD_LEVELS <- names(MODS)
GMAP <- setNames(rep(MOD_LEVELS, lengths(MODS)), unlist(MODS))

agg_mod <- function(cc) {
  w <- cc@net$weight
  g <- GMAP[rownames(w)]
  t(rowsum(t(rowsum(w, g)), g))
}
flow_diff <- list()
for (st in stages) {
  if (!all(paste0(st, "_", states) %in% names(cc_list))) next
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
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       name = "Infected -\nBystander") +
  labs(x = "Receiver module", y = "Sender module",
       title = "Differential inter-module communication: infected minus bystander cells",
       subtitle = "Red = stronger in infected; blue = stronger in bystander") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8))
save_figs(p2, "fig22_2_module_flow_diff_infected_vs_bystander", 15, 5.5)
write.csv(fd, file.path(OUT, "fig22_2_module_flow_diff_table.csv"), row.names = FALSE)
cat("完成 fig22_2\n")

## ---- (3) 关键通路 flow 对比 ----
KEY <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II","BAFF","LIGHT")
pw <- bind_rows(lapply(names(cc_list), function(tag) {
  cc <- cc_list[[tag]]
  prob <- cc@netP$prob
  pw_names <- dimnames(prob)[[3]]
  fl <- data.frame(pathway = pw_names, flow = apply(prob, 3, sum), stringsAsFactors = FALSE)
  parts <- strsplit(tag, "_")[[1]]
  fl$stage <- parts[1]; fl$state <- parts[2]
  fl
}))
pw_key <- pw %>% filter(pathway %in% KEY)
write.csv(pw, file.path(RES, "step22_pathway_flow_all.csv"), row.names = FALSE)
p3 <- ggplot(pw_key, aes(x = pathway, y = flow, fill = state)) +
  geom_col(position = "dodge") +
  facet_wrap(~ stage, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c(infected = "#D95F02", bystander = "grey70")) +
  labs(x = "", y = "Information flow", fill = "",
       title = "Key pathway information flow: infected vs bystander") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_figs(p3, "fig22_3_pathway_flow_infected_vs_bystander", 13, 5)
cat("完成 fig22_3\n")

## ---- (4) LR 表: 每期 infected vs bystander 全量 ----
for (st in stages) {
  for (state in states) {
    tag <- paste0(st, "_", state)
    if (!tag %in% names(cc_list)) next
    df <- subsetCommunication(cc_list[[tag]]) %>% as.data.frame()
    df$stage <- st; df$state <- state
    df$log10_prob <- round(log10(df$prob), 2)
    write.csv(df, file.path(OUT, sprintf("step22_LR_all_%s.csv", tag)), row.names = FALSE)
  }
  cat("完成 LR 表:", st, "\n")
}
cat("\n全部完成: fig22_1~3 + step22_*.csv\n")
