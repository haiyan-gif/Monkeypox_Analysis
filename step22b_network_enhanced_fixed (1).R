#!/usr/bin/env Rscript
# ============================================================
# step22b_network_enhanced.R  (在 step22b_windows.R 基础上全面扩展)
# ------------------------------------------------------------
# 环境: micromamba run -p ~/r_cc ~/r_cc/bin/Rscript step22b_network_enhanced.R
# 输入: step22_prep.rds (step22a 产出, tag 形如 "Vesicle_infected")
# 预计: 2-6 小时 (取决于置换检验次数)
#
# 保留原 step22b 输出: fig22_1~3 + step22_LR_all_*.csv + rds
# 新增 (借鉴 CellChat 系列分析脚本, 图+表全覆盖):
#   A. LR 对总表 (all_LR_pairs_combined + 统计表 + 柱状图)
#   B. 信息流 flow 表 + 关键通路对比 (fig22_3) + rankNet 排名图
#   C. 中心性 (computeCentrality + signalingRole_heatmap + 得分表)
#   D. 每阶段 Infected vs Bystander 差异分析 (置换检验+FDR+火山图+Top图)
#   E. 差异互作热图 netVisual_heatmap (阶段间 + 感染vs旁观)
#   F. 阶段特有通路 + 显著通路 LR 气泡图/和弦图
#   G. Infected / Bystander 各自阶段间比较 (热图/火山图/轨迹/模块/和弦)
#   H. 10 大功能模块 (聚合/热图/堆叠柱/差异气泡/模块Circos/模块中心性)
#   I. 高变异 LR 对 (CV top50 热图 + 气泡图)
#   J. 通路x阶段气泡图 + 排名变化表
#   K. 通路相关性网络 (igraph + hub + louvain + graphml)
#   L. Jaccard 相似性模块聚类 (silhouette 选 k 依据; infected/bystander 分别输出;
#      louvain 社区编号; 热图社区注释; 描述性 state 差值表)
# 说明: pheatmap/circlize/openxlsx/ComplexHeatmap 缺失时自动跳过对应图,
#       表格一律额外输出 CSV, 不会丢失。
# ============================================================
# RStudio / Windows: 用 UTF-8 编码打开本文件, 修改下方 BASE 后直接 Source 运行。
# 若六组 step22_cellchat_*.rds 已存在, 只想重跑 L 节, 请改用
# step22L_jaccard_modules_rerun.R, 无需重新建网。
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr); library(igraph)
})
.has    <- function(p) requireNamespace(p, quietly = TRUE)
.has_ph <- .has("pheatmap"); .has_cz <- .has("circlize")
.has_xl <- .has("openxlsx"); .has_ch <- .has("ComplexHeatmap"); .has_rb <- .has("RColorBrewer")
if(!.has_xl)  cat("[提示] 未安装 openxlsx: 表格仅输出 CSV (安装: install.packages('openxlsx'))\n")
if(!.has_ph)  cat("[提示] 未安装 pheatmap: 部分热图跳过\n")
if(!.has_cz)  cat("[提示] 未安装 circlize: circlize 和弦图跳过 (CellChat 自带和弦图不受影响)\n")
if(!.has_ch)  cat("[提示] 未安装 ComplexHeatmap: CellChat 原生热图跳过\n")

BASE <- "E:/mpxv_windows_input_20261021"; RES <- file.path(BASE, "results"); OUT <- file.path(RES, "figure_tables")
SUBDIRS <- c("LR_pairs","diff_pathways","stage_tables","module_tables","variable_LR")
for (d in c(OUT, file.path(OUT,SUBDIRS),
            file.path(RES,c("ranknet","centrality","chords","significant_pathways",
                            "heatmaps","stage_comparison","modules","variable_LR",
                            "networks","volcano")),
            file.path(RES,"modules",c("centrality","centrality_by_pathway"))))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

stages <- c("Vesicle","Pustule","Crust")
states <- c("infected","bystander")
stage_cols  <- c(Vesicle="#FF6347", Pustule="#4169E1", Crust="#DAA520", Normal="#2E8B57")
state_cols  <- c(infected="#D95F02", bystander="grey70")
class_cols  <- c("Inflammatory/Immune"="#E41A1C","Cell Adhesion/ECM"="#377EB8",
                 "Growth/Development"="#4DAF4A","Coagulation/Protease"="#984EA3","Other"="#999999")

`%||%` <- function(a, b) if (is.null(a)) b else a
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
stage_of <- function(tag) strsplit(tag, "_")[[1]][1]
state_of <- function(tag) strsplit(tag, "_")[[1]][2]
tags_of  <- function(st) names(cc_list)[vapply(names(cc_list), state_of, "") == st]

safe_pdf <- function(path, w, h, f) {
  dev_open <- FALSE
  tryCatch({ grDevices::pdf(path, width=w, height=h); dev_open <- TRUE; f() },
    error = function(e) cat("  [跳过]", basename(path), ":", conditionMessage(e), "\n"),
    finally = { if (dev_open) try(grDevices::dev.off(), silent = TRUE) })
}
write_tabs <- function(lst, stub) {   # xlsx(若可用) + 逐 sheet CSV, 双保险
  if (.has_xl) { tryCatch({ openxlsx::write.xlsx(lst, file.path(OUT, paste0(stub, ".xlsx"))); cat("  [xlsx]", stub, "\n") }, silent = TRUE) }
  for (nm in names(lst))
    tryCatch(write.csv(lst[[nm]], file.path(OUT, paste0(stub, "_", nm, ".csv")), row.names = FALSE), silent = TRUE)
}
classify_pathway <- function(pw) {  # 向量化: 可传单个通路或通路向量
  vapply(pw, function(p) {
    u <- toupper(p)
    if (grepl("IFN|IL[0-9]|TNF|MIF|OSM|CHEMERIN|LCK|GALECTIN|PROSTAGLANDIN|CYPA|CD39|ADENOSINE|MHC|SEMA|VCAM|CD46|VISFATIN|CCL|CXCL|BAFF|LIGHT|COMPLEMENT", u)) return("Inflammatory/Immune")
    if (grepl("LAMININ|FN1|THBS|TENASCIN|HSPG|CSPG4|CLDN|DESMOSOME|CDH|NCAM|L1CAM|EPH|PVR|CNTN|COLLAGEN|COL", u)) return("Cell Adhesion/ECM")
    if (grepl("TGF|EGF|EPGN|MK|GRN|ANGPTL|BMP|NOTCH|WNT|SLITRK|RELN|EDA|VEGF|FGF|PDGF|KIT", u)) return("Growth/Development")
    if (grepl("VWF|PAR|MPZ|FLRT|ADGRL", u)) return("Coagulation/Protease")
    "Other"
  }, character(1))
}

## ==================== 核心提取函数 ====================
get_flow <- function(cc) {  # 通路信息流 = apply(netP$prob,3,sum), 同 rankNet 口径
  prob <- cc@netP$prob
  if (is.null(prob) || length(dim(prob)) != 3) return(NULL)
  v <- apply(prob, 3, sum); names(v) <- dimnames(prob)[[3]]
  sort(v, decreasing = TRUE)
}
get_pairmat <- function(cc) {  # LR级长表, 供置换检验配对
  np <- cc@net$prob
  if (is.null(np)) return(NULL)
  dn <- dimnames(np)
  for (i in 1:3) if (is.null(dn[[i]])) dn[[i]] <- paste0("D", i, "_", seq_len(dim(np)[i]))
  dimnames(np) <- dn
  mp <- character(0)
  lrsig <- tryCatch(cc@LR$LRsig, error = function(e) NULL)
  if (!is.null(lrsig) && "pathway_name" %in% colnames(lrsig))
    mp <- setNames(as.character(lrsig$pathway_name), rownames(lrsig))
  df <- as.data.frame.table(np, responseName = "prob", stringsAsFactors = FALSE)
  colnames(df)[1:3] <- c("source","target","interaction")
  df <- df[df$prob > 0, ]
  df$pathway <- unname(mp[df$interaction])
  df[!is.na(df$pathway), c("pathway","interaction","source","target","prob")]
}
perm_p <- function(d, n_perm = 500) {  # 符号翻转置换检验(双侧)
  d <- d[!is.na(d)]
  if (length(d) == 0 || all(d == 0)) return(1)
  t_obs <- mean(d); n <- length(d); cnt <- 0L
  for (i in seq_len(n_perm)) cnt <- cnt + (abs(mean(sample(c(-1,1), n, TRUE) * d)) >= abs(t_obs))
  (1 + cnt) / (n_perm + 1)
}
paired_p <- function(pmA, pmB, pw, n_perm = 500) {
  subA <- pmA[pmA$pathway == pw, ]; subB <- pmB[pmB$pathway == pw, ]
  kA <- paste(subA$interaction, subA$source, subA$target, sep = "\r")
  kB <- paste(subB$interaction, subB$source, subB$target, sep = "\r")
  keys <- union(kA, kB); if (length(keys) == 0) return(1)
  vA <- vB <- numeric(length(keys)); names(vA) <- keys; names(vB) <- keys
  vA[match(kA, keys)] <- subA$prob; vB[match(kB, keys)] <- subB$prob
  perm_p(vA - vB, n_perm)
}
compare_flows <- function(ccA, ccB, nameA, nameB, n_perm = 500, fdr_cut = 0.05) {
  fA <- get_flow(ccA); fB <- get_flow(ccB)
  allpw <- union(names(fA), names(fB))
  vA <- fA[allpw]; vA[is.na(vA)] <- 0
  vB <- fB[allpw]; vB[is.na(vB)] <- 0
  pmA <- get_pairmat(ccA); pmB <- get_pairmat(ccB)
  set.seed(42)
  pv <- vapply(allpw, function(p) tryCatch(paired_p(pmA, pmB, p, n_perm), error = function(e) NA_real_), numeric(1))
  fdr <- p.adjust(pv, "BH")
  lfc <- log2((vB + 1e-6) / (vA + 1e-6))
  dir <- ifelse(!is.na(fdr) & fdr < fdr_cut & lfc > 0, paste0("Up_in_", nameB),
         ifelse(!is.na(fdr) & fdr < fdr_cut & lfc < 0, paste0("Up_in_", nameA), "Shared"))
  df <- data.frame(Pathway = allpw, Flow_A = vA, Flow_B = vB, log2FC = lfc,
                   p_value = pv, FDR = fdr, Direction = dir,
                   Function = classify_pathway(allpw), stringsAsFactors = FALSE)
  df[order(df$p_value), ]
}
extractAllLR_fixed <- function(cc, tag) {  # 全 LR 对提取(借鉴大类分析脚本)
  if (is.null(cc@net) || is.null(cc@net$prob)) return(NULL)
  prob <- cc@net$prob; pval <- cc@net$pval
  dn <- dimnames(prob)
  for (i in 1:3) if (is.null(dn[[i]])) dn[[i]] <- seq_len(dim(prob)[i])
  db <- cc@DB$interaction
  dbu <- if (!is.null(db) && "interaction_name" %in% colnames(db)) {
    u <- db[!duplicated(db$interaction_name), ]; rownames(u) <- u$interaction_name; u } else data.frame()
  nz <- which(prob > 0, arr.ind = TRUE)
  if (nrow(nz) == 0) return(NULL)
  lr <- dn[[3]][nz[,3]]
  lig <- vapply(lr, function(x) if (grepl("_", x)) strsplit(x, "_")[[1]][1] else x, "")
  rec <- vapply(lr, function(x) if (grepl("_", x)) paste(strsplit(x, "_")[[1]][-1], collapse = "_") else NA_character_, "")
  getf <- function(f) if (nrow(dbu) > 0 && f %in% colnames(dbu)) unname(dbu[lr, f]) else rep(NA_character_, length(lr))
  data.frame(source = dn[[1]][nz[,1]], target = dn[[2]][nz[,2]],
             ligand = lig, receptor = rec, ligand.receptor = lr,
             prob = prob[nz], pval = if (!is.null(pval)) pval[nz] else NA,
             pathway_name = getf("pathway_name"), annotation = getf("annotation"),
             evidence = getf("evidence"), tag = tag, stage = stage_of(tag), state = state_of(tag),
             stringsAsFactors = FALSE)
}

## ==================== 0. 建网 (与原 step22b 完全一致) ====================
groups <- readRDS(file.path(RES, "step22_prep.rds"))
cc_list <- list()
for (tag in names(groups)) {
  g <- groups[[tag]]
  cat(sprintf("===== 建网 %s: %d 细胞, %d 类型 =====\n", tag, ncol(g$counts), length(levels(g$meta$cell_type_fine))))
  cc <- tryCatch({
    cc0 <- createCellChat(object = g$counts, meta = g$meta, group.by = "cell_type_fine")
    cc0@DB <- CellChatDB.human
    cc0 <- subsetData(cc0); cc0 <- identifyOverExpressedGenes(cc0)
    cc0 <- identifyOverExpressedInteractions(cc0)
    cc0 <- computeCommunProb(cc0, type = "triMean")
    cc0 <- filterCommunication(cc0, min.cells = 10)
    cc0 <- computeCommunProbPathway(cc0); cc0 <- aggregateNet(cc0)
    cc0 <- netAnalysis_computeCentrality(cc0, slot.name = "netP")
    cc0
  }, error = function(e) { cat("建网失败:", tag, conditionMessage(e), "\n"); NULL })
  if (is.null(cc)) next
  cc_list[[tag]] <- cc
  saveRDS(cc, file.path(RES, sprintf("step22_cellchat_%s.rds", tag)))
  cat("完成:", tag, " 互作数:", sum(cc@net$count), "\n\n")
}
if (length(cc_list) == 0) stop("所有 CellChat 对象构建失败!")
all_tags <- names(cc_list)

## ==================== A. 通讯总量总览 (原 fig22_1) ====================
ov <- bind_rows(lapply(all_tags, function(tag) data.frame(
  stage = stage_of(tag), state = state_of(tag),
  n_cells = ncol(cc_list[[tag]]@data),
  n_interactions = sum(cc_list[[tag]]@net$count),
  total_weight = round(sum(cc_list[[tag]]@net$weight), 3),
  total_prob = round(sum(cc_list[[tag]]@net$prob, na.rm = TRUE), 3))))
write.csv(ov, file.path(RES, "step22_interaction_overview.csv"), row.names = FALSE)
p1 <- ggplot(ov, aes(x = stage, y = n_interactions, fill = state)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = state_cols) +
  labs(x = "", y = "Number of interactions", fill = "",
       title = "Cell-cell communication: infected vs bystander cells") + theme_bw()
save_figs(p1, "fig22_1_interaction_count_infected_vs_bystander", 7, 5.5)
cat("完成 fig22_1\n")

## ==================== A2. LR 对总表 (借鉴大类 LR 合并脚本) ====================
cat("\n===== A2. LR 对总表 =====\n")
lr_list <- lapply(all_tags, function(t) extractAllLR_fixed(cc_list[[t]], t))
lr_list <- lr_list[!vapply(lr_list, is.null, TRUE)]
if (length(lr_list) > 0) {
  all_lr <- bind_rows(lr_list)
  write.csv(all_lr, file.path(OUT, "LR_pairs", "all_LR_pairs_combined.csv"), row.names = FALSE)
  cat("  all_LR_pairs_combined.csv:", nrow(all_lr), "行\n")
  lr_stats <- all_lr %>% dplyr::group_by(stage, state) %>%
    dplyr::summarise(n_LR = n(), mean_prob = round(mean(prob), 4), .groups = "drop") %>%
    dplyr::left_join(ov %>% select(stage, state, n_cells), by = c("stage","state")) %>%
    mutate(LR_per_1k_cells = round(n_LR / n_cells * 1000, 1))
  write.csv(lr_stats, file.path(OUT, "LR_pairs", "lr_pair_statistics.csv"), row.names = FALSE)
  p_lr <- ggplot(lr_stats, aes(x = stage, y = n_LR, fill = state)) +
    geom_col(position = "dodge") + geom_text(aes(label = n_LR), position = position_dodge(0.9), vjust = -0.4, size = 3.5) +
    scale_fill_manual(values = state_cols) +
    labs(x = "", y = "Number of LR pairs", title = "LR pair counts by stage and infection state") + theme_bw()
  save_figs(p_lr, "supp_lr_pair_counts", 7, 5)
  cat("  完成 supp_lr_pair_counts\n")
}

## ==================== B. 模块流差值热图 (原 fig22_2) ====================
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
  w <- cc@net$weight; g <- GMAP[rownames(w)]
  keep <- !is.na(g)
  w <- w[keep, keep, drop = FALSE]; g <- g[keep]
  m <- matrix(0, length(MOD_LEVELS), length(MOD_LEVELS), dimnames = list(MOD_LEVELS, MOD_LEVELS))
  if (nrow(w) == 0) return(m)
  agg <- t(rowsum(t(rowsum(w, g)), g))
  m[rownames(agg), colnames(agg)] <- agg   # 缺失模块补 0
  m
}
flow_diff <- list()
for (st in stages) {
  ti <- paste0(st, "_infected"); tb <- paste0(st, "_bystander")
  if (!all(c(ti, tb) %in% all_tags)) next
  wi <- agg_mod(cc_list[[ti]]); wb <- agg_mod(cc_list[[tb]])
  d <- wi[MOD_LEVELS, MOD_LEVELS] - wb[MOD_LEVELS, MOD_LEVELS]
  flow_diff[[st]] <- as.data.frame(as.table(d)) %>%
    transmute(source = factor(Var1, levels = MOD_LEVELS),
              target = factor(Var2, levels = MOD_LEVELS), diff = Freq, stage = st)
}
fd <- bind_rows(flow_diff) %>% mutate(stage = factor(stage, levels = stages))
p2 <- ggplot(fd, aes(x = target, y = source, fill = diff)) +
  geom_tile(color = "white") + facet_wrap(~ stage, ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Infected -\nBystander") +
  labs(x = "Receiver module", y = "Sender module",
       title = "Differential inter-module communication: infected minus bystander cells",
       subtitle = "Red = stronger in infected; blue = stronger in bystander") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), axis.text.y = element_text(size = 8))
save_figs(p2, "fig22_2_module_flow_diff_infected_vs_bystander", 15, 5.5)
write.csv(fd, file.path(OUT, "fig22_2_module_flow_diff_table.csv"), row.names = FALSE)
cat("完成 fig22_2\n")

## ==================== B2. 通路信息流表 + 关键通路 (原 fig22_3) ====================
pw <- bind_rows(lapply(all_tags, function(tag) {
  fl <- get_flow(cc_list[[tag]])
  if (is.null(fl)) return(NULL)
  data.frame(pathway = names(fl), flow = fl, stage = stage_of(tag), state = state_of(tag), stringsAsFactors = FALSE)
}))
write.csv(pw, file.path(RES, "step22_pathway_flow_all.csv"), row.names = FALSE)
write_tabs(split(pw, pw$state) %>% lapply(as.data.frame), "stage_tables/pathway_flow_by_state")
KEY <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II","BAFF","LIGHT")
p3 <- ggplot(pw %>% dplyr::filter(pathway %in% KEY), aes(x = pathway, y = flow, fill = state)) +
  geom_col(position = "dodge") + facet_wrap(~ stage, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = state_cols) +
  labs(x = "", y = "Information flow", fill = "", title = "Key pathway information flow: infected vs bystander") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_figs(p3, "fig22_3_pathway_flow_infected_vs_bystander", 13, 5)
cat("完成 fig22_3\n")

## ==================== B3. rankNet 信息流排名图 (借鉴阶段比较脚本) ====================
## --- rankNet 自绘版 (覆盖空文件) ---
perm_diff_p <- function(v1, v2, n_perm = 200) {
  d <- v1 - v2; d <- d[!is.na(d)]
  if (length(d) == 0 || all(d == 0)) return(1)
  t_obs <- mean(d); cnt <- 0L
  for (i in seq_len(n_perm)) cnt <- cnt + (abs(mean(sample(c(-1,1), length(d), TRUE) * d)) >= abs(t_obs))
  (1 + cnt) / (n_perm + 1)
}
plot_ranknet <- function(tags, fname, title, top_n = 20, n_perm = 200) {
  tags <- intersect(tags, all_tags); if (length(tags) < 2) return(invisible())
  fl <- lapply(tags, function(t) get_flow(cc_list[[t]]))
  allpw <- unique(unlist(lapply(fl, names)))
  mat <- sapply(fl, function(f) { v <- f[allpw]; v[is.na(v)] <- 0; v }); rownames(mat) <- allpw
  tot <- rowSums(mat)
  show <- names(sort(tot, decreasing = TRUE))[1:min(top_n, length(tot))]
  stars <- vapply(show, function(p) {
    v <- mat[p, ]; i1 <- which.max(v); i2 <- which.min(v)
    if (v[i1] == v[i2]) return("")
    s1 <- tryCatch(as.vector(cc_list[[tags[i1]]]@netP$prob[,,p]), error = function(e) NULL)
    s2 <- tryCatch(as.vector(cc_list[[tags[i2]]]@netP$prob[,,p]), error = function(e) NULL)
    if (is.null(s1) || is.null(s2)) return("")
    pv <- perm_diff_p(s1, s2, n_perm)
    ifelse(pv < 0.001, "***", ifelse(pv < 0.01, "**", ifelse(pv < 0.05, "*", "")))
  }, character(1))
  tag_cols <- setNames(colorRampPalette(c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00"))(length(tags)), tags)
  plotdf <- data.frame(pathway = factor(rep(show, length(tags)), levels = rev(show)),
                       tag = rep(tags, each = length(show)), flow = as.vector(mat[show, ]))
  star_df <- data.frame(pathway = factor(show, levels = rev(show)), tot = tot[show], stars = stars)
  p_st <- ggplot(plotdf, aes(x = pathway, y = flow, fill = tag)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    geom_text(data = star_df, aes(x = pathway, y = tot, label = stars), inherit.aes = FALSE, hjust = -0.2, size = 4) +
    coord_flip() + scale_fill_manual(values = tag_cols, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = paste0(title, " (stacked, top ", length(show), ")"),
         subtitle = "Stars: permutation test, highest vs lowest flow group (*<0.05, **<0.01, ***<0.001)",
         x = NULL, y = "Information flow") +
    theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 12), legend.position = "top")
  p_un <- ggplot(plotdf, aes(x = pathway, y = flow, color = tag, group = tag)) +
    geom_line(linewidth = 0.8, alpha = 0.7) + geom_point(size = 2.5) +
    coord_flip() + scale_color_manual(values = tag_cols, name = NULL) +
    labs(title = paste0(title, " (unstacked, top ", length(show), ")"), x = NULL, y = "Information flow") +
    theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 12), legend.position = "top")
  safe_pdf(file.path(RES, "ranknet", fname), 10, max(6, length(show) * 0.28 + 2), function() { print(p_st); print(p_un) })
  cat("  ranknet/", fname, "\n")
}
plot_ranknet(paste0(stages, "_infected"),  "rankNet_infected_stages.pdf",  "Infected: stage comparison")
plot_ranknet(paste0(stages, "_bystander"), "rankNet_bystander_stages.pdf", "Bystander: stage comparison")
for (st in stages)
  plot_ranknet(paste0(st, "_", states), sprintf("rankNet_%s_Inf_vs_Bys.pdf", st), paste0(st, ": infected vs bystander"))

## --- diff_heatmap 自绘版 (覆盖空文件) ---
plot_diff_heatmap <- function(tagA, tagB, fname) {
  if (!all(c(tagA, tagB) %in% all_tags)) return(invisible())
  ct <- intersect(rownames(cc_list[[tagA]]@net$count), rownames(cc_list[[tagB]]@net$count))
  if (length(ct) < 2) return(invisible())
  plots <- lapply(c("count","weight"), function(measure) {
    d <- cc_list[[tagA]]@net[[measure]][ct, ct] - cc_list[[tagB]]@net[[measure]][ct, ct]
    dd <- as.data.frame(as.table(d)); colnames(dd) <- c("source","target","diff")
    ggplot(dd, aes(x = target, y = source, fill = diff)) + geom_tile(color = "white", linewidth = 0.1) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = paste0(tagA, " -\n", tagB)) +
      labs(title = paste0(tagA, " vs ", tagB, " (", measure, ")"),
           subtitle = "Red = stronger in first group; blue = stronger in second",
           x = "Receiver", y = "Sender") +
      theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7), panel.grid = element_blank())
  })
  safe_pdf(file.path(RES, "heatmaps", fname), 11, 10, function() { print(plots[[1]]); print(plots[[2]]) })
  cat("  heatmaps/", fname, "\n")
}
plot_diff_heatmap("Vesicle_infected", "Pustule_infected", "diff_heatmap_Vesicle_vs_Pustule_infected.pdf")
plot_diff_heatmap("Pustule_infected", "Crust_infected",   "diff_heatmap_Pustule_vs_Crust_infected.pdf")
plot_diff_heatmap("Vesicle_bystander", "Pustule_bystander", "diff_heatmap_Vesicle_vs_Pustule_bystander.pdf")
plot_diff_heatmap("Pustule_bystander", "Crust_bystander",   "diff_heatmap_Pustule_vs_Crust_bystander.pdf")
for (st in stages)
  plot_diff_heatmap(paste0(st, "_infected"), paste0(st, "_bystander"), sprintf("diff_heatmap_%s_Inf_vs_Bys.pdf", st))

## ==================== C. 中心性热图 + 得分表 (借鉴分阶段脚本 7.3.5/7.4) ====================
cat("\n===== C. 中心性分析 =====\n")
centrality_by_module <- function(cc, tag) {  # 按功能模块拆分, 每模块一页, 避免纵坐标过密
  prob <- cc@netP$prob; pws <- dimnames(prob)[[3]]
  cls <- classify_pathway(pws); centr <- cc@netP$centr
  safe_pdf(file.path(RES, "centrality", paste0("centrality_", tag, "_byModule.pdf")),
           14, max(5, length(pws) * 0.06 + 3), function() {
    for (cl in intersect(names(class_cols), unique(cls))) {
      pws_sub <- pws[cls == cl]
      if (length(pws_sub) < 2) next
      cc2 <- cc
      cc2@netP$prob <- prob[,,pws_sub, drop = FALSE]
      cc2@netP$pathways <- pws_sub
      if (!is.null(centr)) cc2@netP$centr <- centr[pws_sub]
      p_out <- netAnalysis_signalingRole_heatmap(cc2, pattern = "outgoing",
        title = paste0(tag, " - ", cl, " (", length(pws_sub), " pw) - Outgoing"))
      p_in  <- netAnalysis_signalingRole_heatmap(cc2, pattern = "incoming",
        title = paste0(tag, " - ", cl, " (", length(pws_sub), " pw) - Incoming"))
      if (.has_ch) { ComplexHeatmap::draw(p_out + p_in) } else { print(p_out); print(p_in) }
    }
  })
  cat("  centrality/", tag, "_byModule.pdf\n")
}
for (tag in all_tags) centrality_by_module(cc_list[[tag]], tag)
cat("  centrality 热图完成\n")
centr_tabs <- lapply(all_tags, function(tag) {
  centr <- cc_list[[tag]]@netP$centr
  if (is.null(centr)) return(NULL)
  data.frame(tag = tag, pathway = names(centr),
             outdeg = vapply(centr, function(x) mean(as.numeric(x$outdeg), na.rm = TRUE), 0),
             indeg  = vapply(centr, function(x) mean(as.numeric(x$indeg),  na.rm = TRUE), 0),
             flowbet = vapply(centr, function(x) mean(as.numeric(x$flowbet), na.rm = TRUE), 0),
             row.names = NULL, stringsAsFactors = FALSE)
})
centr_df <- bind_rows(centr_tabs)
write.csv(centr_df, file.path(RES, "centrality", "centrality_scores.csv"), row.names = FALSE)
cat("  centrality_scores.csv 完成\n")

## ==================== D. 每阶段 Infected vs Bystander 差异分析 (置换检验) ====================
cat("\n===== D. Infected vs Bystander 差异分析 (置换检验 n=500) =====\n")
N_PERM <- 500
diff_ib <- list()
for (st in stages) {
  ti <- paste0(st, "_infected"); tb <- paste0(st, "_bystander")
  if (!all(c(ti, tb) %in% all_tags)) next
  cat("  处理:", st, "\n")
  df <- compare_flows(cc_list[[ti]], cc_list[[tb]], paste0(st, "_Infected"), paste0(st, "_Bystander"), N_PERM)
  diff_ib[[st]] <- df
  write.csv(df, file.path(OUT, "diff_pathways", sprintf("01_diff_pathways_%s.csv", st)), row.names = FALSE)
  write.csv(df[df$FDR < 0.05, ], file.path(OUT, "diff_pathways", sprintf("01_diff_pathways_sig_%s.csv", st)), row.names = FALSE)
  # 效应量分层: 统计显著 ≠ 生物学重要 (Tier1 正文级)
  df$max_flow <- pmax(df$Flow_A, df$Flow_B)
  df$tier <- "NS"
  df$tier[df$FDR < 0.05 & abs(df$log2FC) >= 1 & df$max_flow >= 0.01] <- "Tier1_core"
  df$tier[df$FDR < 0.05 & abs(df$log2FC) >= 1 & df$max_flow <  0.01] <- "Tier2_small_effect"
  df$tier[df$FDR < 0.05 & abs(df$log2FC) <  1] <- "Tier3_weak_foldchange"
  df <- df[order(df$FDR, -abs(df$log2FC)), ]
  write.csv(df, file.path(OUT, "diff_pathways", sprintf("02_diff_pathways_tiered_%s.csv", st)), row.names = FALSE)
  report_core <- df %>% dplyr::filter(FDR < 0.05) %>%
    dplyr::filter(tier == "Tier1_core" | rank(dplyr::desc(max_flow)) <= 10) %>% arrange(dplyr::desc(max_flow))
  write.csv(report_core, file.path(OUT, "diff_pathways", sprintf("03_report_core_%s.csv", st)), row.names = FALSE)
  # 火山图
  df$sig <- "Not significant"
  df$sig[df$FDR < 0.05 & df$log2FC > 0] <- "Up in Infected (FDR<0.05)"
  df$sig[df$FDR < 0.05 & df$log2FC < 0] <- "Up in Bystander (FDR<0.05)"
  df$sig[df$FDR < 0.01 & df$log2FC > 0] <- "Up in Infected (FDR<0.01)"
  df$sig[df$FDR < 0.01 & df$log2FC < 0] <- "Up in Bystander (FDR<0.01)"
  p_vol <- ggplot(df, aes(x = log2FC, y = -log10(p_value + 1e-10), color = sig)) +
    geom_point(alpha = 0.7, size = 2.5) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("Up in Infected (FDR<0.01)" = "#B2182B", "Up in Infected (FDR<0.05)" = "#E41A1C",
      "Up in Bystander (FDR<0.01)" = "#2166AC", "Up in Bystander (FDR<0.05)" = "#2E8B57", "Not significant" = "grey")) +
    labs(x = "log2 Fold Change (Infected / Bystander)", y = "-log10(p-value)",
         title = paste0(st, ": Differential pathways (permutation test)"),
         subtitle = paste0("Significant (FDR<0.05): ", sum(df$FDR < 0.05, na.rm = TRUE), " pathways"), color = NULL) +
    theme_bw(base_size = 12) + theme(plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5), legend.position = "bottom", legend.text = element_text(size = 8))
  ggsave(file.path(RES, "volcano", paste0("volcano_", st, "_Inf_vs_Bys.pdf")), p_vol, width = 10, height = 8)
  # 汇总柱状图 + Top15 条形图
  sd <- data.frame(Category = c("Up in Infected","Up in Bystander","Not significant"),
                   Count = c(sum(df$Direction == paste0("Up_in_", st, "_Infected")),
                             sum(df$Direction == paste0("Up_in_", st, "_Bystander")),
                             sum(df$Direction == "Shared")))
  p_bar <- ggplot(sd, aes(x = Category, y = Count, fill = Category)) + geom_col() +
    geom_text(aes(label = Count), vjust = -0.4, size = 5) +
    scale_fill_manual(values = c("Up in Infected" = "#E41A1C", "Up in Bystander" = "#2E8B57", "Not significant" = "grey")) +
    labs(x = "", y = "Number of pathways", title = paste0(st, ": Differential pathway summary")) +
    theme_bw() + theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(RES, "volcano", paste0("diff_summary_", st, ".pdf")), p_bar, width = 8, height = 6)
  top_df <- df %>% dplyr::filter(FDR < 0.05) %>% arrange(dplyr::desc(abs(log2FC))) %>% slice_head(n = 15)
  if (nrow(top_df) > 0) {
    top_df$Pathway <- factor(top_df$Pathway, levels = top_df$Pathway)
    p_top <- ggplot(top_df, aes(x = Pathway, y = log2FC, fill = Direction)) + geom_col() + coord_flip() +
      scale_fill_manual(values = c("Infected" = "#E41A1C", "Bystander" = "#2E8B57")) +
      labs(x = "", y = "log2 Fold Change", title = paste0(st, ": Top significant pathways")) +
      theme_bw() + theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(RES, "volcano", paste0("top_pathways_", st, ".pdf")), p_top, width = 10, height = 6)
  }
  # 带 flow 气泡大小的分层火山图
  p_vol2 <- ggplot(df, aes(x = log2FC, y = -log10(p_value + 1e-10), size = max_flow, color = tier)) +
    geom_point(alpha = 0.75) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("Tier1_core" = "#B2182B", "Tier2_small_effect" = "#E6AB02",
      "Tier3_weak_foldchange" = "#7570B3", "NS" = "grey80")) +
    scale_size_continuous(range = c(1, 8), name = "Max flow") +
    labs(x = "log2 Fold Change (Infected / Bystander)", y = "-log10(p-value)",
         title = paste0(st, ": Differential pathways (point size = max flow)"),
         subtitle = paste0("Tier1 core: ", sum(df$tier == "Tier1_core"), " | Tier2: ",
           sum(df$tier == "Tier2_small_effect"), " | Tier3: ", sum(df$tier == "Tier3_weak_foldchange")),
         color = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), plot.subtitle = element_text(hjust = 0.5),
          legend.position = "right")
  ggsave(file.path(RES, "volcano", paste0("volcano_tiered_", st, ".pdf")), p_vol2, width = 11, height = 7.5)
  cat("    显著:", sum(df$FDR < 0.05, na.rm = TRUE), " | Tier1:", sum(df$tier == "Tier1_core"), "\n")
}

## ==================== E. 差异互作热图 netVisual_heatmap (借鉴 7.2) ====================
cat("\n===== E. 差异互作热图 =====\n")
plot_diff_heatmap <- function(tagA, tagB, fname) {
  if (!all(c(tagA, tagB) %in% all_tags)) return(invisible())
  merged <- tryCatch(mergeCellChat(list(cc_list[[tagA]], cc_list[[tagB]]),
                                   add.names = c(tagA, tagB), cell.prefix = TRUE), error = function(e) NULL)
  if (is.null(merged)) return(invisible())
  safe_pdf(file.path(RES, "heatmaps", fname), 12, 10, function() {
    print(netVisual_heatmap(merged, comparison = c(1, 2), measure = "count",  title.name = paste0(tagA, " vs ", tagB, " (count)")))
    print(netVisual_heatmap(merged, comparison = c(1, 2), measure = "weight", title.name = paste0(tagA, " vs ", tagB, " (strength)")))
  })
  cat("  heatmaps/", fname, "\n")
}
plot_diff_heatmap("Vesicle_infected", "Pustule_infected", "diff_heatmap_Vesicle_vs_Pustule_infected.pdf")
plot_diff_heatmap("Pustule_infected", "Crust_infected",   "diff_heatmap_Pustule_vs_Crust_infected.pdf")
plot_diff_heatmap("Vesicle_bystander", "Pustule_bystander", "diff_heatmap_Vesicle_vs_Pustule_bystander.pdf")
plot_diff_heatmap("Pustule_bystander", "Crust_bystander",   "diff_heatmap_Pustule_vs_Crust_bystander.pdf")
for (st in stages)
  plot_diff_heatmap(paste0(st, "_infected"), paste0(st, "_bystander"), sprintf("diff_heatmap_%s_Inf_vs_Bys.pdf", st))

## ==================== F. 特有通路 + 显著通路气泡图/和弦图 (借鉴 7/8 节) ====================
cat("\n===== F. 特有/显著通路可视化 =====\n")
plot_lr_bubble <- function(cc, pw_name, tag, outdir, top_n = 30) {  # 显著通路 LR 气泡图
  prob <- cc@net$prob; pval <- cc@net$pval
  if (is.null(prob) || !(pw_name %in% dimnames(cc@netP$prob)[[3]])) return(invisible())
  lrsig <- tryCatch(cc@LR$LRsig, error = function(e) NULL)
  mp <- if (!is.null(lrsig)) setNames(as.character(lrsig$pathway_name), rownames(lrsig)) else character(0)
  lrs <- names(mp)[mp == pw_name]; lrs <- intersect(lrs, dimnames(prob)[[3]])
  if (length(lrs) == 0) return(invisible())
  df <- expand.grid(source = dimnames(prob)[[1]], target = dimnames(prob)[[2]], lr = lrs, stringsAsFactors = FALSE)
  df$prob <- apply(df, 1, function(r) prob[r["source"], r["target"], r["lr"]])
  df <- df[df$prob > 0, ]
  if (nrow(df) == 0) return(invisible())
  df <- df[order(df$prob, decreasing = TRUE), ]
  if (nrow(df) > top_n) df <- df[1:top_n, ]
  df$label <- df$lr
  p <- ggplot(df, aes(x = source, y = reorder(label, prob))) +
    geom_point(aes(size = prob, color = prob), alpha = 0.85) +
    scale_color_gradient(low = "lightblue", high = "darkred", name = "Comm. Prob.") +
    scale_size_continuous(range = c(2, 10), name = "Comm. Prob.") +
    facet_wrap(~ target, scales = "free_y", ncol = 2) +
    labs(x = "Sender cell", y = "Ligand-Receptor pair",
         title = paste0(tag, ": ", pw_name), subtitle = paste0(nrow(df), " LR pairs")) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), axis.text.y = element_text(size = 7),
          strip.text = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(outdir, paste0("LR_bubble_", tag, "_", pw_name, ".pdf")), p,
         width = 14, height = max(6, nrow(df) * 0.22))
}
for (st in stages) {
  if (!st %in% names(diff_ib)) next
  df <- diff_ib[[st]]
  fi <- get_flow(cc_list[[paste0(st, "_infected")]])
  fb <- get_flow(cc_list[[paste0(st, "_bystander")]])
  uni_i <- setdiff(names(fi), names(fb)); uni_b <- setdiff(names(fb), names(fi))
  write.csv(data.frame(Pathway = uni_i), file.path(OUT, "stage_tables", sprintf("unique_infected_%s.csv", st)), row.names = FALSE)
  write.csv(data.frame(Pathway = uni_b), file.path(OUT, "stage_tables", sprintf("unique_bystander_%s.csv", st)), row.names = FALSE)
  cat("  ", st, "特有: infected=", length(uni_i), " bystander=", length(uni_b), "\n")
  for (pwu in uni_i)  # 特有通路和弦图
    safe_pdf(file.path(RES, "chords", sprintf("chord_%s_infected_%s.pdf", st, pwu)), 10, 10, function()
      netVisual_chord_cell(cc_list[[paste0(st, "_infected")]], signaling = pwu, title.name = paste0(st, " infected-specific: ", pwu)))
  for (pwu in uni_b)
    safe_pdf(file.path(RES, "chords", sprintf("chord_%s_bystander_%s.pdf", st, pwu)), 10, 10, function()
      netVisual_chord_cell(cc_list[[paste0(st, "_bystander")]], signaling = pwu, title.name = paste0(st, " bystander-specific: ", pwu)))
  sigp <- df$Pathway[df$FDR < 0.05]  # 显著通路: 两种状态各画气泡图+和弦图
  for (pws in sigp) {
    plot_lr_bubble(cc_list[[paste0(st, "_infected")]],  pws, paste0(st, "_infected"),  file.path(RES, "significant_pathways"))
    plot_lr_bubble(cc_list[[paste0(st, "_bystander")]], pws, paste0(st, "_bystander"), file.path(RES, "significant_pathways"))
    safe_pdf(file.path(RES, "significant_pathways", sprintf("chord_%s_%s.pdf", st, pws)), 10, 10, function()
      netVisual_chord_cell(cc_list[[paste0(st, "_infected")]], signaling = pws, title.name = paste0(st, " infected: ", pws)))
  }
  cat("  ", st, "显著通路 LR 气泡图/和弦图完成\n")
}

## ==================== G. Infected / Bystander 各自阶段间比较 (借鉴感染/非感染阶段脚本) ====================
cat("\n===== G. 阶段间比较 (infected / bystander) =====\n")
stage_pairs <- list(c("Vesicle","Pustule"), c("Pustule","Crust"))
run_state_analysis <- function(state) {
  tags <- paste0(stages, "_", state); tags <- intersect(tags, all_tags)
  if (length(tags) < 2) return(invisible())
  sub <- file.path(RES, "stage_comparison", state); dir.create(sub, showWarnings = FALSE, recursive = TRUE)
  flows <- lapply(tags, function(t) get_flow(cc_list[[t]]))
  allpw <- unique(unlist(lapply(flows, names)))
  mat <- sapply(flows, function(f) { v <- f[allpw]; v[is.na(v)] <- 0; v })
  rownames(mat) <- allpw; colnames(mat) <- gsub(paste0("_", state), "", tags)
  stg <- intersect(stages, colnames(mat))
  write.csv(data.frame(Pathway = allpw, mat, check.names = FALSE), file.path(sub, "01_flow_matrix.csv"), row.names = FALSE)
  # 高变异 Top50 热图 (功能分类注释)
  mz <- t(scale(t(mat))); mz[is.na(mz)] <- 0
  rv <- apply(mz, 1, var); top <- names(sort(rv, decreasing = TRUE))[1:min(50, length(rv))]
  ann <- data.frame(Class = factor(vapply(top, classify_pathway, "")), row.names = top)
  if (.has_ph) safe_pdf(file.path(sub, "04_stage_heatmap_top50.pdf"), 10, max(8, length(top) * 0.18), function()
    pheatmap::pheatmap(mz[top, stg], color = colorRampPalette(c("navy","white","firebrick3"))(100),
      annotation_row = ann, annotation_colors = list(Class = class_cols),
      cluster_rows = TRUE, cluster_cols = FALSE, fontsize_row = 6, fontsize_col = 12,
      main = paste0(toupper(substring(state,1,1)), substring(state,2), ": Top 50 variable pathways")))
  # 功能类别轨迹图
  ldf <- data.frame(Pathway = allpw, mat, check.names = FALSE) %>%
    mutate(Class = vapply(Pathway, classify_pathway, "")) %>%
    tidyr::pivot_longer(cols = all_of(stg), names_to = "Stage", values_to = "Flow") %>%
    dplyr::group_by(Class, Stage) %>% dplyr::summarise(Mean = mean(Flow), SD = sd(Flow), .groups = "drop")
  p_tr <- ggplot(ldf, aes(x = factor(Stage, levels = stg), y = Mean, color = Class, group = Class)) +
    geom_line(linewidth = 1.4) + geom_point(size = 3) +
    geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD, fill = Class), alpha = 0.15, color = NA) +
    scale_color_manual(values = class_cols) + scale_fill_manual(values = class_cols) +
    labs(x = "Stage", y = "Mean information flow", title = paste0(state, ": pathway dynamics by functional class")) +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(sub, "05_trajectory.pdf"), p_tr, width = 10, height = 6)
  # 阶段间差异 (置换检验)
  for (pr in stage_pairs) {
    s1 <- pr[1]; s2 <- pr[2]
    if (!all(c(s1, s2) %in% tags)) next
    d <- compare_flows(cc_list[[s1]], cc_list[[s2]], s1, s2, N_PERM)
    write.csv(d, file.path(sub, sprintf("02_diff_%s_vs_%s.csv", s1, s2)), row.names = FALSE)
    d$sig <- ifelse(d$FDR < 0.05 & d$log2FC > 0, paste0("Up in ", s2),
             ifelse(d$FDR < 0.05 & d$log2FC < 0, paste0("Up in ", s1), "NS"))
    p_v <- ggplot(d, aes(x = log2FC, y = -log10(p_value + 1e-10), color = sig)) + geom_point(alpha = 0.7, size = 2.3) +
      geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
      scale_color_manual(values = c(setNames(c("#E41A1C","#2E8B57"), paste0("Up in ", c(s2, s1))), "NS" = "grey")) +
      labs(x = paste0("log2FC (", s2, "/", s1, ")"), y = "-log10(p)", title = paste0(state, ": ", s1, " vs ", s2)) +
      theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom")
    ggsave(file.path(sub, sprintf("03_volcano_%s_vs_%s.pdf", s1, s2)), p_v, width = 9, height = 7)
  }
  # 阶段特有通路 + 和弦图
  for (i in seq_along(stg)) {
    s <- stg[i]
    oth_tags <- paste0(setdiff(stg, s), "_", state)
    uni <- setdiff(names(flows[[i]]), unique(unlist(lapply(flows[oth_tags], names))))
    write.csv(data.frame(Pathway = uni), file.path(sub, sprintf("08_unique_%s.csv", s)), row.names = FALSE)
    for (pwu in uni)
      safe_pdf(file.path(sub, sprintf("08_chord_%s_%s.pdf", s, pwu)), 10, 10, function()
        netVisual_chord_cell(cc_list[[paste0(s, "_", state)]], signaling = pwu, title.name = paste0(state, " ", s, "-specific: ", pwu)))
  }
  # 模块分析 (相关矩阵 + hclust)
  cm <- cor(t(mz), use = "pairwise.complete.obs"); cm[is.na(cm)] <- 0
  hc <- hclust(as.dist(1 - cm), method = "ward.D2")
  k <- min(4, nrow(cm)); cl <- cutree(hc, k = k)
  mdf <- data.frame(Pathway = names(cl), Module = paste0("Module_", cl), Class = vapply(names(cl), classify_pathway, ""))
  write.csv(mdf, file.path(sub, "06_modules.csv"), row.names = FALSE)
  mo <- order(cl)
  if (.has_ph) safe_pdf(file.path(sub, "06_module_heatmap.pdf"), 12, 10, function()
    pheatmap::pheatmap(cm[mo, mo], color = colorRampPalette(c("blue","white","red"))(50),
      cluster_rows = FALSE, cluster_cols = FALSE, fontsize_row = 5, fontsize_col = 5,
      main = paste0(state, ": pathway correlation modules")))
  mtd <- mdf %>% dplyr::left_join(data.frame(Pathway = allpw, mat, check.names = FALSE), by = "Pathway") %>%
    tidyr::pivot_longer(cols = all_of(stg), names_to = "Stage", values_to = "Flow") %>%
    dplyr::group_by(Module, Stage) %>% dplyr::summarise(Mean = mean(Flow), SD = sd(Flow), .groups = "drop")
  mod_cols <- setNames(c("#E41A1C","#377EB8","#4DAF4A","#984EA3")[1:k], paste0("Module_", 1:k))
  p_m <- ggplot(mtd, aes(x = factor(Stage, levels = stg), y = Mean, color = Module, group = Module)) +
    geom_line(linewidth = 1.4) + geom_point(size = 3) +
    geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD, fill = Module), alpha = 0.15, color = NA) +
    scale_color_manual(values = mod_cols) + scale_fill_manual(values = mod_cols) +
    labs(x = "Stage", y = "Mean information flow", title = paste0(state, ": module activity trajectories")) +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(sub, "07_module_trajectory.pdf"), p_m, width = 10, height = 6)
  # 阶段间 flow 差异和弦图 (circlize)
  if (.has_cz && length(stg) >= 2) {
    cd <- data.frame()
    for (i in seq_along(stg)) for (j in seq_along(stg)) if (i != j) {
      df2 <- data.frame(Pathway = allpw, a = mat[, stg[i]], b = mat[, stg[j]], check.names = FALSE) %>%
        dplyr::filter(a > 0 | b > 0) %>% dplyr::summarise(v = sum(abs(a - b))) %>% pull(v)
      if (df2 > 0) cd <- rbind(cd, data.frame(from = stg[i], to = stg[j], value = df2))
    }
    if (nrow(cd) > 0) {
      sc <- stage_cols[stg]
      safe_pdf(file.path(sub, "09_chord_stage_flow_diff.pdf"), 10, 10, function() {
        circlize::chordDiagram(cd, grid.col = sc, transparency = 0.3,
          directional = 1, direction.type = c("arrows","diffHeight"), diffHeight = -0.04,
          link.arr.type = "big.arrow", annotationTrack = c("grid","axis"),
          preAllocateTracks = list(track.height = 0.1))
        circlize::circos.track(track.index = 1, panel.fun = function(x, y)
          circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1] + 0.5,
            circlize::CELL_META$sector.index, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 1.2, font = 2),
          bg.border = NA)
        title(main = paste0(state, ": pathway flow differences between stages"))
      })
    }
  }
  cat("  stage_comparison/", state, " 完成\n")
}
run_state_analysis("infected")
run_state_analysis("bystander")

## ==================== H. 10 大功能模块 (借鉴模块化脚本) ====================
cat("\n===== H. 10 大功能模块 =====\n")
pathway_modules <- list(
  Innate_Immunity = c("MIF","TNF","IL1","PARs","CypA","COMPLEMENT","GAS6","PROS","CD45","CD46","CD80","VISTA","CEACAM","CD6","LCK","MHC-I"),
  Adaptive_Immunity = c("MHC-II","IFN-II","IL2","IL6","IL16","CD86","CCL","CXCL","CD40","LIGHT","FAS","Trail"),
  Chemotaxis_Leukocyte = c("CCL","CXCL","ICAM","VCAM","SELE","PLAU","KLK","ESAM","SELL","CD34","PECAM","PECAM2","VWF"),
  ECM_Remodeling = c("COLLAGEN","LAMININ","DESMOSOME","MMP","PERIOSTIN","FN1","TENASCIN","FLRT","THBS"),
  Barrier_Junction = c("CLDN","OCLN","JAM","CDH1","CDH5","GAP","NECTIN","CADM","GALECTIN"),
  Angiogenesis_Vascular = c("VEGF","ANGPT","ANGPTL","PDGF","SEMA3"),
  Lipid_Mediators = c("Prostaglandin","12oxoLTB4","12oxoLTB5","CysLTs"),
  Neuro_Epithelial = c("NRG","PTN","MK","CNTN","THY1","RELN","NRXN","Netrin","SLIT","SEMA4","SEMA5","SEMA6","AGRN","EPHA","EPHB","MPZ"),
  Growth_Factors = c("EGF","TGFb","FGF","IGF","IGFBP","HSPG","KIT","EPGN","WNT","ncWNT","ACTIVIN","BMP","NOTCH"),
  Metabolism_Hormone = c("DHEA","Testosterone","Estradiol","RA","VISFATIN","Glutamate","Cholesterol","Desmosterol"))
clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
match_mod <- function(paths) lapply(pathway_modules, function(mp) {
  mc <- clean(mp); paths[clean(paths) %in% mc] })

# 每 tag 聚合模块 -> 长表
mod_rows <- list()
for (tag in all_tags) {
  cc <- cc_list[[tag]]
  if (is.null(cc@netP$prob)) next
  prob <- cc@netP$prob
  cells <- dimnames(prob)[[1]]
  for (mn in names(pathway_modules)) {
    mps <- match_mod(dimnames(prob)[[3]])[[mn]]
    if (length(mps) == 0) { out <- incoming <- rep(0, length(cells)) } else {
      ag <- apply(prob[,,mps, drop = FALSE], c(1,2), sum)
      out <- rowSums(ag); incoming <- colSums(ag)
    }
    mod_rows[[length(mod_rows) + 1]] <- data.frame(tag = tag, stage = stage_of(tag), state = state_of(tag),
      celltype = cells, module = mn, outgoing = out, incoming = incoming, stringsAsFactors = FALSE)
  }
}
mod_df <- bind_rows(mod_rows)
write.csv(mod_df, file.path(OUT, "module_tables", "Modular_Table1_module_all_groups.csv"), row.names = FALSE)

# Fig H1/H2: 全组 outgoing/incoming 模块热图 (模块内 z-score)
plot_module_heatmap <- function(value_col, fname, ttl) {
  dd <- mod_df; dd$val <- dd[[value_col]]
  dd <- dd %>% dplyr::group_by(module) %>% mutate(val = as.numeric(scale(val))) %>% ungroup()
  dd$lab <- factor(paste(dd$state, dd$stage, dd$celltype, sep = "|"),
                   levels = unique(paste(dd$state, dd$stage, dd$celltype, sep = "|")))
  p <- ggplot(dd, aes(x = module, y = lab, fill = val)) + geom_tile(color = "white", linewidth = 0.1) +
    scale_fill_gradient2(low = "navy", mid = "white", high = "red3", midpoint = 0, name = "Z-score") +
    labs(x = "Functional module", y = "state | stage | cell type", title = ttl) +
    theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 6), panel.grid = element_blank())
  ggsave(file.path(RES, "modules", fname), p, width = 11, height = max(8, length(levels(dd$lab)) * 0.09))
}
plot_module_heatmap("outgoing", "Modular_Fig1_Outgoing_Heatmap.pdf", "Modular outgoing communication patterns")
plot_module_heatmap("incoming", "Modular_Fig2_Incoming_Heatmap.pdf", "Modular incoming communication patterns")

# Fig H3/H4: 感染/旁观 阶段堆叠柱
for (s in states) {
  dd <- mod_df %>% dplyr::filter(state == s) %>% dplyr::group_by(stage, module) %>% dplyr::summarise(v = sum(outgoing), .groups = "drop")
  mcols <- setNames(colorRampPalette(if (.has_rb) RColorBrewer::brewer.pal(10, "Paired") else rainbow(10))(10), names(pathway_modules))
  p <- ggplot(dd, aes(x = factor(stage, levels = stages), y = v, fill = module)) +
    geom_col(width = 0.7) + scale_fill_manual(values = mcols) +
    labs(x = "Stage", y = "Aggregate communication strength",
         title = paste0("Module activity in ", s, " cells across stages")) +
    theme_bw(base_size = 13) + theme(legend.position = "right", axis.text.x = element_text(face = "bold"))
  ggsave(file.path(RES, "modules", paste0("Modular_Fig", ifelse(s == "infected", 3, 4), "_", s, "_stacked.pdf")), p, width = 8, height = 6)
  write.csv(dd, file.path(OUT, "module_tables", paste0("Modular_Table", ifelse(s == "infected", 3, 4), "_", s, "_stage.csv")), row.names = FALSE)
}

# Fig H5: 每阶段 infected vs bystander 模块差异气泡图
cmp <- list()
for (st in stages) {
  di <- mod_df %>% dplyr::filter(stage == st, state == "infected") %>% dplyr::group_by(module) %>% dplyr::summarise(vi = sum(outgoing), .groups = "drop")
  db <- mod_df %>% dplyr::filter(stage == st, state == "bystander") %>% dplyr::group_by(module) %>% dplyr::summarise(vb = sum(outgoing), .groups = "drop")
  m <- dplyr::full_join(di, db, by = "module") %>% mutate(across(c(vi, vb), ~replace_na(., 0)),
    Delta = vi - vb, Log2FC = log2((vi + 1) / (vb + 1)), stage = st)
  cmp[[st]] <- m
}
cmp_df <- bind_rows(cmp)
write.csv(cmp_df, file.path(OUT, "module_tables", "Modular_Table2_Infected_vs_Bystander_Diff.csv"), row.names = FALSE)
p5 <- ggplot(cmp_df, aes(x = module, y = factor(stage, levels = stages), size = abs(Delta), color = Delta)) +
  geom_point(alpha = 0.8) +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Delta (Inf-Bys)") +
  scale_size_continuous(range = c(3, 12), name = "|Delta|") +
  labs(x = "Functional module", y = "Stage", title = "Infected vs bystander module activity difference") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(RES, "modules", "Modular_Fig5_Infected_vs_Bystander_Bubble.pdf"), p5, width = 10, height = 5.5)

# Table: outgoing/incoming 明细宽表
out_detail <- mod_df %>% select(celltype, stage, state, module, outgoing) %>%
  tidyr::pivot_wider(names_from = c(stage, state), values_from = outgoing, values_fill = 0)
in_detail  <- mod_df %>% select(celltype, stage, state, module, incoming) %>%
  tidyr::pivot_wider(names_from = c(stage, state), values_from = incoming, values_fill = 0)
write.csv(out_detail, file.path(OUT, "module_tables", "Modular_Table5_Outgoing_Detail.csv"), row.names = FALSE)
write.csv(in_detail,  file.path(OUT, "module_tables", "Modular_Table6_Incoming_Detail.csv"), row.names = FALSE)

# Fig H6: 关键模块 Circos (Pustule_infected: Adaptive/ECM; Crust_infected: Growth)
plot_mod_circos <- function(tag, mn, fname) {
  cc <- cc_list[[tag]]; prob <- cc@netP$prob
  mps <- match_mod(dimnames(prob)[[3]])[[mn]]
  if (length(mps) == 0) return(invisible())
  ag <- apply(prob[,,mps, drop = FALSE], c(1,2), sum)
  ag[ag < quantile(ag[ag > 0], 0.3, na.rm = TRUE)] <- 0
  if (.has_cz && nrow(ag) >= 3) safe_pdf(file.path(RES, "modules", fname), 8, 8, function() {
    cols <- colorRampPalette(rainbow(8))(nrow(ag)); names(cols) <- rownames(ag)
    circlize::chordDiagram(ag, grid.col = cols, transparency = 0.3,
      annotationTrack = c("grid","name"), preAllocateTracks = list(track.height = 0.1))
    title(paste0(mn, " module (", tag, ")"), line = -1)
  })
}
plot_mod_circos("Pustule_infected", "Adaptive_Immunity", "Modular_Fig6a_Circos_Adaptive_Pustule_infected.pdf")
plot_mod_circos("Pustule_infected", "ECM_Remodeling",   "Modular_Fig6b_Circos_ECM_Pustule_infected.pdf")
plot_mod_circos("Crust_infected",   "Growth_Factors",   "Modular_Fig6c_Circos_Growth_Crust_infected.pdf")

# 模块级 / 模块-通路级 centrality 热图
for (tag in all_tags) {
  cc <- cc_list[[tag]]; prob <- cc@netP$prob
  dd <- bind_rows(lapply(names(pathway_modules), function(mn) {
    mps <- match_mod(dimnames(prob)[[3]])[[mn]]
    if (length(mps) == 0) return(NULL)
    ag <- apply(prob[,,mps, drop = FALSE], c(1,2), sum)
    data.frame(celltype = rownames(ag), module = mn, out = rowSums(ag), inx = colSums(ag))
  }))
  if (is.null(dd)) next
  safe_pdf(file.path(RES, "modules", "centrality", paste0("ModCentrality_", tag, "_out.pdf")), 10, 6, function() {
    d2 <- dd %>% mutate(v = as.numeric(scale(out)))
    print(ggplot(d2, aes(x = module, y = celltype, fill = v)) + geom_tile(color = "white") +
      scale_fill_gradient2(low = "navy", mid = "white", high = "red3", midpoint = 0) +
      labs(title = paste0(tag, ": module outgoing centrality"), x = "Module", y = "Cell type") +
      theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  })
  # 模块-通路 centrality (每个模块内部 通路 x 细胞类型)
  for (mn in names(pathway_modules)) {
    mps <- match_mod(dimnames(prob)[[3]])[[mn]]
    if (length(mps) < 2) next
    mat_o <- sapply(mps, function(p) rowSums(prob[,,p, drop = FALSE]))
    dd2 <- as.data.frame(mat_o) %>% mutate(celltype = rownames(.)) %>%
      tidyr::pivot_longer(-celltype, names_to = "pathway", values_to = "v")
    safe_pdf(file.path(RES, "modules", "centrality_by_pathway", paste0(tag, "_", mn, ".pdf")), max(8, length(mps) * 0.5), 5, function() {
      print(ggplot(dd2, aes(x = pathway, y = reorder(celltype, v), fill = v)) + geom_tile(color = "white") +
        scale_fill_gradientn(colors = colorRampPalette(c("white","yellow","orange","red","darkred"))(100)) +
        labs(title = paste0(tag, ": ", mn), x = "Pathway", y = "Cell type") +
        theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)))
    })
  }
}
cat("  模块分析完成\n")

## ==================== I. 高变异 LR 对 (CV top50, 借鉴第 12 节) ====================
cat("\n===== I. 高变异 LR 对 =====\n")
if (exists("all_lr") && nrow(all_lr) > 0) {
  lr_stage <- all_lr %>% dplyr::group_by(ligand.receptor, tag) %>% dplyr::summarise(m = mean(prob), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = tag, values_from = m, values_fill = 0)
  cm <- lr_stage[, all_tags, drop = FALSE]
  lr_stage$cv <- apply(cm, 1, sd) / (rowMeans(cm) + 1e-10)
  top_lr <- lr_stage %>% arrange(dplyr::desc(cv)) %>% slice_head(n = min(50, nrow(lr_stage)))
  write.csv(top_lr, file.path(OUT, "variable_LR", "10_top_variable_LR_pairs.csv"), row.names = FALSE)
  mat <- as.matrix(top_lr[, all_tags]); rownames(mat) <- top_lr$ligand.receptor
  mz <- t(scale(t(mat))); mz[is.na(mz)] <- 0
  if (.has_ph) safe_pdf(file.path(RES, "variable_LR", "10_top_variable_LR_heatmap.pdf"), 10, max(6, nrow(mz) * 0.18), function()
    pheatmap::pheatmap(mz, name = "Z-score", cluster_rows = TRUE, cluster_cols = FALSE,
      fontsize_row = 6, main = "Top variable LR pairs (Z-score)"))
  tl <- top_lr %>% tidyr::pivot_longer(cols = all_of(all_tags), names_to = "tag", values_to = "m") %>%
    mutate(stage = stage_of(tag), state = state_of(tag),
           stage = factor(stage, levels = stages), state = factor(state, levels = states))
  p_b <- ggplot(tl, aes(x = stage, y = reorder(ligand.receptor, cv), size = m, color = m)) +
    geom_point(alpha = 0.8) + scale_color_gradient(low = "lightblue", high = "darkred") +
    scale_size_continuous(range = c(1, 8)) + facet_wrap(~ state, ncol = 2) +
    labs(x = "Stage", y = "LR pair (by CV)", size = "Mean prob", color = "Mean prob",
         title = "Top variable LR pairs across stages") +
    theme_bw() + theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(face = "bold"))
  ggsave(file.path(RES, "variable_LR", "10_top_variable_LR_bubble.pdf"), p_b, width = 12, height = max(8, nrow(top_lr) * 0.12))
  cat("  高变异 LR 完成\n")
}

## ==================== J. 通路 x 阶段气泡图 + 排名变化 (借鉴第 10/11 节) ====================
cat("\n===== J. 通路x阶段气泡图 + 排名变化 =====\n")
for (s in states) {
  dd <- pw %>% dplyr::filter(state == s, flow >= 0.05)
  if (nrow(dd) == 0) next
  p_bu <- ggplot(dd, aes(x = factor(stage, levels = stages), y = reorder(pathway, flow))) +
    geom_point(aes(size = flow, color = flow), alpha = 0.8) +
    scale_color_gradient(low = "lightblue", high = "darkred") + scale_size_continuous(range = c(2, 10)) +
    labs(x = "Stage", y = "Pathway", size = "Information flow", color = "Information flow",
         title = paste0(s, ": pathway activity across stages (flow >= 0.05)")) +
    theme_bw() + theme(axis.text.y = element_text(size = 8))
  ggsave(file.path(RES, "stage_comparison", paste0("08_bubble_pathway_stage_", s, ".pdf")),
         p_bu, width = 10, height = max(8, length(unique(dd$pathway)) * 0.25))
  rk <- pw %>% dplyr::filter(state == s) %>% dplyr::group_by(stage) %>%
    mutate(rank = rank(-flow)) %>% select(pathway, stage, rank) %>%
    tidyr::spread(stage, rank)
  sg <- intersect(stages, colnames(rk))
  for (i in 1:(length(sg) - 1)) for (j in (i + 1):length(sg))
    rk[[paste0("diff_", sg[i], "_vs_", sg[j])]] <- abs(rk[[sg[i]]] - rk[[sg[j]]])
  write.csv(rk, file.path(OUT, "stage_tables", paste0("09_pathway_rank_changes_", s, ".csv")), row.names = FALSE)
}
cat("  完成\n")

## ==================== K. 通路相关性网络 (借鉴深度分析脚本第 3 节) ====================
cat("\n===== K. 通路相关性网络 (infected) =====\n")
tags_i <- paste0(stages, "_infected"); tags_i <- intersect(tags_i, all_tags)
if (length(tags_i) >= 2) {
  fl <- lapply(tags_i, function(t) get_flow(cc_list[[t]]))
  allpw <- unique(unlist(lapply(fl, names)))
  fm <- sapply(fl, function(f) { v <- f[allpw]; v[is.na(v)] <- 0; v })
  colnames(fm) <- gsub("_infected", "", tags_i)
  fmz <- t(scale(t(fm))); fmz[is.na(fmz)] <- 0
  cor_m <- cor(t(fmz), method = "spearman"); cor_m[is.na(cor_m)] <- 0
  thr <- 0.6
  cf <- cor_m; cf[abs(cf) < thr] <- 0; diag(cf) <- 0
  g <- graph_from_adjacency_matrix(cf, mode = "undirected", weighted = TRUE, diag = FALSE)
  g <- delete.vertices(g, degree(g) == 0)
  cat("  网络: 节点", vcount(g), " 边", ecount(g), " 密度", round(edge_density(g), 3), "\n")
  V(g)$hub <- tryCatch(as.numeric(igraph::hub_score(g, weights = abs(E(g)$weight))$vector), error = function(e) rep(NA, vcount(g)))
  bt <- tryCatch(as.numeric(igraph::betweenness(g, weights = abs(E(g)$weight))), error = function(e) rep(NA, vcount(g)))
  nodes <- data.frame(id = V(g)$name, hub = V(g)$hub, betweenness = bt, stringsAsFactors = FALSE) %>%
    arrange(dplyr::desc(hub))
  edges <- as.data.frame(as_edgelist(g, names = TRUE)); colnames(edges) <- c("source","target")
  edges$weight <- E(g)$weight; edges$sign <- ifelse(edges$weight > 0, "positive", "negative")
  write.csv(nodes, file.path(RES, "networks", "pathway_network_nodes.csv"), row.names = FALSE)
  write.csv(edges, file.path(RES, "networks", "pathway_network_edges.csv"), row.names = FALSE)
  tryCatch(igraph::write_graph(g, file.path(RES, "networks", "pathway_network.graphml"), format = "graphml"), silent = TRUE)
  write.csv(slice_head(nodes, n = 10), file.path(RES, "networks", "top_hub_pathways.csv"), row.names = FALSE)
  lay <- tryCatch(layout_with_fr(g, weights = abs(E(g)$weight), niter = 1000), error = function(e) layout_with_fr(g))
  safe_pdf(file.path(RES, "networks", "pathway_network.pdf"), 14, 12, function() {
    par(mar = c(1,1,1,1))
    hs <- V(g)$hub; hs[is.na(hs)] <- 0
    vs <- 5 + (hs - min(hs)) / (max(hs) - min(hs) + 0.001) * 15
    plot(g, vertex.size = vs, vertex.label.cex = 0.6, vertex.label.dist = 0.5,
         edge.width = abs(E(g)$weight) * 5, layout = lay,
         edge.color = ifelse(E(g)$weight > 0, "#D73027", "#4575B4"),
         main = "Pathway correlation network (infected, |r| > 0.6)")
    legend("bottomright", legend = c("Positive","Negative"), col = c("#D73027","#4575B4"), lwd = 3, cex = 0.8, bty = "n")
  })
  # louvain 社区
  tryCatch({
    com <- cluster_louvain(g, weights = abs(E(g)$weight))
    write.csv(data.frame(Pathway = V(g)$name, community = as.numeric(membership(com))),
              file.path(RES, "networks", "network_communities.csv"), row.names = FALSE)
    cat("  louvain 社区数:", length(com), "\n")
  }, silent = TRUE)
}

## ==================== L. Jaccard 模块聚类 (infected + bystander) ====================
cat("\n===== L. Jaccard 模块聚类 =====\n")
## 方法学说明:
##   1) 模块成员只由 CellChatDB 中通路的配体/受体基因集 Jaccard 相似性决定, 与 state 无关;
##      k 默认仍为 4, 同时输出 k=2..8 的平均 silhouette, 供方法学复核。
##   2) 为比较两种感染状态, 通路全集取 infected 和 bystander 三期网络通路的并集;
##      每个模块分别输出 infected/bystander 的热图、轨迹和相关网络。
##   3) 模块内网络补充 louvain 社区检测; 热图行注释条和行顺序均标记这些社区。
##      community=0 表示该通路未进入 |r|>=0.7 的网络(孤立点), 不是一个生物学社区。
##      社区编号仅在当前“模块 x state”内有效; 不同 state 独立检测, 编号不强行对应。
##   4) z-score 在各 state 内部按通路跨三期计算, 适合看该状态内的相对动态;
##      infected-bystander 表为原始 flow 的描述性差值/log2FC, 不作为显著性检验。
##      infected vs bystander 的统计显著性仍以 D 节置换检验 + FDR 为准。
K_JACCARD  <- 4                 ## 参考 jaccard_k_silhouette.csv 调整; 不自动改 k, 保证结果可复现
COR_METHOD <- "pearson"        ## 与既有 Module_* 输出一致; n=3 时相关仅作定性分组
COR_CUT    <- 0.7

db <- CellChatDB.human$interaction
cplx <- CellChatDB.human$complex
expand_genes <- function(x) {
  if (x %in% rownames(cplx)) { g <- as.character(cplx[x, ]); g[!is.na(g) & g != ""] } else x
}
pw_gs <- tapply(seq_len(nrow(db)), db$pathway_name, function(ii)
  unique(unlist(lapply(ii, function(i) c(db$ligand[i], expand_genes(db$receptor[i]))))))

## 通路全集: 两种 state 均纳入, 保证后续 infected/bystander 使用同一套模块定义
allpw_net <- unique(unlist(lapply(all_tags, function(t) names(get_flow(cc_list[[t]])))))
allpw_net <- allpw_net[!is.na(allpw_net)]
jac <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) 0 else length(intersect(a, b)) / length(union(a, b))
}
n <- length(allpw_net)
jm <- matrix(0, n, n, dimnames = list(allpw_net, allpw_net))
for (i in 1:n) for (j in 1:n) if (i < j) {
  v <- jac(pw_gs[[allpw_net[i]]] %||% allpw_net[i], pw_gs[[allpw_net[j]]] %||% allpw_net[j])
  jm[i, j] <- v; jm[j, i] <- v
}
dm <- 1 - jm; dm[is.na(dm)] <- 1; diag(dm) <- 0
hcj <- hclust(as.dist(dm), method = "ward.D2")

## k 的依据: 不依赖 cluster 包, 直接由距离矩阵计算平均 silhouette
silhouette_base <- function(dmat, cl) {
  m <- as.matrix(dmat); nn <- length(cl); s <- numeric(nn)
  for (i in seq_len(nn)) {
    same <- which(cl == cl[i] & seq_len(nn) != i)
    if (length(same) == 0) { s[i] <- 0; next }
    a <- mean(m[i, same])
    other <- setdiff(unique(cl), cl[i])
    b <- if (length(other)) min(vapply(other, function(cc) mean(m[i, cl == cc]), numeric(1))) else 0
    s[i] <- if (max(a, b) == 0) 0 else (b - a) / max(a, b)
  }
  s
}
k_eval <- data.frame()
for (kk in 2:max(2, min(8, n - 1))) {
  clk <- cutree(hcj, k = kk)
  k_eval <- rbind(k_eval, data.frame(k = kk,
    mean_silhouette = mean(silhouette_base(dm, clk)),
    min_cluster_size = min(table(clk)), max_cluster_size = max(table(clk))))
}
write.csv(k_eval, file.path(RES, "networks", "jaccard_k_silhouette.csv"), row.names = FALSE)
k_suggest <- k_eval$k[which.max(k_eval$mean_silhouette)]
cat("  silhouette 建议 k=", k_suggest, "; 本次使用 k=", K_JACCARD, "\n", sep = "")
safe_pdf(file.path(RES, "networks", "jaccard_k_silhouette.pdf"), 7, 5, function() {
  par(mar = c(4.5, 4.5, 3, 1))
  plot(k_eval$k, k_eval$mean_silhouette, type = "b", pch = 19,
       xlab = "Number of Jaccard modules (k)", ylab = "Mean silhouette width",
       main = "Jaccard module number assessment")
  abline(v = K_JACCARD, lty = 2, col = "grey50")
})

cl <- cutree(hcj, k = K_JACCARD)
mem <- data.frame(Pathway = names(cl), Module = paste0("Module_", cl), stringsAsFactors = FALSE)
mem$Class <- vapply(mem$Pathway, classify_pathway, "")
write.csv(mem, file.path(RES, "networks", "jaccard_module_membership.csv"), row.names = FALSE)
if (.has_ph && max(jm) > 0) safe_pdf(file.path(RES, "networks", "jaccard_similarity_heatmap.pdf"), 14, 14, function() {
  o <- order(cl)
  ann <- data.frame(Cluster = factor(cl[o]), row.names = names(cl)[o])
  pheatmap::pheatmap(jm[o, o], color = colorRampPalette(c("white", "lightblue", "darkblue"))(50),
    breaks = seq(0, max(jm), length.out = 51),
    cluster_rows = FALSE, cluster_cols = FALSE, annotation_row = ann,
    fontsize_row = 6, fontsize_col = 6, main = "Pathway Jaccard similarity (clustered)")
}) else cat("  [跳过] Jaccard 热图: pheatmap 不可用或相似度矩阵全零\n")

## 每个 state 的 pathway x stage 原始 flow 矩阵和 state 内 z-score 矩阵
get_stage_flow_mat <- function(state) {
  tags <- intersect(paste0(stages, "_", state), all_tags)
  fm <- vapply(tags, function(t) {
    f <- get_flow(cc_list[[t]]); v <- f[allpw_net]; v[is.na(v)] <- 0; unname(v)
  }, numeric(length(allpw_net)))
  rownames(fm) <- allpw_net
  colnames(fm) <- gsub(paste0("_", state), "", tags)
  fm[, intersect(stages, colnames(fm)), drop = FALSE]
}
states_run <- states[vapply(states, function(s) any(paste0(stages, "_", s) %in% all_tags), logical(1))]
flow_raw <- lapply(states_run, get_stage_flow_mat); names(flow_raw) <- states_run
flow_z <- lapply(flow_raw, function(fm) {
  z <- t(scale(t(fm))); z[is.na(z)] <- 0; z
})

## 统一输出原始 flow 长表, 避免将两个 state 各自计算的 z-score 直接作强弱比较
flow_long <- bind_rows(lapply(states_run, function(s) {
  data.frame(Pathway = allpw_net, Module = mem$Module, Class = mem$Class,
             state = s, flow_raw[[s]], check.names = FALSE, row.names = NULL)
}))
write.csv(flow_long, file.path(RES, "networks", "jaccard_module_flow_by_state.csv"), row.names = FALSE)

## 描述性差值: 正数表示 infected 更高; 显著性请看 diff_pathways/01~03 表
if (all(c("infected", "bystander") %in% names(flow_raw))) {
  common_st <- intersect(colnames(flow_raw$infected), colnames(flow_raw$bystander))
  cmp <- data.frame(Pathway = allpw_net, Module = mem$Module, Class = mem$Class, row.names = NULL)
  for (st in common_st) {
    vi <- flow_raw$infected[allpw_net, st]; vb <- flow_raw$bystander[allpw_net, st]
    cmp[[paste0(st, "_delta")]] <- vi - vb
    cmp[[paste0(st, "_log2FC")]] <- log2((vi + 1e-6) / (vb + 1e-6))
  }
  write.csv(cmp, file.path(RES, "networks", "jaccard_module_infected_minus_bystander.csv"), row.names = FALSE)
}

community_cols <- function(lev) {
  lev <- as.character(lev); out <- character(length(lev)); names(out) <- lev
  out[lev == "0"] <- "grey80"
  if (any(lev != "0")) out[lev != "0"] <- grDevices::hcl.colors(sum(lev != "0"), "Dark 3")
  out
}

## 每模块 x 每 state: louvain 网络 -> 热图社区注释 -> 轨迹 -> 网络图
community_log <- list()
for (mn in unique(mem$Module)) {
  pws <- mem$Pathway[mem$Module == mn]
  if (length(pws) < 3) next
  subd <- file.path(RES, "networks", "jaccard_modules")
  dir.create(subd, showWarnings = FALSE, recursive = TRUE)

  for (s in states_run) {
    mat <- flow_z[[s]][pws, , drop = FALSE]; mat[is.na(mat)] <- 0
    if (ncol(mat) < 2) next

    ## 先做相关网络和 louvain, 热图与网络图共用同一份 community 编号
    cm <- cor(t(mat), method = COR_METHOD, use = "pairwise.complete.obs"); cm[is.na(cm)] <- 0
    cfl <- cm; cfl[abs(cfl) < COR_CUT] <- 0; diag(cfl) <- 0
    gm <- graph_from_adjacency_matrix(cfl, mode = "undirected", weighted = TRUE, diag = FALSE)
    gm <- delete.vertices(gm, degree(gm) == 0)
    comm <- rep(0, length(pws)); names(comm) <- pws
    if (vcount(gm) > 2) {
      lou <- cluster_louvain(gm, weights = abs(E(gm)$weight))
      comm[V(gm)$name] <- as.numeric(membership(lou))
      hubv <- tryCatch(as.numeric(hub_score(gm, weights = abs(E(gm)$weight))$vector),
                       error = function(e) rep(0.5, vcount(gm)))
      nd <- data.frame(id = V(gm)$name,
                       Class = mem$Class[match(V(gm)$name, mem$Pathway)],
                       community = as.numeric(membership(lou)), hub = hubv) %>%
        arrange(dplyr::desc(hub))
      nd$Class[is.na(nd$Class)] <- "Other"
      ed <- as.data.frame(as_edgelist(gm, names = TRUE)); colnames(ed) <- c("source", "target")
      ed$correlation <- E(gm)$weight; ed$sign <- ifelse(ed$correlation > 0, "positive", "negative")
      write.csv(nd, file.path(subd, paste0(mn, "_network_nodes_", s, ".csv")), row.names = FALSE)
      write.csv(ed, file.path(subd, paste0(mn, "_network_edges_", s, ".csv")), row.names = FALSE)
      write.csv(slice_head(nd, n = min(10, nrow(nd))),
                file.path(subd, paste0(mn, "_top_hubs_", s, ".csv")), row.names = FALSE)
    }
    community_log[[length(community_log) + 1]] <- data.frame(
      Pathway = pws, Module = mn, state = s, community = comm[pws],
      in_network = pws %in% V(gm)$name, row.names = NULL)

    ## 行顺序: 大社区在前, 社区内部沿用 z-score 的层次聚类顺序
    rs <- hclust(dist(mat)); hc_order <- rownames(mat)[rs$order]
    lev <- names(sort(table(comm), decreasing = TRUE))
    ord <- unlist(lapply(lev, function(cc) hc_order[comm[hc_order] == cc]))
    ccols <- community_cols(lev)
    ann <- data.frame(Community = factor(comm[ord], levels = lev), row.names = ord)
    ttl <- paste0(mn, " (", s, ", ", length(pws), " pathways): row strip = louvain community")

    if (.has_ph) {
      safe_pdf(file.path(subd, paste0(mn, "_heatmap_", s, ".pdf")), 10,
               max(7, length(pws) * 0.18), function() {
        print(pheatmap::pheatmap(mat[ord, , drop = FALSE],
          color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
          annotation_row = ann, annotation_colors = list(Community = ccols),
          cluster_rows = FALSE, cluster_cols = FALSE,
          fontsize_row = 5, fontsize_col = 11, main = ttl))
      })
    } else {
      ## 无 pheatmap 回退: 行名按 community 着色, 并加图例
      safe_pdf(file.path(subd, paste0(mn, "_heatmap_", s, ".pdf")), 10,
               max(7, length(pws) * 0.18), function() {
        par(mar = c(4, 8, 4, 2))
        image(t(mat[ord, , drop = FALSE]),
              col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
              xaxt = "n", yaxt = "n", main = ttl)
        axis(1, at = seq(0, 1, length.out = ncol(mat)), labels = colnames(mat), las = 2)
        for (ii in seq_along(ord))
          mtext(ord[ii], side = 2, at = seq(0, 1, length.out = length(ord))[ii],
                las = 2, cex = 0.45, line = 0.5, col = ccols[as.character(comm[ord[ii]])])
        legend("topright", legend = paste("Community", lev), fill = ccols, cex = 0.65, bty = "n")
      })
    }

    ## 轨迹: 与原脚本一致, 表示该 state 内各类通路的平均 z-score 动态
    ltd <- data.frame(Pathway = pws, mat, check.names = FALSE) %>%
      mutate(Class = mem$Class[match(pws, mem$Pathway)]) %>%
      tidyr::pivot_longer(cols = -c(Pathway, Class), names_to = "Stage", values_to = "z") %>%
      dplyr::group_by(Class, Stage) %>% dplyr::summarise(Mean = mean(z), SD = sd(z), .groups = "drop")
    p_tj <- ggplot(ltd, aes(x = factor(Stage, levels = stages), y = Mean, color = Class, group = Class)) +
      geom_line(linewidth = 1.4) + geom_point(size = 3) +
      geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD, fill = Class), alpha = 0.15, color = NA) +
      scale_color_manual(values = class_cols) + scale_fill_manual(values = class_cols) +
      labs(x = "Stage", y = "z-score", title = paste0(mn, " trajectory (", s, ", ", length(pws), " pathways)")) +
      theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(subd, paste0(mn, "_trajectory_", s, ".pdf")), p_tj, width = 9, height = 6)

    ## 网络图: 填色仍为功能 Class, 外框颜色为 louvain community (与热图注释一致)
    if (vcount(gm) > 2) {
      lay <- tryCatch(layout_with_fr(gm, weights = abs(E(gm)$weight), niter = 1000),
                      error = function(e) layout_with_fr(gm))
      safe_pdf(file.path(subd, paste0(mn, "_network_", s, ".pdf")), 16, 14, function() {
        par(mar = c(2, 2, 4, 2))
        hr <- range(hubv); vsz <- if (hr[2] > hr[1]) 5 + (hubv - hr[1]) / (hr[2] - hr[1]) * 18 else 10
        plot(gm, vertex.size = vsz, vertex.label.cex = 0.5, vertex.label.dist = 0.4,
             vertex.color = class_cols[nd$Class[match(V(gm)$name, nd$id)]],
             vertex.frame.color = ccols[as.character(comm[V(gm)$name])],
             edge.width = abs(E(gm)$weight) * 4, layout = lay,
             edge.color = ifelse(E(gm)$weight > 0, "#D73027", "#4575B4"),
             main = paste0(mn, " (", s, "): correlation network (|r| >= ", COR_CUT,
                           "); frame = louvain community"))
        legend("topleft", legend = names(class_cols), fill = class_cols, title = "Class", cex = 0.8, bty = "n")
        legend("topright", legend = paste("Community", lev), fill = ccols, title = "Community", cex = 0.7, bty = "n")
        legend("bottomright", legend = c("Positive", "Negative"), col = c("#D73027", "#4575B4"),
               lwd = 3, cex = 0.8, bty = "n")
      })
    }
  }
}
comm_df <- bind_rows(community_log)
write.csv(comm_df, file.path(RES, "networks", "jaccard_module_network_communities.csv"), row.names = FALSE)
cat("  Jaccard 聚类完成: silhouette + 两种 state 模块动态 + louvain 社区注释\n")

## ==================== 完成清单 ====================
cat("\nstep22b_network_enhanced DONE\n")
