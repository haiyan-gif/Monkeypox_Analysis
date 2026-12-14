#!/usr/bin/env Rscript
# ============================================================
# step24_Module1_dynamic_heatmaps.R
# 将 Module 1 按 infected 的峰值时期拆成:
#   Vesicle_high / Pustule_high / Crust_high / Flat_or_unchanged
# bystander 使用同一分组和同一行顺序, 便于直接对照。
#
# 主图: 每组按 infected 最大原始 flow 选代表通路, 并强制纳入指定重点通路;
#       行注释同时显示功能 Class 和峰值时期 D 节差异检验结果。
# 附图: 每组全部通路, 不再使用一张 149 行的长热图。
# 另输出: 按动态组计算的 infected/bystander 平均轨迹, 适合与精简热图组成主图。
#
# 输入:
#   results/networks/jaccard_module_membership.csv
#   results/networks/jaccard_module_flow_by_state.csv
#   results/figure_tables/diff_pathways/01_diff_pathways_{stage}.csv (可选, 用于差异注释)
# 不需要 CellChat rds, 不需要重新建网。
# RStudio / Windows: UTF-8 打开, 确认 BASE 后 Source。
# ============================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr)
})
if (!requireNamespace("pheatmap", quietly = TRUE) ||
    !requireNamespace("gridExtra", quietly = TRUE))
  stop("请先安装: install.packages(c('pheatmap','gridExtra'))")

BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "networks", "jaccard_modules", "dynamic_panels")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MODULE <- "Module_1"
stages <- c("Vesicle", "Pustule", "Crust")
states <- c("infected", "bystander")
EPS <- 1e-6
N_MAIN <- c(Vesicle_high = 15, Pustule_high = 20, Crust_high = 15)
PRIORITY <- data.frame(
  stage = c(rep("Pustule", 6), rep("Crust", 4)),
  Pathway = c("IFN-II", "IL4", "ESAM", "IL6", "OSM", "CCL",
              "CSF3", "RANKL", "APJ", "CXCL"), stringsAsFactors = FALSE)

group_levels <- c("Vesicle_high", "Pustule_high", "Crust_high", "Flat_or_unchanged")
group_cols <- c(Vesicle_high = "#377EB8", Pustule_high = "#E41A1C",
                Crust_high = "#4DAF4A", Flat_or_unchanged = "grey75")
class_cols <- c("Inflammatory/Immune" = "#E41A1C", "Cell Adhesion/ECM" = "#377EB8",
                "Growth/Development" = "#4DAF4A", "Coagulation/Protease" = "#984EA3",
                "Other" = "#999999")
d_cols <- c(Tier1_up_infected = "#B2182B", Tier1_up_bystander = "#2166AC",
            Other_FDR_significant = "#F4A582", NS_or_not_tested = "grey90")

safe_pdf <- function(path, w, h, f) {
  dev_open <- FALSE
  tryCatch({ grDevices::pdf(path, width = w, height = h); dev_open <- TRUE; f() },
    error = function(e) cat("[图跳过]", basename(path), ":", conditionMessage(e), "\n"),
    finally = { if (dev_open) try(grDevices::dev.off(), silent = TRUE) })
}
z_rows <- function(m) {
  z <- t(scale(t(m))); z[is.na(z)] <- 0; z
}

mem <- read.csv(file.path(RES, "networks", "jaccard_module_membership.csv"),
                stringsAsFactors = FALSE) %>% filter(Module == MODULE)
fl <- read.csv(file.path(RES, "networks", "jaccard_module_flow_by_state.csv"),
               stringsAsFactors = FALSE, check.names = FALSE) %>%
  filter(Module == MODULE, Pathway %in% mem$Pathway)
if (nrow(mem) == 0 || nrow(fl) == 0) stop("未找到 Module 1 成员或 flow 表")

## 通路顺序固定为模块成员表; 构建两种 state 的原始 flow 和 z-score 矩阵
pws <- mem$Pathway
raw <- list(); zm <- list()
for (s in states) {
  d <- fl %>% filter(state == s)
  m <- as.matrix(d[match(pws, d$Pathway), stages, drop = FALSE])
  rownames(m) <- pws; colnames(m) <- stages
  m[is.na(m)] <- 0
  raw[[s]] <- m; zm[[s]] <- z_rows(m)
}

## 分组只由 infected 峰值时期决定; 同一分组应用于 bystander
zi <- zm$infected
amp <- apply(zi, 1, function(x) max(x) - min(x))
peak_stage <- stages[apply(zi, 1, which.max)]
dynamic_group <- ifelse(amp == 0, "Flat_or_unchanged", paste0(peak_stage, "_high"))
dynamic_group <- factor(dynamic_group, levels = group_levels)
assign <- data.frame(Pathway = pws, Class = mem$Class[match(pws, mem$Pathway)],
                     dynamic_group = dynamic_group, peak_stage = peak_stage,
                     Vesicle_z_infected = zi[, "Vesicle"],
                     Pustule_z_infected = zi[, "Pustule"],
                     Crust_z_infected = zi[, "Crust"],
                     max_flow_infected = apply(raw$infected, 1, max),
                     max_flow_bystander = apply(raw$bystander, 1, max),
                     stringsAsFactors = FALSE)

## 主图入选规则: 每组原始 flow 最高 N 条 + 落在该组的指定重点通路
assign$main_figure <- FALSE
assign$selection_reason <- ""
for (g in names(N_MAIN)) {
  idx <- which(assign$dynamic_group == g)
  top <- idx[order(assign$max_flow_infected[idx], decreasing = TRUE)][seq_len(min(N_MAIN[[g]], length(idx)))]
  assign$main_figure[top] <- TRUE
  assign$selection_reason[top] <- "top_infected_flow"
}
prio_hit <- which(paste(assign$peak_stage, assign$Pathway) %in% paste(PRIORITY$stage, PRIORITY$Pathway))
assign$main_figure[prio_hit] <- TRUE
assign$selection_reason[prio_hit] <- ifelse(assign$selection_reason[prio_hit] == "",
                                            "priority_pathway",
                                            paste(assign$selection_reason[prio_hit], "priority_pathway", sep = "+"))

## 读取峰值时期的 D 节结果, 重算 log2FC=infected/bystander 并注释到行
get_d_annotation <- function(stage) {
  f <- file.path(RES, "figure_tables", "diff_pathways", paste0("01_diff_pathways_", stage, ".csv"))
  if (!file.exists(f)) return(data.frame(Pathway = character(), D_test = character(), peak_FDR = numeric(), peak_log2FC_Inf_vs_Bys = numeric()))
  d <- read.csv(f, stringsAsFactors = FALSE)
  lfc <- log2((d$Flow_A + EPS) / (d$Flow_B + EPS))  ## Flow_A=infected, Flow_B=bystander
  mf <- pmax(d$Flow_A, d$Flow_B)
  d$D_test <- ifelse(is.na(d$FDR), "NS_or_not_tested",
              ifelse(d$FDR >= 0.05, "NS_or_not_tested",
              ifelse(lfc >= 1 & mf >= 0.01, "Tier1_up_infected",
              ifelse(lfc <= -1 & mf >= 0.01, "Tier1_up_bystander", "Other_FDR_significant"))))
  d$peak_FDR <- d$FDR; d$peak_log2FC_Inf_vs_Bys <- lfc
  d[, c("Pathway", "D_test", "peak_FDR", "peak_log2FC_Inf_vs_Bys")]
}
d_ann <- bind_rows(lapply(stages, get_d_annotation), .id = "stage_id") %>%
  mutate(peak_stage = stages[as.integer(stage_id)]) %>%
  select(peak_stage, Pathway, D_test, peak_FDR, peak_log2FC_Inf_vs_Bys)
assign <- assign %>% left_join(d_ann, by = c("peak_stage", "Pathway"))
assign$D_test[is.na(assign$D_test)] <- "NS_or_not_tested"
write.csv(assign, file.path(OUT, "01_Module1_dynamic_assignments.csv"), row.names = FALSE)
## 用 base R 统计, 避免不同 dplyr/rlang 版本下 count(.drop=) 的兼容问题
assign$Class <- as.character(unlist(assign$Class))
assign$dynamic_group <- factor(as.character(assign$dynamic_group), levels = group_levels)
class_counts <- as.data.frame(table(dynamic_group = assign$dynamic_group,
                                    Class = assign$Class, useNA = "ifany"),
                              stringsAsFactors = FALSE)
colnames(class_counts)[colnames(class_counts) == "Freq"] <- "n"
write.csv(class_counts, file.path(OUT, "02_dynamic_group_class_counts.csv"), row.names = FALSE)

## 每个动态组输出一张 infected/bystander 并排热图; main=TRUE 为精简主图版本
plot_group <- function(g, main = FALSE) {
  aa <- assign %>% filter(dynamic_group == g)
  if (main) aa <- aa %>% filter(main_figure)
  if (nrow(aa) < 2) return(invisible())
  pw <- aa$Pathway
  ## 行内排序仍由 infected 动态决定, 两个 state 共用
  ord <- rownames(zi[pw, , drop = FALSE])[hclust(dist(zi[pw, , drop = FALSE]))$order]
  aa <- aa[match(ord, aa$Pathway), ]
  ann <- data.frame(Class = factor(aa$Class, levels = names(class_cols)),
                    D_test = factor(aa$D_test, levels = names(d_cols)), row.names = ord)
  ann_colors <- list(Class = class_cols, D_test = d_cols)
  br <- seq(-1.2, 1.2, length.out = 51)
  co <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50)
  fontsize <- if (main) 6.5 else 5
  common <- list(color = co, breaks = br, cluster_rows = FALSE, cluster_cols = FALSE,
                 fontsize_row = fontsize, fontsize_col = 11,
                 border_color = NA, legend = main)
  h1 <- do.call(pheatmap::pheatmap, c(list(mat = zm$infected[ord, , drop = FALSE],
    annotation_row = ann, annotation_colors = ann_colors, silent = TRUE, show_rownames = TRUE,
    main = paste0("Infected | ", g, if (main) " | representatives" else " | all")), common))
  h2 <- do.call(pheatmap::pheatmap, c(list(mat = zm$bystander[ord, , drop = FALSE],
    silent = TRUE, show_rownames = FALSE,
    main = paste0("Bystander | same pathways and order")), common))
  tag <- paste0(g, if (main) "_main" else "_full")
  fig_height <- max(3.8, nrow(aa) * (if (main) 0.30 else 0.20) + 2.5)
  safe_pdf(file.path(OUT, paste0(tag, ".pdf")), 12, fig_height, function() {
    gridExtra::grid.arrange(h1, h2, ncol = 2,
      top = paste0(MODULE, " | row z-score within each state; D_test at infected peak stage"))
  })
}
for (g in group_levels) {
  plot_group(g, main = FALSE)
  if (g != "Flat_or_unchanged") plot_group(g, main = TRUE)
}

## 动态组轨迹: 比按功能 Class 平均更直接对应三分结论; ribbon 为组内 SE
traj <- bind_rows(lapply(states, function(s) {
  z <- zm[[s]]
  bind_rows(lapply(stages, function(st) data.frame(
    Pathway = pws, state = s, Stage = st, z = z[, st], stringsAsFactors = FALSE)))
})) %>% left_join(assign %>% select(Pathway, dynamic_group), by = "Pathway") %>%
  filter(dynamic_group != "Flat_or_unchanged") %>%
  group_by(dynamic_group, state, Stage) %>%
  summarise(Mean = mean(z), SE = sd(z) / sqrt(n()), .groups = "drop")
traj$Stage <- factor(traj$Stage, levels = stages)
p_traj <- ggplot(traj, aes(x = Stage, y = Mean, color = dynamic_group, group = dynamic_group)) +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_ribbon(aes(ymin = Mean - SE, ymax = Mean + SE, fill = dynamic_group), alpha = 0.16, color = NA) +
  geom_line(linewidth = 1.2) + geom_point(size = 2.5) +
  facet_wrap(~ state) +
  scale_color_manual(values = group_cols, name = "Infected-defined pattern") +
  scale_fill_manual(values = group_cols, name = "Infected-defined pattern") +
  labs(x = NULL, y = "Mean row z-score (+/- SE)",
       title = paste0(MODULE, ": temporal patterns in infected and bystander cells"),
       subtitle = "Groups defined by infected peak stage; z-score calculated separately within each state") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "Module1_dynamic_group_trajectories.pdf"), p_traj, width = 10, height = 5.5)

cat("\n完成:", OUT, "\n")
cat("主图候选: *_main.pdf + Module1_dynamic_group_trajectories.pdf\n")
cat("附图候选: *_full.pdf; 分组与主图入选规则见 01_Module1_dynamic_assignments.csv\n")
