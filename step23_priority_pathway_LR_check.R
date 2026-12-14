#!/usr/bin/env Rscript
# ============================================================
# step23_priority_pathway_LR_check.R
# 目的:
#   1) 汇总 D 节 03_report_core_*.csv, 筛选 FDR<0.05, |log2FC|>=1, max_flow>=0.01;
#   2) 核查重点通路: Pustule[IFN-II, IL4, ESAM, IL6, OSM, CCL],
#                     Crust  [CSF3, RANKL, APJ, CXCL];
#   3) 每期自动加入 max_flow 最高的前 TOP_N_PER_STAGE 个 Tier1 通路;
#   4) 对选中的 pathway x stage 输出发送/接收细胞强度、LR 气泡图和可选和弦图。
#
# 输入(均已由 step22b_network_enhanced 产生, 无需重新建网):
#   results/figure_tables/diff_pathways/01_diff_pathways_{stage}.csv
#   results/figure_tables/diff_pathways/03_report_core_{stage}.csv
#   results/step22_cellchat_{stage}_{state}.rds
#
# RStudio / Windows: 用 UTF-8 打开, 确认 BASE 和参数后直接 Source。
# ============================================================
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr)
})

BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "priority_pathways")
FIG  <- file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

stages <- c("Vesicle", "Pustule", "Crust")
states <- c("infected", "bystander")
TOP_N_PER_STAGE <- 5       ## 除指定重点外, 每期最多再画 5 个 Tier1 高通量通路
MAX_LR_PAIRS    <- 15      ## 每个 state 气泡图最多显示的 LR 对
MAX_CELL_TYPES  <- 10      ## 发送/接收图各保留的最多细胞类型
MAKE_CHORD      <- TRUE    ## FALSE 可跳过和弦图, 加快速度
DRAW_NONSIG     <- TRUE    ## TRUE: 重点通路即使不显著也画图, 便于对照; 表内标明显著性
EPS <- 1e-6

safe_pdf <- function(path, w, h, f) {
  dev_open <- FALSE
  tryCatch({ grDevices::pdf(path, width = w, height = h); dev_open <- TRUE; f() },
    error = function(e) cat("  [图跳过]", basename(path), ":", conditionMessage(e), "\n"),
    finally = { if (dev_open) try(grDevices::dev.off(), silent = TRUE) })
}

## D 节 compare_flows(ccA=infected, ccB=bystander):
##   Flow_A = infected, Flow_B = bystander, 原 log2FC = log2(B/A)。
## 这里统一重算为 infected/bystander, 避免沿用火山图标签时把方向读反。
recalc_diff <- function(df, stage) {
  df$stage <- stage
  df$Flow_infected  <- df$Flow_A
  df$Flow_bystander <- df$Flow_B
  df$delta_Inf_minus_Bys <- df$Flow_A - df$Flow_B
  df$log2FC_Inf_vs_Bys <- log2((df$Flow_A + EPS) / (df$Flow_B + EPS))
  df$max_flow <- pmax(df$Flow_A, df$Flow_B)
  df$higher_in <- ifelse(df$delta_Inf_minus_Bys > 0, "infected",
                  ifelse(df$delta_Inf_minus_Bys < 0, "bystander", "equal"))
  df$Tier1_recheck <- !is.na(df$FDR) & df$FDR < 0.05 &
    abs(df$log2FC_Inf_vs_Bys) >= 1 & df$max_flow >= 0.01
  df
}
read_stage_table <- function(stage, prefix) {
  f <- file.path(RES, "figure_tables", "diff_pathways",
                 sprintf("%s_%s.csv", prefix, stage))
  if (!file.exists(f)) return(NULL)
  recalc_diff(read.csv(f, stringsAsFactors = FALSE, check.names = FALSE), stage)
}

all01 <- bind_rows(lapply(stages, read_stage_table, prefix = "01_diff_pathways"))
all03 <- bind_rows(lapply(stages, read_stage_table, prefix = "03_report_core"))
if (nrow(all01) == 0 && nrow(all03) == 0)
  stop("未找到 D 节 01/03 差异表, 请检查 BASE 或先运行 step22b_network_enhanced")
diff_all <- if (nrow(all01) > 0) all01 else all03

## 01: 全量 Tier1 复核筛选; 03: 原 report_core 的复核筛选
if (nrow(all01) > 0) {
  tier1 <- all01 %>% filter(Tier1_recheck) %>%
    arrange(stage, desc(max_flow), desc(abs(log2FC_Inf_vs_Bys)))
} else {
  tier1 <- all03 %>% filter(Tier1_recheck) %>%
    arrange(stage, desc(max_flow), desc(abs(log2FC_Inf_vs_Bys)))
}
write.csv(tier1, file.path(OUT, "01_Tier1_all_stages_rechecked.csv"), row.names = FALSE)
if (nrow(all03) > 0)
  write.csv(all03 %>% filter(Tier1_recheck),
            file.path(OUT, "01b_report_core_Tier1_rechecked.csv"), row.names = FALSE)

## 重点通路证据表: 不预设它们一定显著, 显著/不显著/未检出均明确标出
priority <- data.frame(
  stage = c(rep("Pustule", 6), rep("Crust", 4)),
  Pathway = c("IFN-II", "IL4", "ESAM", "IL6", "OSM", "CCL",
              "CSF3", "RANKL", "APJ", "CXCL"),
  priority_set = c(rep("Pustule_inflammatory", 6), rep("Crust_repair", 4)),
  stringsAsFactors = FALSE)
priority_evidence <- priority %>%
  left_join(diff_all, by = c("stage", "Pathway")) %>%
  mutate(evidence = case_when(
    is.na(FDR) ~ "not_found_in_01_table",
    FDR >= 0.05 ~ "not_significant",
    Tier1_recheck ~ "Tier1_core",
    TRUE ~ "significant_but_not_Tier1"))
write.csv(priority_evidence, file.path(OUT, "02_priority_pathway_evidence.csv"), row.names = FALSE)
cat("重点通路证据:\n")
print(priority_evidence %>% select(stage, Pathway, Flow_infected, Flow_bystander,
                                   log2FC_Inf_vs_Bys, FDR, evidence))

## 选择作图对象: 指定重点 + 每期 Tier1 max_flow Top N
auto_top <- tier1 %>% group_by(stage) %>% slice_head(n = TOP_N_PER_STAGE) %>% ungroup() %>%
  transmute(stage, Pathway, reason = "auto_Tier1_top_flow")
prio_plot <- priority %>% transmute(stage, Pathway, reason = priority_set)
selected <- bind_rows(prio_plot, auto_top) %>% distinct(stage, Pathway, .keep_all = TRUE)
if (!DRAW_NONSIG) {
  selected <- selected %>% semi_join(tier1, by = c("stage", "Pathway"))
}
selected <- selected %>% left_join(
  diff_all %>% select(stage, Pathway, FDR, log2FC_Inf_vs_Bys, higher_in, Tier1_recheck),
  by = c("stage", "Pathway"))
write.csv(selected, file.path(OUT, "03_selected_for_plot.csv"), row.names = FALSE)

## 读取已有 CellChat 对象
cc_list <- list()
for (st in stages) for (state in states) {
  tag <- paste0(st, "_", state)
  f <- file.path(RES, sprintf("step22_cellchat_%s.rds", tag))
  if (file.exists(f)) cc_list[[tag]] <- readRDS(f) else cat("[缺少]", f, "\n")
}
if (length(cc_list) == 0) stop("没有可用的 CellChat rds")

## 获取 pathway 级 sender/receiver 强度 (netP 口径, 与 information flow 一致)
get_pathway_sr <- function(cc, pw, stage, state) {
  if (is.null(cc@netP$prob) || !(pw %in% dimnames(cc@netP$prob)[[3]])) return(NULL)
  m <- cc@netP$prob[, , pw, drop = FALSE][, , 1]
  data.frame(stage = stage, state = state, Pathway = pw,
             celltype = rownames(m), outgoing = rowSums(m), incoming = colSums(m),
             row.names = NULL, stringsAsFactors = FALSE)
}

## 获取该通路的 LR 级 source-target 贡献表
get_pathway_lr <- function(cc, pw, stage, state) {
  prob <- cc@net$prob
  if (is.null(prob) || is.null(cc@netP$prob) || !(pw %in% dimnames(cc@netP$prob)[[3]])) return(NULL)
  lrsig <- tryCatch(cc@LR$LRsig, error = function(e) NULL)
  if (is.null(lrsig) || !("pathway_name" %in% colnames(lrsig))) return(NULL)
  lrs <- rownames(lrsig)[lrsig$pathway_name == pw]
  lrs <- intersect(lrs, dimnames(prob)[[3]])
  if (length(lrs) == 0) return(NULL)
  a <- prob[, , lrs, drop = FALSE]
  df <- as.data.frame.table(a, responseName = "prob", stringsAsFactors = FALSE)
  colnames(df)[1:3] <- c("source", "target", "ligand.receptor")
  if (!is.null(cc@net$pval)) {
    ap <- cc@net$pval[, , lrs, drop = FALSE]
    dp <- as.data.frame.table(ap, responseName = "pval", stringsAsFactors = FALSE)
    df$pval <- dp$pval   ## prob/pval 维度及 as.data.frame.table 展开顺序一致
  } else df$pval <- NA_real_
  df <- df[df$prob > 0, , drop = FALSE]
  df$stage <- stage; df$state <- state; df$Pathway <- pw
  df[, c("stage", "state", "Pathway", "source", "target", "ligand.receptor", "prob", "pval")]
}

sr_all <- list(); lr_all <- list()
for (i in seq_len(nrow(selected))) {
  st <- selected$stage[i]; pw <- selected$Pathway[i]
  cat(sprintf("\n===== %s / %s =====\n", st, pw))
  sr <- bind_rows(lapply(states, function(state) {
    tag <- paste0(st, "_", state)
    if (tag %in% names(cc_list)) get_pathway_sr(cc_list[[tag]], pw, st, state)
  }))
  lr <- bind_rows(lapply(states, function(state) {
    tag <- paste0(st, "_", state)
    if (tag %in% names(cc_list)) get_pathway_lr(cc_list[[tag]], pw, st, state)
  }))
  if (nrow(sr) == 0) { cat("  两种 state 均未在 netP 中检测到该通路, 跳过\n"); next }
  sr_all[[length(sr_all) + 1]] <- sr
  if (nrow(lr) > 0) lr_all[[length(lr_all) + 1]] <- lr

  ev <- selected[i, ]
  ev_txt <- sprintf("FDR=%s; log2FC(Inf/Bys)=%s",
                    ifelse(is.na(ev$FDR), "NA", format(ev$FDR, digits = 3)),
                    ifelse(is.na(ev$log2FC_Inf_vs_Bys), "NA", round(ev$log2FC_Inf_vs_Bys, 2)))
  figname <- file.path(FIG, sprintf("%s_%s_summary.pdf", st, gsub("[^A-Za-z0-9.-]", "_", pw)))

  safe_pdf(figname, 13, 9, function() {
    ## 第 1 页: 发送与接收强度, 两个 state 并排比较绝对 netP 强度
    sr_top <- sr %>% group_by(state) %>%
      mutate(total = outgoing + incoming) %>%
      arrange(desc(total)) %>% slice_head(n = MAX_CELL_TYPES) %>% ungroup()
    cells_keep <- unique(sr_top$celltype)
    dd <- sr %>% filter(celltype %in% cells_keep) %>%
      select(celltype, state, outgoing, incoming) %>%
      pivot_longer(cols = c(outgoing, incoming), names_to = "role", values_to = "strength")
    p_sr <- ggplot(dd, aes(x = reorder(celltype, strength, sum), y = strength, fill = state)) +
      geom_col(position = "dodge") + coord_flip() + facet_wrap(~ role, scales = "free_y") +
      scale_fill_manual(values = c(infected = "#D95F02", bystander = "grey70")) +
      labs(x = NULL, y = "Pathway communication strength (netP)",
           title = paste0(st, " / ", pw, ": sender and receiver cells"), subtitle = ev_txt) +
      theme_bw(base_size = 11) + theme(legend.position = "bottom")
    print(p_sr)

    ## 第 2~3 页: 每 state 一张 LR 气泡图; x=发送细胞, 分面=接收细胞
    for (state in states) {
      d0 <- lr[lr$state == state, , drop = FALSE]
      if (nrow(d0) == 0) next
      top_lr <- d0 %>% group_by(ligand.receptor) %>% summarise(v = sum(prob), .groups = "drop") %>%
        arrange(desc(v)) %>% slice_head(n = MAX_LR_PAIRS) %>% pull(ligand.receptor)
      top_s <- d0 %>% group_by(source) %>% summarise(v = sum(prob), .groups = "drop") %>%
        arrange(desc(v)) %>% slice_head(n = 8) %>% pull(source)
      top_t <- d0 %>% group_by(target) %>% summarise(v = sum(prob), .groups = "drop") %>%
        arrange(desc(v)) %>% slice_head(n = 6) %>% pull(target)
      d1 <- d0 %>% filter(ligand.receptor %in% top_lr, source %in% top_s, target %in% top_t)
      p_lr <- ggplot(d1, aes(x = source, y = reorder(ligand.receptor, prob, sum))) +
        geom_point(aes(size = prob, color = prob), alpha = 0.85) +
        scale_color_gradient(low = "lightblue", high = "darkred", name = "Comm. prob.") +
        scale_size_continuous(range = c(1, 9), name = "Comm. prob.") +
        facet_wrap(~ target, scales = "free_y", ncol = 3) +
        labs(x = "Sender cell", y = "Ligand-Receptor pair",
             title = paste0(st, " / ", pw, " / ", state, ": top LR routes"),
             subtitle = "Facet = receiver cell; top routes by summed probability") +
        theme_bw(base_size = 10) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
              axis.text.y = element_text(size = 7), strip.text = element_text(size = 8))
      print(p_lr)
    }

    ## 后续页: CellChat 和弦图, 用于直接查看细胞群间连接
    if (MAKE_CHORD) for (state in states) {
      tag <- paste0(st, "_", state)
      if (tag %in% names(cc_list) && pw %in% dimnames(cc_list[[tag]]@netP$prob)[[3]]) {
        tryCatch(netVisual_chord_cell(cc_list[[tag]], signaling = pw,
                 title.name = paste0(st, " / ", pw, " / ", state)),
                 error = function(e) cat("  [和弦图跳过]", tag, conditionMessage(e), "\n"))
      }
    }
  })
}
if (length(sr_all) > 0)
  write.csv(bind_rows(sr_all), file.path(OUT, "04_sender_receiver_strength.csv"), row.names = FALSE)
if (length(lr_all) > 0)
  write.csv(bind_rows(lr_all), file.path(OUT, "05_LR_pair_contributions.csv"), row.names = FALSE)
cat("\n完成。结果目录:", OUT, "\n")
cat("阅读顺序: 02_priority_pathway_evidence.csv -> 各 summary.pdf 第1页 sender/receiver -> 后续 LR 气泡图/和弦图\n")
