#!/usr/bin/env Rscript
# ============================================================
# step25_mainFigure_temporal_communication.R
# 主图: 感染状态相关的通讯时序重排
#   A. COLLAGEN/DESMOSOME/MIF/LAMININ/APP 原始 information flow 跨期轨迹
#   B. COLLAGEN 重点对照 + 各期 D 节 FDR 和 log2FC(infected/bystander)
#   C. Crust 期 COLLAGEN/MIF 的主要 sender/receiver 细胞类型
#
# 输入:
#   results/step22_pathway_flow_all.csv
#   results/figure_tables/diff_pathways/01_diff_pathways_{stage}.csv
#   results/step22_cellchat_Crust_{infected|bystander}.rds
# 不需要重新建网。RStudio/Windows: UTF-8 打开, 确认 BASE 后 Source。
# ============================================================
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr); library(patchwork)
})
BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "main_figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

stages <- c("Vesicle", "Pustule", "Crust")
states <- c("infected", "bystander")
key_pathways <- c("COLLAGEN", "DESMOSOME", "MIF", "LAMININ", "APP")
state_cols <- c(infected = "#D95F02", bystander = "grey55")
EPS <- 1e-6

## ---------- 读取原始 flow, 未检出的 state x stage 组合补 0 ----------
flow <- read.csv(file.path(RES, "step22_pathway_flow_all.csv"), stringsAsFactors = FALSE)
flowA <- expand.grid(pathway = key_pathways, stage = stages, state = states,
                     stringsAsFactors = FALSE) %>%
  left_join(flow, by = c("pathway", "stage", "state")) %>%
  mutate(flow = ifelse(is.na(flow), 0, flow),
         stage = factor(stage, levels = stages),
         pathway = factor(pathway, levels = key_pathways))
write.csv(flowA, file.path(OUT, "MainFig_A_key_pathway_flow.csv"), row.names = FALSE)

pA <- ggplot(flowA, aes(x = stage, y = flow, color = state, group = state)) +
  geom_line(linewidth = 1.15) + geom_point(size = 2.7) +
  facet_wrap(~ pathway, ncol = 5, scales = "free_y") +
  scale_color_manual(values = state_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
  labs(x = NULL, y = "Information flow",
       title = "Key pathway dynamics across lesion stages",
       subtitle = "Raw CellChat pathway-level information flow; no row scaling") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 35, hjust = 1))

## ---------- B: COLLAGEN 原始 flow + 同期 D 节统计 ----------
read_d_collagen <- function(st) {
  f <- file.path(RES, "figure_tables", "diff_pathways", paste0("01_diff_pathways_", st, ".csv"))
  if (!file.exists(f)) return(data.frame(stage = st, Flow_infected = NA_real_,
    Flow_bystander = NA_real_, FDR = NA_real_, log2FC_Inf_vs_Bys = NA_real_))
  d <- read.csv(f, stringsAsFactors = FALSE) %>% filter(Pathway == "COLLAGEN")
  if (nrow(d) == 0) return(data.frame(stage = st, Flow_infected = NA_real_,
    Flow_bystander = NA_real_, FDR = NA_real_, log2FC_Inf_vs_Bys = NA_real_))
  data.frame(stage = st, Flow_infected = d$Flow_A[1], Flow_bystander = d$Flow_B[1],
             FDR = d$FDR[1],
             log2FC_Inf_vs_Bys = log2((d$Flow_A[1] + EPS) / (d$Flow_B[1] + EPS)))
}
statB <- bind_rows(lapply(stages, read_d_collagen)) %>%
  mutate(stage = factor(stage, levels = stages),
         FDR_label = ifelse(is.na(FDR), "FDR=NA",
                     ifelse(FDR < 0.001, "FDR<0.001", paste0("FDR=", formatC(FDR, format = "f", digits = 3)))),
         log2FC_label = ifelse(is.na(log2FC_Inf_vs_Bys), "log2FC=NA",
                        paste0("log2FC=", sprintf("%+.2f", log2FC_Inf_vs_Bys))))
write.csv(statB, file.path(OUT, "MainFig_B_COLLAGEN_statistics.csv"), row.names = FALSE)

collagenB <- flowA %>% filter(pathway == "COLLAGEN")
ymax <- max(collagenB$flow, na.rm = TRUE)
statB$y <- ymax * 1.12
pB <- ggplot(collagenB, aes(x = stage, y = flow, color = state, group = state)) +
  geom_line(linewidth = 1.4) + geom_point(size = 3.8) +
  geom_text(data = statB, aes(x = stage, y = y, label = paste(FDR_label, log2FC_label, sep = "\n")),
            inherit.aes = FALSE, size = 2.8, lineheight = 0.95) +
  scale_color_manual(values = state_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.34))) +
  labs(x = NULL, y = "COLLAGEN information flow",
       title = "COLLAGEN shows a late-stage reversal",
       subtitle = "D-test at each stage; log2FC = log2(infected/bystander)") +
  theme_bw(base_size = 11) + theme(legend.position = "none")

## ---------- C: Crust COLLAGEN/MIF sender-receiver ----------
cc_crust <- list()
for (s in states) {
  f <- file.path(RES, paste0("step22_cellchat_Crust_", s, ".rds"))
  if (file.exists(f)) cc_crust[[s]] <- readRDS(f)
}
get_sr <- function(cc, pw, state) {
  if (is.null(cc@netP$prob) || !(pw %in% dimnames(cc@netP$prob)[[3]])) return(NULL)
  m <- cc@netP$prob[, , pw, drop = FALSE][, , 1]
  data.frame(pathway = pw, state = state, celltype = rownames(m),
             outgoing = rowSums(m), incoming = colSums(m), row.names = NULL)
}
srC <- bind_rows(lapply(c("COLLAGEN", "MIF"), function(pw)
  bind_rows(lapply(names(cc_crust), function(s) get_sr(cc_crust[[s]], pw, s)))))
if (nrow(srC) == 0) stop("Crust CellChat 对象中未检测到 COLLAGEN/MIF")
write.csv(srC, file.path(OUT, "MainFig_C_Crust_COLLAGEN_MIF_sender_receiver.csv"), row.names = FALSE)

## 以任一 state/pathway 中的总通讯强度选前 8 类细胞, 避免只按单组挑选
keep_cells <- srC %>% group_by(celltype) %>%
  summarise(score = max(outgoing + incoming), .groups = "drop") %>%
  arrange(desc(score)) %>% slice_head(n = 8) %>% pull(celltype)
ddC <- srC %>% filter(celltype %in% keep_cells) %>%
  pivot_longer(cols = c(outgoing, incoming), names_to = "role", values_to = "strength") %>%
  mutate(role = factor(role, levels = c("outgoing", "incoming"),
                       labels = c("Outgoing (sender)", "Incoming (receiver)")),
         pathway = factor(pathway, levels = c("COLLAGEN", "MIF")))

pC <- ggplot(ddC, aes(x = reorder(celltype, strength, sum), y = strength, fill = state)) +
  geom_col(position = "dodge", width = 0.75) + coord_flip() +
  facet_grid(pathway ~ role, scales = "free_y") +
  scale_fill_manual(values = state_cols, name = NULL) +
  labs(x = NULL, y = "Crust pathway communication strength",
       title = "Crust senders and receivers: COLLAGEN and MIF") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", strip.text = element_text(face = "bold"),
        axis.text.y = element_text(size = 8))

## ---------- 分别输出可编辑面板 + 组合预览 ----------
ggsave(file.path(OUT, "MainFig_A_key_pathway_trajectories.pdf"), pA, width = 14, height = 4.3)
ggsave(file.path(OUT, "MainFig_B_COLLAGEN_contrast.pdf"), pB, width = 5.2, height = 5.3)
ggsave(file.path(OUT, "MainFig_C_Crust_sender_receiver.pdf"), pC, width = 8.5, height = 6.3)
p_combined <- (pA / (pB | pC)) +
  plot_layout(heights = c(1, 1.3)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(OUT, "MainFig_communication_temporal_reprogramming.pdf"),
       p_combined, width = 14, height = 11)
cat("\n主图输出完成:", OUT, "\n")
