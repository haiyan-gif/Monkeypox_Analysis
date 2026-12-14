#!/usr/bin/env Rscript
# ============================================================
# step10 图表精修版: 剔除结构性通路 + 相对变化热图 (论文主图规格)
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv/results"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, paste0(name, ".png")), p, width=w, height=h, dpi=300)
  ggsave(file.path(BASE, paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")
COLS <- c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")

flow <- read.csv(file.path(BASE, "step10_pathway_information_flow.csv"),
                 stringsAsFactors = FALSE)
flow$stage <- factor(flow$stage, levels = stages)

# ---- 结构性/黏附通路黑名单(不携带疾病信息)----
STRUCTURAL <- c("DESMOSOME","COLLAGEN","LAMININ","CDH","CDH1","NECTIN","PECAM1",
                "TENASCIN","THBS","PTPRM","GAS","BAIG","MHC-I","CADM","CD99")
sig_flow <- flow %>% filter(!pathway %in% STRUCTURAL)

# ---- 新figA: 信号通路 top25 (按最大信息流排序) ----
top25 <- sig_flow %>% group_by(pathway) %>% summarise(m = max(flow), .groups="drop") %>%
  top_n(25, m) %>% pull(pathway)
pa <- ggplot(sig_flow %>% filter(pathway %in% top25),
             aes(x = reorder(pathway, flow, max), y = flow, fill = stage)) +
  geom_col(position = "dodge") + coord_flip() + scale_fill_manual(values = COLS) +
  labs(x = "", y = "Information flow", fill = "Stage",
       title = "Signaling pathways (structural/adhesion excluded)") +
  theme_bw() + theme(axis.text.y = element_text(size = 8))
save_figs(pa, "fig10_2sig_pathway_ranking", 9, 10)

# ---- 新figB: 关键通路相对Normal的倍数变化热图 (核心图) ----
KEY_PATHS <- c("CXCL","CCL","MIF","IL6","TNF","IFN-II","LIGHT","BAFF","MK","PTN",
               "SEMA3","VEGF","PDGF","TGFb","EGF","MHC-II","CSF","IL1","APP","NRG",
               "FGF","BMP","WNT","IGF","NOTCH","EPHA","EPHB","VISFATIN")
fc <- sig_flow %>%
  filter(pathway %in% KEY_PATHS) %>%
  pivot_wider(names_from = stage, values_from = flow) %>%
  mutate(across(all_of(stages), ~ ifelse(Normal > 0, . / Normal, NA))) %>%
  select(pathway, Vesicle, Pustule, Crust) %>%
  pivot_longer(-pathway, names_to = "stage", values_to = "fold") %>%
  filter(!is.na(fold)) %>%
  mutate(fold_c = pmin(fold, 8),          # 封顶8倍防极端值刷屏
         stage = factor(stage, levels = c("Vesicle","Pustule","Crust")))
pb <- ggplot(fc, aes(x = stage, y = reorder(pathway, fold, max), fill = fold_c)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(fold < 8, round(fold, 1), paste0(">", 8))), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 1, name = "Fold vs Normal") +
  labs(x = "", y = "", title = "Pathway rewiring across lesion stages (fold-change vs Normal)") +
  theme_bw()
save_figs(pb, "fig10_5_pathway_foldchange_heatmap", 7, 10)

# ---- 新figC: 趋化因子+炎症轴特写 (MIF/CXCL/CCL/IL6/TNF/IFN-II 单列) ----
AXIS <- c("MIF","CXCL","CCL","IL6","TNF","IFN-II","LIGHT","BAFF")
pc <- ggplot(flow %>% filter(pathway %in% AXIS),
             aes(x = stage, y = flow, group = pathway, color = pathway)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2.5) +
  facet_wrap(~ pathway, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c(MIF="#D95F02",CXCL="#7570B3",CCL="#1B9E77",
                                IL6="#E7298A",TNF="#66A61E",`IFN-II`="#E6AB02",
                                LIGHT="#A6761D",BAFF="#666666")) +
  labs(x = "", y = "Information flow") + theme_bw() +
  theme(legend.position = "none")
save_figs(pc, "fig10_6_key_axes_trajectory", 12, 6)

cat("精修版完成: fig10_2sig / fig10_5 / fig10_6\n")
