#!/usr/bin/env Rscript
# ============================================================
# step10 收尾v2: 自提取通路信息流(绕开rankNet参数限制) + 补图表
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(dplyr); library(ggplot2)
})
BASE <- "/home/luhf/mpxv"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")

cc_list <- lapply(stages, function(st)
  readRDS(file.path(BASE, sprintf("results/step10_cellchat_%s.rds", st))))
names(cc_list) <- stages
merged <- mergeCellChat(cc_list, add.names = stages)

# ---- 自提取: 每期每通路的信息流 (netP$prob 按通路求和) ----
flow <- data.frame()
for (st in stages) {
  prob <- cc_list[[st]]@netP$prob        # 维度: pathway x sender x receiver
  pw <- dimnames(prob)[[1]]
  fl <- apply(prob, 1, sum)
  flow <- rbind(flow, data.frame(pathway = pw, flow = fl, stage = st))
}
flow$stage <- factor(flow$stage, levels = stages)
write.csv(flow, file.path(BASE, "results/step10_pathway_information_flow.csv"),
          row.names = FALSE)

# ---- fig10_1 通讯数/强度 ----
p1 <- compareInteractions(merged, show.legend = FALSE, measure = "count")
p2 <- compareInteractions(merged, show.legend = FALSE, measure = "weight")
save_figs(p1 + p2, "fig10_1_interaction_count_strength", 12, 5)

# ---- fig10_2 通路信息流 top30 分组柱状图 ----
top30 <- flow %>% group_by(pathway) %>% summarise(m = max(flow), .groups="drop") %>%
  top_n(30, m) %>% pull(pathway)
f2 <- flow %>% filter(pathway %in% top30)
p3 <- ggplot(f2, aes(x = reorder(pathway, flow, max), y = flow, fill = stage)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",
                               Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "Information flow", fill = "Stage") + theme_bw() +
  theme(axis.text.y = element_text(size = 7))
save_figs(p3, "fig10_2_pathway_ranknet", 10, 12)

# ---- fig10_3 差异网络图 ----
for (pair in list(c("Pustule","Normal"), c("Crust","Normal"), c("Crust","Pustule"))) {
  nm <- paste0(pair[1], "_vs_", pair[2])
  pdf(file.path(BASE, sprintf("results/fig10_3_diffnet_%s.pdf", nm)), width = 12, height = 12)
  netVisual_diffInteraction(merged, weight.scale = TRUE, measure = "weight",
                            comparison = pair)
  dev.off()
}

# ---- fig10_4 趋化因子轴专题 ----
PATHWAYS <- c("CXCL","CCL","IL6","TNF","IFN-II","BAFF","MIF","CSF","IL1","LIGHT")
paths_have <- PATHWAYS[PATHWAYS %in% flow$pathway]
f4 <- flow %>% filter(pathway %in% paths_have)
p4 <- ggplot(f4, aes(x = pathway, y = flow, fill = stage)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",
                               Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "Information flow", fill = "Stage") + theme_bw()
save_figs(p4, "fig10_4_chemokine_axis_ranknet", 10, 7)

# ---- 表: 各期通路通讯 + L-R 对 ----
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]], slot = "netP") %>% as.data.frame()
  write.csv(df, file.path(BASE, sprintf("results/step10_pathway_communication_%s.csv", st)),
            row.names = FALSE)
}
lr_all <- data.frame()
for (st in stages) {
  df <- subsetCommunication(cc_list[[st]]) %>% as.data.frame()
  df$stage <- st
  lr_all <- rbind(lr_all, df)
}
write.csv(lr_all, file.path(BASE, "results/step10_all_LR_pairs.csv"), row.names = FALSE)

cat("\n收尾v2完成: fig10_1~4 + step10_pathway_information_flow.csv + LR总表\n")
