#!/usr/bin/env Rscript
# ============================================================
# step10 收尾v3: 裁剪到四期共有细胞类型 + 全图表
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

# ---- 关键: 裁剪到四期共有的细胞类型(修 non-conformable arrays)----
groups_all <- lapply(cc_list, function(cc) levels(cc@idents))
common_groups <- Reduce(intersect, groups_all)
cat("四期共有细胞类型 (", length(common_groups), "):\n", sep = "")
print(common_groups)
cc_list <- lapply(cc_list, function(cc) subsetCellChat(cc, idents.use = common_groups))

merged <- mergeCellChat(cc_list, add.names = stages)

# ---- 信息流自提取 ----
flow <- data.frame()
for (st in stages) {
  prob <- cc_list[[st]]@netP$prob
  flow <- rbind(flow, data.frame(pathway = dimnames(prob)[[1]],
                                 flow = apply(prob, 1, sum), stage = st))
}
flow$stage <- factor(flow$stage, levels = stages)
write.csv(flow, file.path(BASE, "results/step10_pathway_information_flow.csv"),
          row.names = FALSE)

# ---- fig10_1 ----
p1 <- compareInteractions(merged, show.legend = FALSE, measure = "count")
p2 <- compareInteractions(merged, show.legend = FALSE, measure = "weight")
save_figs(p1 + p2, "fig10_1_interaction_count_strength", 12, 5)

# ---- fig10_2 通路信息流 top30 ----
top30 <- flow %>% group_by(pathway) %>% summarise(m = max(flow), .groups="drop") %>%
  top_n(30, m) %>% pull(pathway)
p3 <- ggplot(flow %>% filter(pathway %in% top30),
             aes(x = reorder(pathway, flow, max), y = flow, fill = stage)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",
                               Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "Information flow", fill = "Stage") + theme_bw() +
  theme(axis.text.y = element_text(size = 7))
save_figs(p3, "fig10_2_pathway_ranknet", 10, 12)

# ---- fig10_3 差异网络图(现在维度一致了)----
for (pair in list(c("Pustule","Normal"), c("Crust","Normal"), c("Crust","Pustule"))) {
  nm <- paste0(pair[1], "_vs_", pair[2])
  pdf(file.path(BASE, sprintf("results/fig10_3_diffnet_%s.pdf", nm)), width = 12, height = 12)
  netVisual_diffInteraction(merged, weight.scale = TRUE, measure = "weight",
                            comparison = pair)
  dev.off()
}

# ---- fig10_4 趋化因子轴 ----
PATHWAYS <- c("CXCL","CCL","IL6","TNF","IFN-II","BAFF","MIF","CSF","IL1","LIGHT","GAS")
paths_have <- PATHWAYS[PATHWAYS %in% flow$pathway]
p4 <- ggplot(flow %>% filter(pathway %in% paths_have),
             aes(x = pathway, y = flow, fill = stage)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",
                               Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "", y = "Information flow", fill = "Stage") + theme_bw()
save_figs(p4, "fig10_4_chemokine_axis_ranknet", 10, 7)

# ---- 表 ----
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

cat("\n收尾v3完成: fig10_1~4 + 信息流表 + LR总表\n")
