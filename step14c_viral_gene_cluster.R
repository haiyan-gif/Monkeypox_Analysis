#!/usr/bin/env Rscript
# ============================================================
# step14c v4: 连续色阶表达 + ggnewscale双fill系统 + 注释热图
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr); library(ggnewscale)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
stages_all <- c("Normal","Vesicle","Pustule","Crust")
stages     <- c("Vesicle","Pustule","Crust")

# ---- 1. 读数据 + 聚类 ----
expr <- read.csv(file.path(RES, "step14_viral_gene_by_stage.csv"), stringsAsFactors = FALSE)
ann  <- read.csv(file.path(BASE, "scripts/MPXV_gene_annotation.csv"), stringsAsFactors = FALSE)
mat <- as.matrix(expr[, stages_all]); rownames(mat) <- expr$gene
mat <- mat[rowSums(mat > 0, na.rm = TRUE) >= 1, ]

z <- t(scale(t(mat))); z[is.na(z)] <- 0
rownames(z) <- rownames(mat)
hc <- hclust(dist(z), method = "ward.D2")
cl <- cutree(hc, k = 3)
cl_vec <- paste0("C", unname(cl)); names(cl_vec) <- rownames(z)

cl_df <- data.frame(gene = rownames(z), data_cluster = cl_vec)
full <- cl_df %>%
  left_join(ann %>% select(opg, temporal_class, vacv_cop, `function.`),
            by = c("gene" = "opg")) %>%
  mutate(temporal_class = ifelse(is.na(temporal_class), "NA", temporal_class))
write.csv(full, file.path(RES, "step14_gene_clusters_annotated.csv"), row.names = FALSE)

# ---- 2. 交叉统计 ----
ct <- table(full$data_cluster, full$temporal_class)
ct_prop <- round(prop.table(ct, 1) * 100, 1)
ct_df <- as.data.frame.matrix(ct_prop) %>% tibble::rownames_to_column("data_cluster")
write.csv(ct_df, file.path(RES, "step14_cluster_by_class.csv"), row.names = FALSE)
cat("===== 数据簇 x 文献时序类别 (行%) =====\n"); print(ct_prop)
ct2 <- ct[, colnames(ct) != "NA", drop = FALSE]
if (all(dim(ct2) >= c(2, 2))) {
  cat("Fisher 精确检验 p =", format.pval(fisher.test(ct2)$p.value), "\n")
}

# ---- 3. 每簇 top14 (按三期方差), 显示顺序 C2置顶 ----
v3var <- apply(z[, stages], 1, var, na.rm = TRUE)
top_by_cl <- full %>% mutate(v = v3var[gene]) %>%
  group_by(data_cluster) %>% slice_max(order_by = v, n = 14, with_ties = FALSE) %>%
  pull(gene)
# ggplot离散y轴: factor首level在底部, 所以 C1先 -> C2显示在顶
top <- c(top_by_cl[cl_vec[top_by_cl] == "C1"],
         top_by_cl[cl_vec[top_by_cl] == "C3"],
         top_by_cl[cl_vec[top_by_cl] == "C2"])
cat("入图基因:", length(top), " (C1/C3/C2 显示序)\n")

# ---- 4. 数据: 表达长表(连续z) + 注释长表(离散) ----
hm <- z[top, stages] %>% as.data.frame(check.names = FALSE) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "stage", values_to = "z") %>%
  transmute(gene = factor(gene, levels = top),
            stage = factor(stage, levels = stages),
            panel = "Expression", z)

anno <- bind_rows(
  full %>% filter(gene %in% top) %>%
    transmute(gene, value = factor(temporal_class, levels = c("E","I","L","NA")),
              panel = "Literature class"),
  full %>% filter(gene %in% top) %>%
    transmute(gene, value = factor(data_cluster, levels = c("C1","C2","C3")),
              panel = "Data cluster")) %>%
  mutate(gene = factor(gene, levels = top),
         stage = factor("Vesicle", levels = stages))
anno$panel <- factor(anno$panel, levels = c("Literature class", "Data cluster"))
hm$panel   <- factor(hm$panel,   levels = "Expression")

FILL_COLS <- c(E = "#4CAF50", I = "#FF9800", L = "#9C27B0", `NA` = "grey88",
               C1 = "#1B9E77", C2 = "#D95F02", C3 = "#7570B3")

p <- ggplot() +
  # 第一套 fill: 连续表达色阶
  geom_tile(data = hm, aes(x = stage, y = gene, fill = z),
            color = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish,
                       name = "Expression (z)") +
  new_scale_fill() +
  # 第二套 fill: 离散注释色
  geom_tile(data = anno, aes(x = stage, y = gene, fill = value),
            color = "white", linewidth = 0.2) +
  scale_fill_manual(values = FILL_COLS, name = "") +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x",
             drop = TRUE) +
  labs(x = "", y = "",
       title = "Viral temporal program across lesion stages",
       subtitle = "Left: expression (z-scored) | Middle: literature temporal class | Right: data-driven cluster") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 7),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text = element_text(size = 9),
        legend.position = "right", legend.text = element_text(size = 8))
save_figs(p, "fig14_3_viral_gene_annotated_heatmap", 10.5, 12)
cat("\n完成: fig14_3 连续色阶版\n")
