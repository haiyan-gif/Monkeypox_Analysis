#!/usr/bin/env Rscript
# ============================================================
# step16 v5 整合终版: pySCENIC 深度可视化五件套 (fig16_1 ~ fig16_5)
# 整合: step16_regulon_visualization.R (v3) + step16b_regulon_viral_cor.R
#
# 修复1 (fig16_2): RSS 之前把"每个 regulon 一个全局 JSD"广播到所有细胞类型,
#                  导致所有类型 top3 相同 (NFIC/ETS2/KLF5)。
#                  v4 改为成对计算: 对每个 (regulon × cell_type),
#                  RSS = 1 - JSD( 该 regulon 在本类型细胞内 AUC 值直方图
#                                 || 该 regulon 全部细胞 AUC 值直方图 ) / log2(2)
#                  每个细胞类型得到自己真正特异的 top regulon。
#
# 修复2 (fig16_3): 之前 slice_max(NES) 可能选中 TargetGenes 解析后为空的行,
#                  网络边全为 "[]"。v4 先解析靶基因并过滤空行, 再取 NES 最高。
#
# 用法:
#   ~/r_env/bin/Rscript /home/luhf/mpxv/scripts/step16_regulon_visualization.R \
#       2>&1 | tee /home/luhf/mpxv/results/step16.log
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(igraph)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)

save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width = w, height = h)
}

stages <- c("Normal", "Vesicle", "Pustule", "Crust")

# ---------- 公共数据 ----------
auc <- read.csv(file.path(BASE, "pyscenic/auc_mtx.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
rn  <- sub("\\(\\+\\)$", "", as.character(auc[, 1]))
mat <- auc[, -1]
rownames(mat) <- rn

meta <- read.csv(file.path(BASE, "pyscenic/meta_for_grn.csv"),
                 stringsAsFactors = FALSE, row.names = 1)
common <- intersect(colnames(mat), rownames(meta))
mat  <- mat[, common]
meta <- meta[common, , drop = FALSE]

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
md_all <- obj@meta.data
hit <- match(colnames(mat), rownames(md_all))
meta$cell_type_fine <- as.character(md_all$cell_type_fine)[hit]
meta$stage <- factor(as.character(md_all$stage)[hit], levels = stages)
## ★ 修正: 仅保留 use_in_analysis 细胞 (pDC 等低置信群体剔除,
##   否则 fig16_1/16_2/16_5 仍包含 Excluded_lowconf_pDC)
uia <- md_all$use_in_analysis[hit]
keep <- !is.na(meta$cell_type_fine) & !is.na(uia) & uia
mat  <- mat[, keep]
meta <- meta[keep, , drop = FALSE]
cat("regulons:", nrow(mat), "  cells:", ncol(mat), "\n")

long <- mat %>%
  as.data.frame() %>%
  tibble::rownames_to_column("regulon") %>%
  pivot_longer(-regulon, names_to = "cell", values_to = "auc") %>%
  mutate(cell_type = meta$cell_type_fine[match(cell, rownames(meta))],
         stage     = meta$stage[match(cell, rownames(meta))])

# ---- fig16_1: 细胞类型 x regulon 热图 ----
ct_mean <- long %>%
  group_by(regulon, cell_type) %>%
  summarise(m = mean(auc), .groups = "drop")
top_var <- ct_mean %>%
  group_by(regulon) %>%
  summarise(v = var(m), .groups = "drop") %>%
  slice_max(v, n = 30) %>%
  pull(regulon)
hm <- ct_mean %>%
  filter(regulon %in% top_var) %>%
  group_by(regulon) %>%
  mutate(z = as.numeric(scale(m))) %>%
  ungroup()
p1 <- ggplot(hm, aes(x = cell_type, y = regulon, fill = z)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "z") +
  labs(x = "", y = "",
       title = "Regulon activity across cell types (top 30 variable)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7))
save_figs(p1, "fig16_1_regulon_by_celltype_heatmap", 11, 9)
write.csv(ct_mean %>% filter(regulon %in% top_var),
          file.path(OUT, "fig16_1_regulon_by_celltype_table.csv"),
          row.names = FALSE)

# ---- fig16_2: RSS (修复: 成对 regulon x cell_type) ----
# 对固定 bins 统计每个 regulon 的 AUC 直方图; 全局分布 vs 单类型内分布求 JSD。
jsd_rows <- function(P, Q) {
  ## P, Q: 同维矩阵, 逐行视为一个分布; 返回每行的 JSD (上界 log2(2))
  eps <- 1e-9
  P <- P + eps
  Q <- Q + eps
  P <- P / rowSums(P)
  Q <- Q / rowSums(Q)
  M <- (P + Q) / 2
  KL <- function(X, Y) rowSums(X * log2(X / Y))
  0.5 * KL(P, M) + 0.5 * KL(Q, M)
}
auc_hist <- function(x, breaks) {
  h <- hist(as.numeric(x), breaks = breaks, plot = FALSE)$counts
  h + 1   # +1 平滑, 避免所有值落进同一 bin 时除零
}

N_BINS <- 20
breaks <- seq(0, 1, length.out = N_BINS + 1)   # pySCENIC AUC 取值范围 [0,1]
cts <- sort(unique(meta$cell_type_fine))

glob_hist <- t(vapply(seq_len(nrow(mat)),
                      function(i) auc_hist(mat[i, ], breaks),
                      numeric(N_BINS)))
glob_hist <- glob_hist / rowSums(glob_hist)     # 每个 regulon 的全局 AUC 分布

rss_mat <- matrix(NA_real_, nrow = nrow(mat), ncol = length(cts),
                  dimnames = list(rownames(mat), cts))
for (ct in cts) {
  idx <- which(meta$cell_type_fine == ct)
  if (length(idx) < 20) {
    cat("RSS 跳过(细胞过少):", ct, "-", length(idx), "cells\n")
    next
  }
  ct_hist <- t(vapply(seq_len(nrow(mat)),
                      function(i) auc_hist(mat[i, idx], breaks),
                      numeric(N_BINS)))
  rss_mat[, ct] <- 1 - jsd_rows(ct_hist, glob_hist) / log2(2)
}

rss_long <- as.data.frame(as.table(rss_mat)) %>%
  setNames(c("regulon", "cell_type", "rss")) %>%
  filter(!is.na(rss))
write.csv(rss_long, file.path(RES, "step16_rss_by_celltype.csv"),
          row.names = FALSE)
cat("RSS 矩阵:", nrow(rss_long), "个 (regulon x cell_type) 分数\n")

top_rss <- rss_long %>%
  group_by(cell_type) %>%
  slice_max(rss, n = 3) %>%
  mutate(lab = paste0(regulon, " (", round(rss, 2), ")"))
p2 <- ggplot(top_rss, aes(x = reorder(lab, rss), y = rss, fill = cell_type)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
  labs(x = "", y = "Regulon Specificity Score",
       title = "Top 3 regulons per cell type (pairwise RSS)") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        strip.text = element_text(size = 7))
save_figs(p2, "fig16_2_rss_top_regulons", 16, 9)
write.csv(top_rss, file.path(OUT, "fig16_2_rss_top3_table.csv"),
          row.names = FALSE)

# ---- fig16_3: TF 网络 (修复: 先过滤空靶基因行, 再取 NES 最高) ----
reg <- read.csv(file.path(BASE, "pyscenic/regulons.csv"),
                skip = 1, stringsAsFactors = FALSE)
cat("regulons.csv 列名:", paste(names(reg), collapse = ", "), "\n")
reg$TF_clean <- sub("\\(\\+\\)$", "", as.character(reg[[1]]))
nes_col <- if ("NES" %in% names(reg)) "NES" else names(reg)[4]

parse_targets <- function(tg) {
  ## 兼容两种格式:
  ##   A) pySCENIC: "[('GENE1', 0.748), ('GENE2', 0.706), ...]"  <- 本项目实际格式
  ##   B) 分号格式: "GENE1(0.748);GENE2(0.706);..."
  if (length(tg) == 0 || is.na(tg) || !nzchar(trimws(as.character(tg))))
    return(character(0))
  s <- as.character(tg)
  m <- regmatches(s, gregexpr("'[^']+'", s))[[1]]   # 抽取所有单引号包裹的基因名
  if (length(m) > 0) {
    targets <- gsub("'", "", m)
  } else {
    targets <- unlist(strsplit(s, ";"))
    targets <- gsub("\\([^)]*\\)", "", targets)
    targets <- gsub("\"", "", targets)
    targets <- trimws(targets)
  }
  targets <- targets[nzchar(targets)]
  unique(targets)
}

KEY_TF <- c("STAT1", "IRF7", "HIF1A", "SPI1", "NFKB1", "STAT3", "CEBPB")
edges <- data.frame()
for (tf in KEY_TF) {
  sub_r <- reg[reg$TF_clean == tf, , drop = FALSE]
  if (nrow(sub_r) == 0) { cat("未找到 TF:", tf, "\n"); next }
  # 修复2: 解析靶基因, 仅保留解析后非空的行
  parsed <- lapply(sub_r[["TargetGenes"]], parse_targets)
  keep_rows <- vapply(parsed, length, integer(1)) > 0
  sub_r <- sub_r[keep_rows, , drop = FALSE]
  parsed <- parsed[keep_rows]
  if (nrow(sub_r) == 0) { cat("跳过(靶基因全空):", tf, "\n"); next }
  best_i <- which.max(sub_r[[nes_col]])
  targets <- setdiff(head(parsed[[best_i]], 15), tf)
  if (length(targets) == 0) next
  edges <- rbind(edges,
                 data.frame(tf = tf, target = targets,
                            NES = sub_r[[nes_col]][best_i],
                            stringsAsFactors = FALSE))
}
write.csv(edges, file.path(RES, "step16_keyTF_networks.csv"),
          row.names = FALSE)
cat("网络边数:", nrow(edges), "  覆盖 TF:", length(unique(edges$tf)), "\n")

if (nrow(edges) > 0) {
  lay_list <- list()
  for (tf in unique(edges$tf)) {
    sub_e <- edges[edges$tf == tf, , drop = FALSE]
    g <- graph_from_data_frame(sub_e[, c("tf", "target")], directed = TRUE)
    lay <- layout_with_fr(g)
    nodes <- data.frame(name = V(g)$name,
                        x = lay[, 1], y = lay[, 2],
                        type = ifelse(V(g)$name == tf, "TF", "target"))
    e_df <- data.frame(x    = lay[match(sub_e$tf, nodes$name), 1],
                       y    = lay[match(sub_e$tf, nodes$name), 2],
                       xend = lay[match(sub_e$target, nodes$name), 1],
                       yend = lay[match(sub_e$target, nodes$name), 2],
                       tf = tf)
    lay_list[[tf]] <- list(nodes = nodes, edges = e_df)
  }
  all_nodes <- bind_rows(lapply(lay_list, `[[`, "nodes"), .id = "tf")
  all_edges <- bind_rows(lapply(lay_list, `[[`, "edges"), .id = "tf")
  p3 <- ggplot() +
    geom_segment(data = all_edges,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "grey70", linewidth = 0.4) +
    geom_point(data = all_nodes, aes(x = x, y = y, color = type), size = 2) +
    geom_text(data = all_nodes, aes(x = x, y = y, label = name, color = type),
              size = 2.6, vjust = -0.7) +
    scale_color_manual(values = c(TF = "#B2182B", target = "#2166AC")) +
    facet_wrap(~ tf, ncol = 4, scales = "free") +
    labs(title = "Key TF regulon networks (top 15 targets)") +
    theme_void() +
    theme(legend.position = "none", strip.text = element_text(size = 11))
  save_figs(p3, "fig16_3_keyTF_networks", 16, 10)
} else {
  cat("警告: 无任何网络边, 跳过 fig16_3 绘图\n")
}

# ---- fig16_4: regulon AUC 投影 UMAP ----
obj <- subset(obj, subset = use_in_analysis)
for (tf in c("STAT1", "IRF7", "HIF1A", "SPI1")) {
  v <- setNames(rep(NA, ncol(obj)), colnames(obj))
  cm <- intersect(colnames(mat), colnames(obj))
  v[cm] <- as.numeric(mat[tf, cm])
  obj[[paste0("AUC_", tf)]] <- v
}
p4 <- FeaturePlot(obj,
                  features = paste0("AUC_", c("STAT1", "IRF7", "HIF1A", "SPI1")),
                  pt.size = 0.1, ncol = 2) &
  scale_color_viridis_c() &
  theme(plot.title = element_text(size = 10))
ggsave(file.path(RES, "fig16_4_regulon_UMAP.png"), p4, width = 10, height = 9, dpi = 200)
ggsave(file.path(RES, "fig16_4_regulon_UMAP.pdf"), p4, width = 10, height = 9)
auc_umap <- data.frame(cell = intersect(colnames(mat), colnames(obj)))
for (tf in c("STAT1", "IRF7", "HIF1A", "SPI1")) {
  auc_umap[[paste0("AUC_", tf)]] <- as.numeric(mat[tf, auc_umap$cell])
}
write.csv(auc_umap,
          file.path(OUT, "fig16_4_regulon_AUC_values_table.csv"),
          row.names = FALSE)

# ---- fig16_5: regulon 活性 x 病毒载量 (整合自 step16b, 逻辑不变) ----
viral <- meta$k                       # 每细胞病毒 UMI 数 (step4 写入)
names(viral) <- rownames(meta)
cat("病毒载量>0的细胞:", sum(viral > 0, na.rm = TRUE), "/", length(viral), "\n")

inf <- which(viral > 0)               # 仅在感染细胞内计算, k>0 更有意义
cor_res <- apply(mat[, inf], 1, function(x) {
  ct <- cor.test(x, viral[inf], method = "spearman", exact = FALSE)
  c(rho = unname(ct$estimate), p = ct$p.value)
})
cor_df <- data.frame(regulon = rownames(mat),
                     spearman_rho = round(cor_res["rho", ], 3),
                     p_value = cor_res["p", ],
                     row.names = NULL) %>%
  mutate(fdr = p.adjust(p_value, "BH")) %>%
  arrange(desc(abs(spearman_rho)))
write.csv(cor_df,
          file.path(OUT, "fig16_5_regulon_viral_correlation_table.csv"),
          row.names = FALSE)
cat("\nTop 正相关:\n");  print(head(cor_df, 8))
cat("\nTop 负相关:\n");  print(tail(cor_df, 8))

top5 <- bind_rows(slice_head(cor_df, n = 10), slice_tail(cor_df, n = 10))
p5 <- ggplot(top5, aes(x = reorder(regulon, spearman_rho),
                       y = spearman_rho,
                       fill = spearman_rho > 0)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"),
                    guide = "none") +
  labs(x = "Regulon",
       y = "Spearman rho (vs viral UMIs, infected cells)",
       title = "Regulon activity associated with viral load") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8))
save_figs(p5, "fig16_5_regulon_viral_correlation", 8, 8)

cat("\n完成: fig16_1 ~ fig16_5 + 全部配套表\n")
