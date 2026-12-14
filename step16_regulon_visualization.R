#!/usr/bin/env Rscript
# ============================================================
# step16 v3 终版: pySCENIC 深度可视化四件套
#   已内置修复: regulons.csv 双行表头(skip=1) / TF名取第一列 / 靶基因列名TargetGenes+稳健解析
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(igraph)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")

auc <- read.csv(file.path(BASE, "pyscenic/auc_mtx.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rn  <- sub("\\(\\+\\)$", "", as.character(auc[,1]))
mat <- auc[,-1]; rownames(mat) <- rn
meta <- read.csv(file.path(BASE, "pyscenic/meta_for_grn.csv"), stringsAsFactors = FALSE, row.names = 1)
common <- intersect(colnames(mat), rownames(meta))
mat  <- mat[, common]; meta <- meta[common, , drop = FALSE]

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
md_all <- obj@meta.data
hit <- match(colnames(mat), rownames(md_all))
meta$cell_type_fine <- as.character(md_all$cell_type_fine)[hit]
meta$stage <- factor(as.character(md_all$stage)[hit], levels = stages)
keep <- !is.na(meta$cell_type_fine)
mat <- mat[, keep]; meta <- meta[keep, , drop = FALSE]
cat("regulons:", nrow(mat), " cells:", ncol(mat), "\n")

long <- mat %>% as.data.frame() %>% tibble::rownames_to_column("regulon") %>%
  pivot_longer(-regulon, names_to = "cell", values_to = "auc") %>%
  mutate(cell_type = meta$cell_type_fine[match(cell, rownames(meta))],
         stage = meta$stage[match(cell, rownames(meta))])

# ---- fig16_1 ----
ct_mean <- long %>% group_by(regulon, cell_type) %>% summarise(m = mean(auc), .groups = "drop")
top_var <- ct_mean %>% group_by(regulon) %>%
  summarise(v = var(m), .groups = "drop") %>% slice_max(v, n = 30) %>% pull(regulon)
hm <- ct_mean %>% filter(regulon %in% top_var) %>%
  group_by(regulon) %>% mutate(z = as.numeric(scale(m))) %>% ungroup()
p1 <- ggplot(hm, aes(x = cell_type, y = regulon, fill = z)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "z") +
  labs(x = "", y = "", title = "Regulon activity across cell types (top 30 variable)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
                     axis.text.y = element_text(size = 7))
save_figs(p1, "fig16_1_regulon_by_celltype_heatmap", 11, 9)
write.csv(ct_mean %>% filter(regulon %in% top_var),
          file.path(OUT, "fig16_1_regulon_by_celltype_table.csv"), row.names = FALSE)

# ---- fig16_2: RSS ----
cts <- sort(unique(meta$cell_type_fine))
ct_mean_mat <- sapply(cts, function(ct)
  rowMeans(mat[, meta$cell_type_fine == ct, drop = FALSE]))
colnames(ct_mean_mat) <- cts
rho <- sweep(ct_mean_mat, 1, rowSums(ct_mean_mat), "/")
p_c <- as.numeric(table(meta$cell_type_fine)[cts]) / ncol(mat)
js <- vapply(seq_len(nrow(rho)), function(i) {
  q <- rho[i, ]
  0.5 * sum(q * log2(q / ((q + p_c) / 2))) + 0.5 * sum(p_c * log2(p_c / ((q + p_c) / 2)))
}, numeric(1))
rss_vec <- 1 - js / log2(length(p_c))
rss_long <- lapply(seq_len(nrow(rho)), function(i) {
  data.frame(regulon = rownames(rho)[i], cell_type = cts, rss = rss_vec[i],
             stringsAsFactors = FALSE)
}) %>% bind_rows()
write.csv(rss_long, file.path(RES, "step16_rss_by_celltype.csv"), row.names = FALSE)
top_rss <- rss_long %>% group_by(cell_type) %>% slice_max(rss, n = 3) %>%
  mutate(lab = paste0(regulon, " (", round(rss, 2), ")"))
p2 <- ggplot(top_rss, aes(x = reorder(lab, rss), y = rss, fill = cell_type)) +
  geom_col() + coord_flip() +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
  labs(x = "", y = "Regulon Specificity Score", title = "Top 3 regulons per cell type") +
  theme_bw() + theme(legend.position = "none",
                     axis.text.y = element_text(size = 7), strip.text = element_text(size = 7))
save_figs(p2, "fig16_2_rss_top_regulons", 16, 9)
write.csv(top_rss, file.path(OUT, "fig16_2_rss_top3_table.csv"), row.names = FALSE)

# ---- fig16_3: TF网络 (双行表头+第一列TF名+TargetGenes稳健解析) ----
reg <- read.csv(file.path(BASE, "pyscenic/regulons.csv"), skip = 1, stringsAsFactors = FALSE)
cat("regulons.csv 列名:", paste(names(reg), collapse = ", "), "\n")
reg$TF_clean <- sub("\\(\\+\\)$", "", as.character(reg[[1]]))
nes_col <- if ("NES" %in% names(reg)) "NES" else names(reg)[4]
KEY_TF <- c("STAT1","IRF7","HIF1A","SPI1","NFKB1","STAT3","CEBPB")
edges <- data.frame()
for (tf in KEY_TF) {
  sub_r <- reg[reg$TF_clean == tf, , drop = FALSE]
  if (nrow(sub_r) == 0) next
  best <- sub_r[which.max(sub_r[[nes_col]]), , drop = FALSE]
  tg <- as.character(best[["TargetGenes"]][1])
  targets <- unlist(strsplit(tg, ";"))
  targets <- gsub("\\(.*\\)", "", targets)
  targets <- gsub("\"", "", targets)
  targets <- trimws(targets)
  targets <- setdiff(targets[seq_len(min(15, length(targets)))], tf)
  edges <- rbind(edges, data.frame(tf = tf, target = targets,
                                   NES = best[[nes_col]][1], stringsAsFactors = FALSE))
}
write.csv(edges, file.path(RES, "step16_keyTF_networks.csv"), row.names = FALSE)
cat("网络边数:", nrow(edges), "\n")

lay_list <- list()
for (tf in unique(edges$tf)) {
  sub_e <- edges[edges$tf == tf, , drop = FALSE]
  g <- graph_from_data_frame(sub_e[, c("tf", "target")], directed = TRUE)
  lay <- layout_with_fr(g)
  nodes <- data.frame(name = V(g)$name, x = lay[,1], y = lay[,2],
                      type = ifelse(V(g)$name == tf, "TF", "target"))
  e_df <- data.frame(x = lay[match(sub_e$tf, nodes$name), 1],
                     y = lay[match(sub_e$tf, nodes$name), 2],
                     xend = lay[match(sub_e$target, nodes$name), 1],
                     yend = lay[match(sub_e$target, nodes$name), 2], tf = tf)
  lay_list[[tf]] <- list(nodes = nodes, edges = e_df)
}
all_nodes <- bind_rows(lapply(lay_list, `[[`, "nodes"), .id = "tf")
all_edges <- bind_rows(lapply(lay_list, `[[`, "edges"), .id = "tf")
p3 <- ggplot() +
  geom_segment(data = all_edges, aes(x = x, y = y, xend = xend, yend = yend),
               color = "grey70", linewidth = 0.4) +
  geom_point(data = all_nodes, aes(x = x, y = y, color = type), size = 2) +
  geom_text(data = all_nodes, aes(x = x, y = y, label = name, color = type),
            size = 2.6, vjust = -0.7) +
  scale_color_manual(values = c(TF = "#B2182B", target = "#2166AC")) +
  facet_wrap(~ tf, ncol = 4, scales = "free") +
  labs(title = "Key TF regulon networks (top 15 targets)") +
  theme_void() + theme(legend.position = "none", strip.text = element_text(size = 11))
save_figs(p3, "fig16_3_keyTF_networks", 16, 10)

# ---- fig16_4: UMAP ----
obj <- subset(obj, subset = use_in_analysis)
for (tf in c("STAT1","IRF7","HIF1A","SPI1")) {
  v <- setNames(rep(NA, ncol(obj)), colnames(obj))
  cm <- intersect(colnames(mat), colnames(obj))
  v[cm] <- as.numeric(mat[tf, cm])
  obj[[paste0("AUC_", tf)]] <- v
}
p4 <- FeaturePlot(obj, features = paste0("AUC_", c("STAT1","IRF7","HIF1A","SPI1")),
                  pt.size = 0.1, ncol = 2) &
  scale_color_viridis_c() & theme(plot.title = element_text(size = 10))
ggsave(file.path(RES, "fig16_4_regulon_UMAP.png"), p4, width = 10, height = 9, dpi = 200)
ggsave(file.path(RES, "fig16_4_regulon_UMAP.pdf"), p4, width = 10, height = 9)
auc_umap <- data.frame(cell = intersect(colnames(mat), colnames(obj)))
for (tf in c("STAT1","IRF7","HIF1A","SPI1")) {
  auc_umap[[paste0("AUC_", tf)]] <- as.numeric(mat[tf, auc_umap$cell])
}
write.csv(auc_umap, file.path(OUT, "fig16_4_regulon_AUC_values_table.csv"), row.names = FALSE)

cat("\n完成: fig16_1~4 + 配套表\n")
