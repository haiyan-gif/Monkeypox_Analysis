#!/usr/bin/env Rscript
# ============================================================
# step16c 补丁: 只重跑 fig16_3 (TF网络图)
# 病因: pySCENIC regulons.csv 的 TargetGenes 是 Python tuple-list 格式
#       "[('GENE1', w1), ('GENE2', w2), ...]" —— 逗号+空格分隔且基因名带单引号,
#       v3/v4 按分号切分导致解析失败。本补丁用单引号正则直接抽取基因名。
# 用法: ~/r_env/bin/Rscript /home/luhf/mpxv/scripts/step16c_fix_network.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(igraph)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)

reg <- read.csv(file.path(BASE, "pyscenic/regulons.csv"),
                skip = 1, stringsAsFactors = FALSE)
cat("regulons.csv 列名:", paste(names(reg), collapse = ", "), "\n")
cat("regulons.csv 行数:", nrow(reg), "\n")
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
write.csv(edges, file.path(RES, "step16_keyTF_networks.csv"), row.names = FALSE)
cat("网络边数:", nrow(edges), "  覆盖 TF:", length(unique(edges$tf)), "\n")
cat("示例靶基因:\n"); print(head(edges, 10))

stopifnot(nrow(edges) > 0)
lay_list <- list()
for (tf in unique(edges$tf)) {
  sub_e <- edges[edges$tf == tf, , drop = FALSE]
  g <- graph_from_data_frame(sub_e[, c("tf", "target")], directed = TRUE)
  lay <- layout_with_fr(g)
  nodes <- data.frame(name = V(g)$name, x = lay[, 1], y = lay[, 2],
                      type = ifelse(V(g)$name == tf, "TF", "target"))
  e_df <- data.frame(x    = lay[match(sub_e$tf, nodes$name), 1],
                     y    = lay[match(sub_e$tf, nodes$name), 2],
                     xend = lay[match(sub_e$target, nodes$name), 1],
                     yend = lay[match(sub_e$target, nodes$name), 2], tf = tf)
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
ggsave(file.path(RES, "fig16_3_keyTF_networks.png"), p3, width = 16, height = 10, dpi = 200)
ggsave(file.path(RES, "fig16_3_keyTF_networks.pdf"), p3, width = 16, height = 10)
cat("\n完成: fig16_3 已重新生成\n")
