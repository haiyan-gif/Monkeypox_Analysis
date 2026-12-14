#!/usr/bin/env Rscript
# ============================================================
# step15c: UMAP 上的 KC 分化轨迹线 (拟时路径图)
# 原理: 按拟时分箱 -> 每箱UMAP质心 -> 平滑连线 + 箭头
# 用法: micromamba run -p ~/r_cc Rscript step15c_umap_trajectory.R
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}

kc <- readRDS(file.path(RES, "KC_pseudotime.rds"))
emb <- as.data.frame(Embeddings(kc, "umap"))
colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
emb$pt <- kc$pseudotime
emb$ct <- as.character(kc$cell_type_fine)
d <- emb %>% filter(!is.na(pt))

# 按拟时分箱取质心路径
d$bin <- cut(d$pt, breaks = 40)
path <- d %>% group_by(bin) %>%
  summarise(u1 = mean(UMAP_1), u2 = mean(UMAP_2), pt = mean(pt), n = n(), .groups = "drop") %>%
  filter(n >= 20) %>% arrange(pt)
# 平滑
sp1 <- smooth.spline(path$pt, path$u1, spar = 0.5)
sp2 <- smooth.spline(path$pt, path$u2, spar = 0.5)
path$u1s <- sp1$y; path$u2s <- sp2$y
write.csv(path, file.path(RES, "figure_tables/fig15_6_trajectory_path_table.csv"), row.names = FALSE)

# 亚型质心 (标注用)
cent <- emb %>% filter(!is.na(pt)) %>%
  group_by(ct) %>%
  summarise(x = median(UMAP_1), y = median(UMAP_2), pt = mean(pt), .groups = "drop") %>%
  arrange(desc(pt))
write.csv(cent, file.path(RES, "figure_tables/fig15_6_cluster_centroids_table.csv"), row.names = FALSE)

# 箭头: 末端方向
n_p <- nrow(path)
arr <- path[(n_p-1):n_p, ]

p <- ggplot() +
  geom_point(data = d, aes(UMAP_1, UMAP_2, color = pt), size = 0.15, alpha = 0.35) +
  scale_color_viridis_c(name = "Pseudotime", option = "viridis") +
  geom_path(data = path, aes(u1s, u2s, color = pt), linewidth = 2.2, lineend = "round") +
  geom_point(data = path[c(1, n_p), ],
             aes(u1s, u2s), size = 4, color = c("#1B5E20", "#B2182B"), shape = 21, fill = "white", stroke = 2) +
  annotate("text", x = path$u1s[1], y = path$u2s[1], label = "Start
(KRT15+ basal)",
           vjust = 1.8, size = 3.5, fontface = "bold", color = "#1B5E20") +
  annotate("text", x = path$u1s[n_p], y = path$u2s[n_p], label = "End
(inflammatory KC)",
           vjust = -1.2, size = 3.5, fontface = "bold", color = "#B2182B") +
  annotate("segment", x = arr$u1s[1], y = arr$u2s[1], xend = arr$u1s[2], yend = arr$u2s[2],
           arrow = arrow(length = unit(0.35, "cm"), type = "closed"),
           color = "#B2182B", linewidth = 1.2) +
  labs(title = "KC differentiation trajectory on UMAP",
       subtitle = "Slingshot pseudotime path (40 bins, smoothed)") +
  theme_bw() + theme(legend.position = "right")
save_figs(p, "fig15_6_KC_trajectory_on_UMAP", 9, 8)

cat("完成: fig15_6 + 路径表 + 质心表\n")
