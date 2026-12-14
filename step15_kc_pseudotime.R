#!/usr/bin/env Rscript
# ============================================================
# step15: KC 谱系拟时分析 (slingshot)
# 问题: 病毒感染是推动还是拦截 KC 分化? 病毒载量沿拟时如何分布?
# 用法: screen挂后台 micromamba run -p ~/r_cc Rscript step15_kc_pseudotime.R
# 预计: 40-80分钟 (55k KC 重新降维)
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(slingshot); library(dplyr)
  library(ggplot2); library(harmony)
})
BASE <- "/home/luhf/mpxv"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")

obj <- readRDS(file.path(BASE, "results/annotated_fine.rds"))
kc <- subset(obj, subset = use_in_analysis &
               grepl("^KC", as.character(cell_type_fine)))
cat("KC 细胞数:", ncol(kc), "\n")
DefaultAssay(kc) <- "RNA"

# 重新降维 (KC 子集)
kc <- NormalizeData(kc, verbose = FALSE)
kc <- FindVariableFeatures(kc, nfeatures = 3000, verbose = FALSE)
VariableFeatures(kc) <- setdiff(VariableFeatures(kc), grep("^MPXV", VariableFeatures(kc), value = TRUE))
kc <- ScaleData(kc, features = VariableFeatures(kc), verbose = FALSE)
kc <- RunPCA(kc, npcs = 30, verbose = FALSE)
kc <- RunHarmony(kc, group.by.vars = "orig.ident", dims = 1:30, verbose = FALSE)
kc <- RunUMAP(kc, reduction = "harmony", dims = 1:30, verbose = FALSE)

# slingshot: 以 KRT15+ 基底 KC 为起点
dr <- Embeddings(kc, "harmony")[, 1:20]
cl <- as.character(kc$cell_type_fine)
start_cl <- "KC_Basal_KRT15"
cat("起点簇:", start_cl, "\n")
set.seed(42)
sce <- slingshot(dr, clusterLabels = cl, start.clus = start_cl, approx_points = 200)
pt <- slingPseudotime(sce)[, 1]          # 取第一条谱系
kc$pseudotime <- pt

# ---- fig15_1: UMAP 三图 (拟时 / 感染 / 分期) ----
emb <- as.data.frame(Embeddings(kc, "umap"))
colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")
emb$pt <- pt[colnames(kc)]; emb$inf <- kc$infected_final; emb$stage <- kc$stage
emb$stage <- factor(emb$stage, levels = stages)
pa <- ggplot(emb, aes(UMAP_1, UMAP_2, color = pt)) +
  geom_point(size = 0.2) + scale_color_viridis_c(name = "Pseudotime") +
  labs(title = "KC differentiation pseudotime") + theme_bw()
pb <- ggplot(emb, aes(UMAP_1, UMAP_2, color = inf)) +
  geom_point(size = 0.2) + scale_color_manual(values = c("grey80","#D95F02")) +
  labs(title = "Infected cells", color = "Infected") + theme_bw()
pc <- ggplot(emb, aes(UMAP_1, UMAP_2, color = stage)) +
  geom_point(size = 0.2) + scale_color_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")) +
  labs(title = "Lesion stage", color = "Stage") + theme_bw()
save_figs(pa + pb + pc, "fig15_1_KC_pseudotime_UMAP", 18, 6)

# ---- fig15_2: 拟时分布 by 分期 + 感染 ----
md <- data.frame(pt = pt, stage = factor(kc$stage, levels = stages),
                 infected = kc$infected_final)
p2 <- ggplot(md, aes(x = pt, fill = stage)) +
  geom_density(alpha = 0.6, color = NA) +
  scale_fill_manual(values = c(Normal="#66A61E",Vesicle="#1B9E77",Pustule="#D95F02",Crust="#7570B3")) +
  labs(x = "Pseudotime", y = "Density", fill = "Stage") + theme_bw()
p2b <- ggplot(md %>% filter(infected), aes(x = pt)) +
  geom_density(fill = "#D95F02", alpha = 0.7) +
  geom_density(data = md %>% filter(!infected), aes(x = pt), fill = "grey70", alpha = 0.5) +
  labs(x = "Pseudotime", y = "Density", title = "Infected (orange) vs bystander (grey)") + theme_bw()
save_figs(p2 + p2b, "fig15_2_KC_pseudotime_distribution", 12, 5)

# ---- fig15_3: 病毒载量 vs 拟时 (感染细胞) ----
md2 <- data.frame(pt = pt, k = kc$k, infected = kc$infected_final,
                  stage = factor(kc$stage, levels = stages)) %>%
  filter(infected, k >= 2)
p3 <- ggplot(md2, aes(x = pt, y = k)) +
  geom_point(size = 0.5, alpha = 0.3, color = "grey60") +
  geom_smooth(color = "#D95F02") + scale_y_log10() +
  facet_wrap(~ stage, nrow = 1) +
  labs(x = "Pseudotime", y = "Viral UMIs (log10)") + theme_bw()
save_figs(p3, "fig15_3_viralload_along_pseudotime", 14, 4)

# ---- 统计表 ----
tab <- md %>% group_by(stage) %>%
  summarise(mean_pt = round(mean(pt, na.rm = TRUE), 3),
            infected_mean_pt = round(mean(pt[infected], na.rm = TRUE), 3),
            .groups = "drop")
write.csv(tab, file.path(BASE, "results/step15_pseudotime_by_stage.csv"), row.names = FALSE)
rho <- cor(md2$pt, md2$k, method = "spearman", use = "complete.obs")
cat("感染细胞内 病毒载量-拟时 Spearman rho =", round(rho, 3), "\n")

saveRDS(kc, file.path(BASE, "results/KC_pseudotime.rds"))
cat("完成: fig15_1~3 + step15_pseudotime_by_stage.csv\n")
