#!/usr/bin/env Rscript
# ============================================================
# step14b v2: 病毒基因表达时序图（防御性修复版）
# 用法: micromamba run -p ~/r_cc Rscript step14b_viral_gene_plot.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
OUT  <- file.path(BASE, "pyscenic/viral_genes")
RES  <- file.path(BASE, "results")
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
samples <- c("NC_1","NC_2","NC_3","MPXV_1","MPXV_2","MPXV_3","MPXV_4","MPXV_5","MPXV_6")
stage_of <- c(NC_1="Normal",NC_2="Normal",NC_3="Normal",
              MPXV_2="Vesicle",MPXV_5="Vesicle",
              MPXV_1="Pustule",MPXV_6="Pustule",
              MPXV_3="Crust",MPXV_4="Crust")

m <- read.csv(file.path(OUT, "viral_gene_by_sample.csv"), stringsAsFactors = FALSE)
mat <- as.matrix(m[, samples])
rownames(mat) <- make.unique(as.character(m$gene))   # ★ 显式行名
cat("矩阵维度:", nrow(mat), "x", ncol(mat), "\n")

keep <- rowSums(mat >= 3) >= 2
mat  <- mat[keep, ]
cat("过滤后基因数:", nrow(mat), "\n")

lib  <- colSums(mat)
norm <- sweep(mat, 2, lib, "/") * 10000
rownames(norm) <- rownames(mat)

stage_mat <- sapply(c("Normal","Vesicle","Pustule","Crust"), function(st) {
  ss <- names(stage_of)[stage_of == st]
  rowMeans(norm[, ss, drop = FALSE])
})
rownames(stage_mat) <- rownames(norm)   # ★ 保险: 重置行名

# ★ 防御性 top 选择
vr  <- apply(stage_mat, 1, var, na.rm = TRUE)
vr  <- vr[is.finite(vr) & vr > 0]
if (length(vr) == 0) stop("所有基因跨期方差为零, 无法排序")
top <- names(sort(vr, decreasing = TRUE))[seq_len(min(40, length(vr)))]
top <- top[top %in% rownames(stage_mat)]
cat("入图基因数:", length(top), "\n")

hm <- t(scale(t(stage_mat[top, , drop = FALSE]))) %>%
  as.data.frame(check.names = FALSE) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "stage", values_to = "z") %>%
  mutate(stage = factor(stage, levels = c("Normal","Vesicle","Pustule","Crust")),
         gene  = factor(gene, levels = top))
p1 <- ggplot(hm, aes(x = stage, y = gene, fill = z)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Z-score") +
  labs(x = "", y = "", title = "Viral gene expression program across lesion stages") +
  theme_bw() + theme(axis.text.y = element_text(size = 6))
save_figs(p1, "fig14_1_viral_gene_heatmap", 7, 12)

tr <- stage_mat[top[seq_len(min(12, length(top)))], , drop = FALSE] %>%
  as.data.frame(check.names = FALSE) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "stage", values_to = "expr") %>%
  mutate(stage = factor(stage, levels = c("Normal","Vesicle","Pustule","Crust")))
p2 <- ggplot(tr, aes(x = stage, y = expr, group = gene, color = gene)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  theme_bw() + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 45, hjust = 1))
save_figs(p2, "fig14_2_viral_gene_trajectory", 12, 8)

write.csv(data.frame(gene = rownames(stage_mat), stage_mat, check.names = FALSE),
          file.path(RES, "step14_viral_gene_by_stage.csv"), row.names = FALSE)
cat("完成: fig14_1 + fig14_2 + step14_viral_gene_by_stage.csv\n")
