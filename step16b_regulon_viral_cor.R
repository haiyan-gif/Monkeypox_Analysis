#!/usr/bin/env Rscript
# ============================================================
# step16b: Regulon活性 x 病毒载量 相关性分析
# 输出: fig16_5 双向条形图 + 全量相关性表
# 用法: micromamba run -p ~/r_cc Rscript step16b_regulon_viral_cor.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}

auc <- read.csv(file.path(BASE, "pyscenic/auc_mtx.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rn  <- sub("\\(\\+\\)$", "", as.character(auc[,1]))
mat <- auc[,-1]; rownames(mat) <- rn
meta <- read.csv(file.path(BASE, "pyscenic/meta_for_grn.csv"), stringsAsFactors = FALSE, row.names = 1)
common <- intersect(colnames(mat), rownames(meta))
mat  <- mat[, common]; meta <- meta[common, , drop = FALSE]

# 病毒载量列: k (每细胞病毒UMI数, step4写入)
viral <- meta$k
names(viral) <- rownames(meta)
cat("病毒载量>0的细胞:", sum(viral > 0, na.rm = TRUE), "/", length(viral), "\n")

# 逐regulon Spearman相关 (仅在感染细胞中计算, k>0 更有意义)
inf <- which(viral > 0)
cor_res <- apply(mat[, inf], 1, function(x) {
  ct <- cor.test(x, viral[inf], method = "spearman", exact = FALSE)
  c(rho = unname(ct$estimate), p = ct$p.value)
})
cor_df <- data.frame(regulon = rownames(mat),
                     spearman_rho = round(cor_res["rho", ], 3),
                     p_value = cor_res["p", ], row.names = NULL) %>%
  mutate(fdr = p.adjust(p_value, "BH")) %>%
  arrange(desc(abs(spearman_rho)))
write.csv(cor_df, file.path(OUT, "fig16_5_regulon_viral_correlation_table.csv"), row.names = FALSE)
cat("\nTop正相关:\n"); print(head(cor_df, 8))
cat("\nTop负相关:\n"); print(tail(cor_df, 8))

top <- bind_rows(slice_head(cor_df, n = 10), slice_tail(cor_df, n = 10))
p <- ggplot(top, aes(x = reorder(regulon, spearman_rho), y = spearman_rho,
                     fill = spearman_rho > 0)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
  labs(x = "Regulon", y = "Spearman rho (vs viral UMIs, infected cells)",
       title = "Regulon activity associated with viral load") +
  theme_bw() + theme(axis.text.y = element_text(size = 8))
save_figs(p, "fig16_5_regulon_viral_correlation", 8, 8)
cat("\n完成: fig16_5 + 相关性表\n")
