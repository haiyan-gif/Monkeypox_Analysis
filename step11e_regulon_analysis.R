#!/usr/bin/env Rscript
# ============================================================
# step11e v3: regulon 活性分析（绕开无名首列，直接行名索引）
# 用法: ~/r_env/bin/Rscript step11e_regulon_analysis.R
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
save_figs <- function(p, name, w, h) {
  ggsave(file.path(BASE, "results", paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(BASE, "results", paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")

auc  <- read.csv(file.path(BASE, "pyscenic/auc_mtx.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE)
meta <- read.csv(file.path(BASE, "pyscenic/meta_for_grn.csv"),
                 stringsAsFactors = FALSE, row.names = 1)

# regulon 名剥 "(+)" 后缀，转到行名（避开无名首列）
rn  <- sub("\\(\\+\\)$", "", as.character(auc[,1]))
mat <- auc[, -1, drop = FALSE]
rownames(mat) <- rn
common <- intersect(colnames(mat), rownames(meta))
mat  <- mat[, common, drop = FALSE]
meta <- meta[common, , drop = FALSE]
cat("regulons:", nrow(mat), " cells:", ncol(mat), "\n")

FOCUS <- c("STAT1","IRF7","IRF9","IRF3","STAT2","STAT3","NFKB1","RELA","IRF1",
           "JUN","FOS","CEBPB","CEBPA","KLF4","SPI1","EGR1",
           "HIF1A","XBP1","ATF3","DDIT3","NFKB2","ATF4","ATF5","BACH1","BHLHE40")
focus_have <- intersect(FOCUS, rownames(mat))
cat("匹配到关注 regulon:", paste(focus_have, collapse = ", "), "\n")
stopifnot(length(focus_have) > 0)

df <- mat[focus_have, , drop = FALSE]
df <- as.data.frame(t(df))
df$cell <- rownames(df)
md <- meta %>% tibble::rownames_to_column("cell")
long <- df %>% pivot_longer(-cell, names_to = "regulon", values_to = "auc") %>%
  left_join(md %>% select(cell, stage, infected_final), by = "cell")
long$stage <- factor(long$stage, levels = stages)

inf <- long %>% filter(stage != "Normal")
p1 <- ggplot(inf, aes(x = regulon, y = auc, fill = infected_final)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  scale_fill_manual(values = c("FALSE"="grey75","TRUE"="#D95F02")) +
  coord_flip() + labs(y = "Regulon activity (AUC)", x = "", fill = "Infected") +
  theme_bw() + theme(axis.text.y = element_text(size = 8))
save_figs(p1, "fig11_1_regulon_infected_vs_bystander", 9, 9)

p2 <- ggplot(long, aes(x = stage, y = auc, group = regulon, color = regulon)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  facet_wrap(~ regulon, scales = "free_y", ncol = 5) +
  labs(y = "Regulon activity (AUC)") + theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
save_figs(p2, "fig11_2_regulon_stage_trajectory", 15, 11)

tab <- inf %>% group_by(regulon) %>%
  summarise(p = tryCatch(wilcox.test(auc[infected_final], auc[!infected_final])$p.value,
                         error = function(e) NA),
            auc_inf = round(mean(auc[infected_final]), 4),
            auc_by  = round(mean(auc[!infected_final]), 4), .groups = "drop") %>%
  mutate(fdr = p.adjust(p, "BH"), log2FC = round(log2(auc_inf / auc_by), 3)) %>%
  arrange(fdr)
write.csv(tab, file.path(BASE, "results/step11_regulon_infected_vs_bystander.csv"),
          row.names = FALSE)
print(tab)

traj <- long %>% group_by(regulon, stage) %>%
  summarise(mean_auc = round(mean(auc), 4), .groups = "drop") %>%
  pivot_wider(names_from = stage, values_from = mean_auc)
write.csv(traj, file.path(BASE, "results/step11_regulon_auc_by_stage.csv"),
          row.names = FALSE)

cat("\n完成: fig11_1 + fig11_2 + 两张表\n")
