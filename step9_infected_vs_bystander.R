#!/usr/bin/env Rscript
# ============================================================
# step9: 感染 vs 旁观 差异表达分析（同细胞类型内比较）
# 回答: 被感染细胞发生了什么? ISG激活程度? 
# 用法: screen挂后台 ~/r_env/bin/Rscript step9_infected_vs_bystander.R
# 预计: 30-60分钟
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2)
})
BASE <- "/home/luhf/mpxv"
obj <- readRDS(file.path(BASE, "results/annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
obj$stage <- factor(obj$stage, levels = c("Normal","Vesicle","Pustule","Crust"))
DefaultAssay(obj) <- "RNA"

# 只在感染样本的细胞中比较（NC全是未感染，无比较意义）
obj_inf <- subset(obj, subset = stage %in% c("Vesicle","Pustule","Crust"))
cat("感染样本细胞数:", ncol(obj_inf), "\n")

# ---- ISG 基因集 ----
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")
have_isg <- ISG[ISG %in% rownames(obj_inf)]
obj_inf <- AddModuleScore(obj_inf, features = list(have_isg),
                          name = "ISG_score", assay = "RNA")

# ---- 逐细胞类型: DEG + ISG比较 ----
cts <- names(which(table(obj_inf$cell_type_fine) >= 200))
min_inf <- 30   # 该类型至少30个感染细胞才做DEG

deg_all <- list()
isg_tab <- list()

for (ct in cts) {
  sub <- subset(obj_inf, subset = cell_type_fine == ct)
  n_inf  <- sum(sub$infected_final)
  n_uninf <- sum(!sub$infected_final)
  if (n_inf < min_inf || n_uninf < 30) next

  cat(sprintf("[%s] 感染 %d vs 未感染 %d，计算DEG...\n", ct, n_inf, n_uninf))
  sub <- NormalizeData(sub, verbose = FALSE)
  Idents(sub) <- ifelse(sub$infected_final, "infected", "bystander")

  deg <- tryCatch(
    FindMarkers(sub, ident.1 = "infected", ident.2 = "bystander",
                min.pct = 0.1, logfc.threshold = 0.25,
                test.use = "wilcox", verbose = FALSE),
    error = function(e) NULL)
  if (!is.null(deg) && nrow(deg) > 0) {
    deg$gene <- rownames(deg)
    deg$cell_type <- ct
    deg_all[[ct]] <- deg
  }

  # ISG score 比较（Wilcoxon）
  md <- sub@meta.data
  wt <- wilcox.test(md$ISG_score1[md$infected_final],
                    md$ISG_score1[!md$infected_final])
  isg_tab[[ct]] <- data.frame(
    cell_type = ct,
    ISG_infected = round(mean(md$ISG_score1[md$infected_final]), 3),
    ISG_bystander = round(mean(md$ISG_score1[!md$infected_final]), 3),
    p_value = signif(wt$p.value, 3))
  rm(sub); gc()
}

# ---- 汇总输出 ----
deg_df <- do.call(rbind, deg_all)
write.csv(deg_df, file.path(BASE, "results/step9_DEG_infected_vs_bystander.csv"),
          row.names = FALSE)
isg_df <- do.call(rbind, isg_tab)
write.csv(isg_df, file.path(BASE, "results/step9_ISG_by_celltype.csv"),
          row.names = FALSE)
saveRDS(obj_inf, file.path(BASE, "results/step9_object_with_ISG.rds"))

# ---- 图1: ISG score 感染 vs 旁观（分细胞类型）----
p1 <- ggplot(obj_inf@meta.data, aes(x = cell_type_fine, y = ISG_score1,
              fill = infected_final)) +
  geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
  coord_flip() + scale_fill_manual(values = c("grey70","#D95F02"),
    labels = c("旁观","感染")) +
  labs(y = "ISG module score", x = "", fill = "") +
  theme_bw() + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(BASE, "results/fig9_1_ISG_infected_vs_bystander.png"),
       p1, width = 9, height = 9, dpi = 200)
ggsave(file.path(BASE, "results/fig9_1_ISG_infected_vs_bystander.pdf"),
       p1, width = 9, height = 9)

# ---- 图2: 各类型 top DEG 数量（up/down）----
top_summary <- deg_df %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cell_type, direction = ifelse(avg_log2FC > 0, "up_in_infected","down_in_infected")) %>%
  summarise(n = n(), .groups = "drop")
p2 <- ggplot(top_summary, aes(x = cell_type, y = n, fill = direction)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = c("down_in_infected"="#2166AC","up_in_infected"="#B2182B")) +
  labs(y = "显著DEG数 (FDR<0.05)", x = "", fill = "") + theme_bw() +
  theme(axis.text.y = element_text(size = 7))
ggsave(file.path(BASE, "results/fig9_2_DEG_counts.png"),
       p2, width = 8, height = 8, dpi = 200)

cat("\n===== ISG score 感染 vs 旁观 =====\n")
print(isg_df %>% arrange(p_value))
cat("\n完成: step9_DEG_infected_vs_bystander.csv + fig9_1 + fig9_2\n")
