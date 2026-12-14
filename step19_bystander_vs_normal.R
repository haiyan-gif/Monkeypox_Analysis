#!/usr/bin/env Rscript
# ============================================================
# step19: Bystander (MPXV 病灶内未感染细胞) vs Normal (NC 对照) 差异分析
# 回答审稿人: "旁观者细胞是否受病灶微环境影响?" —— 旁观者效应的定量证据
# 设计: 同一细胞类型内, bystander vs normal 细胞 (跨样本, 同类型比较,
#       组成混杂最小化; 差异反映病灶微环境暴露效应)
# 输出: fig19_1 ISG score 箱线图 / fig19_2 DEG 计数条形图 / DEG 全表
# 环境: ~/r_env/bin/Rscript step19_bystander_vs_normal.R
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(tidyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
stages <- c("Normal","Vesicle","Pustule","Crust")
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
## 旧版对象 graph 矩阵缺行名, SeuratObject 5.x subset 时报错, 先清除
obj@graphs$RNA_nn <- NULL
obj@graphs$RNA_snn <- NULL
obj <- subset(obj, subset = use_in_analysis)
obj$stage <- factor(as.character(obj$stage), levels=stages)
DefaultAssay(obj) <- "RNA"

## 分组: NC 全部细胞 = Normal; MPXV 病灶内未感染 = Bystander
obj$group_byst <- ifelse(obj$stage == "Normal", "Normal",
                  ifelse(!obj$infected_final, "Bystander", NA_character_))
obj <- subset(obj, cells = colnames(obj)[!is.na(obj$group_byst)])
obj$group_byst <- factor(obj$group_byst, levels=c("Normal","Bystander"))
cat("Normal 细胞:", sum(obj$group_byst=="Normal"),
    " Bystander 细胞:", sum(obj$group_byst=="Bystander"), "\n")

obj <- NormalizeData(obj, verbose=FALSE)
gg <- intersect(ISG, rownames(obj))
obj <- AddModuleScore(obj, features=list(gg), name="ISG_by")

## fig19_1: ISG score, bystander vs normal, 按 stage 展示 bystander 的病灶来源
md <- obj@meta.data %>% filter(!is.na(ISG_by1))
p1 <- ggplot(md, aes(x=cell_type_fine, y=ISG_by1, fill=group_byst)) +
  geom_boxplot(outlier.size=0.1, linewidth=0.3) +
  coord_flip() +
  scale_fill_manual(values=c(Normal="#66A61E", Bystander="#7570B3")) +
  labs(x="", y="ISG module score", fill="",
       title="Bystander cells in lesions vs matched cells in normal skin",
       subtitle="Bystander = MPXV lesion cells not classified as infected") +
  theme_bw() + theme(axis.text.y=element_text(size=7), legend.position="top")
save_figs(p1, "fig19_1_bystander_vs_normal_ISG", 9, 11)
write.csv(md %>% group_by(cell_type_fine, group_byst, stage) %>%
            summarise(ISG_mean=round(mean(ISG_by1),3), n=n(), .groups="drop"),
          file.path(OUT, "fig19_1_ISG_bystander_normal_table.csv"), row.names=FALSE)

## 逐类型 DEG: bystander vs normal
cts <- names(which(table(obj$cell_type_fine, obj$group_byst)[, "Bystander"] >= 50 &
                   table(obj$cell_type_fine, obj$group_byst)[, "Normal"] >= 50))
deg_all <- list()
for (ct in cts) {
  sub <- subset(obj, subset = cell_type_fine == ct)
  Idents(sub) <- "group_byst"
  deg <- tryCatch(FindMarkers(sub, ident.1="Bystander", ident.2="Normal",
                min.pct=0.1, logfc.threshold=0.25, test.use="wilcox", verbose=FALSE),
                error=function(e) NULL)
  if (!is.null(deg) && nrow(deg) > 0) {
    deg$gene <- rownames(deg); deg$cell_type <- ct
    deg_all[[ct]] <- deg
    cat(sprintf("[%s] DEGs (FDR<0.05): %d\n", ct, sum(deg$p_val_adj<0.05)))
  }
}
deg_df <- bind_rows(deg_all)
write.csv(deg_df, file.path(RES, "step19_DEG_bystander_vs_normal.csv"), row.names=FALSE)

## fig19_2: DEG 计数
sm <- deg_df %>% filter(p_val_adj < 0.05) %>%
  mutate(dir = ifelse(avg_log2FC > 0, "up_in_bystander", "down_in_bystander")) %>%
  group_by(cell_type, dir) %>% summarise(n=n(), .groups="drop")
p2 <- ggplot(sm, aes(x=reorder(cell_type, n), y=n, fill=dir)) +
  geom_col(position="dodge") + coord_flip() +
  scale_fill_manual(values=c(up_in_bystander="#B2182B", down_in_bystander="#2166AC")) +
  labs(x="", y="Significant DEGs (FDR<0.05)", fill="",
       title="Transcriptional impact of lesion microenvironment on bystander cells") +
  theme_bw() + theme(axis.text.y=element_text(size=8))
save_figs(p2, "fig19_2_bystander_vs_normal_DEG_counts", 8, 8)
write.csv(sm, file.path(OUT, "fig19_2_DEG_counts_table.csv"), row.names=FALSE)

cat("\n完成: fig19_1/2 + step19_DEG_bystander_vs_normal.csv\n")
