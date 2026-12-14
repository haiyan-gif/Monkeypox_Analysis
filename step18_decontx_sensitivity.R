#!/usr/bin/env Rscript
# ============================================================
# step18: DecontX 敏感性分析 —— 去污染前后 DEG/ISG 趋势一致性
# 回答审稿人: "DecontX 矫正是否引入人工假象?"
# 设计: 同一批细胞、同一对比 (感染 vs 旁观), 分别在 RNA(原始)
#       与 DecontRNA(去污染) 两个 assay 上重跑 step9 的核心分析:
#       (1) 每细胞类型 DEG 的 log2FC Spearman 相关 + top500 重叠率
#       (2) ISG module score 的 infected-bystander 差值在两 assay 间的一致性
# 注意: DecontRNA 仅存在于背景率>=1e-4 的样本 (本项目 5 个 MPXV 样本)
# 环境: ~/r_env/bin/Rscript step18_decontx_sensitivity.R
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2); library(patchwork)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
has_dc <- "DecontRNA" %in% names(obj@assays)
stopifnot(has_dc)
## 有 DecontX 的样本 = DecontRNA assay 里非零细胞所在的 orig.ident
dc_cells <- colnames(obj)[colSums(GetAssayData(obj, assay="DecontRNA", layer="counts")) > 0]
dc_samples <- unique(obj$orig.ident[colnames(obj) %in% dc_cells])
cat("DecontX 覆盖样本:", paste(dc_samples, collapse=", "), "\n")

obj <- subset(obj, subset = orig.ident %in% dc_samples & stage %in% c("Vesicle","Pustule","Crust"))
obj$stage <- factor(as.character(obj$stage), levels=c("Vesicle","Pustule","Crust"))
DefaultAssay(obj) <- "RNA"

## 代表性细胞类型: 覆盖上皮/基质/免疫 + 感染率高的 KC
CTS <- intersect(c("KC_Spinous_Activated","KC_Activated_Inflamed","Mac_inflammatory",
                   "Mac_M2","Monocytes","Neutrophils","CD8_T_effector","Fibroblast"),
                 unique(obj$cell_type_fine))
cat("分析细胞类型:", paste(CTS, collapse=", "), "\n")

run_degs <- function(assay) {
  DefaultAssay(obj) <<- assay
  res <- list()
  for (ct in CTS) {
    sub <- subset(obj, subset = cell_type_fine == ct)
    if (sum(sub$infected_final) < 30 || sum(!sub$infected_final) < 30) next
    sub <- NormalizeData(sub, verbose = FALSE)
    Idents(sub) <- ifelse(sub$infected_final, "infected", "bystander")
    deg <- tryCatch(FindMarkers(sub, ident.1="infected", ident.2="bystander",
                  min.pct=0.1, logfc.threshold=0.1, test.use="wilcox", verbose=FALSE),
                  error=function(e) NULL)
    if (!is.null(deg) && nrow(deg) > 0) { deg$gene <- rownames(deg); deg$cell_type <- ct; res[[ct]] <- deg }
  }
  bind_rows(res)
}

cat("跑 RNA(原始) assay...\n")
deg_raw <- run_degs("RNA")
cat("跑 DecontRNA(去污染) assay...\n")
deg_dc  <- run_degs("DecontRNA")

## (1) 一致性: log2FC Spearman + top500 重叠
stab <- inner_join(deg_raw, deg_dc, by=c("gene","cell_type"), suffix=c("_raw","_dc")) %>%
  group_by(cell_type) %>%
  summarise(rho_log2FC = round(cor(avg_log2FC_raw, avg_log2FC_dc, method="spearman"), 3),
            n_shared = n(),
            top500_raw = list(gene[rank(-abs(avg_log2FC_raw)) <= 500]),
            top500_dc  = list(gene[rank(-abs(avg_log2FC_dc))  <= 500]), .groups="drop") %>%
  mutate(top500_overlap = round(mapply(function(a,b) length(intersect(a,b))/500, top500_raw, top500_dc), 3)) %>%
  select(-top500_raw, -top500_dc)
write.csv(stab, file.path(RES, "step18_decontx_consistency_summary.csv"), row.names=FALSE)
write.csv(deg_raw, file.path(OUT, "step18_DEG_raw_assay.csv"), row.names=FALSE)
write.csv(deg_dc,  file.path(OUT, "step18_DEG_decontX_assay.csv"), row.names=FALSE)
print(stab)

## fig18_1: log2FC 散点 (每细胞类型一小图)
cmp <- inner_join(deg_raw, deg_dc, by=c("gene","cell_type"), suffix=c("_raw","_dc"))
rho_lab <- cmp %>% group_by(cell_type) %>%
  summarise(rho = round(cor(avg_log2FC_raw, avg_log2FC_dc, method="spearman"), 2), .groups="drop")
p1 <- ggplot(cmp, aes(x=avg_log2FC_raw, y=avg_log2FC_dc)) +
  geom_point(size=0.5, alpha=0.3, color="grey50") +
  geom_abline(slope=1, intercept=0, color="#B2182B", linetype=2) +
  geom_text(data=rho_lab, aes(x=-Inf, y=Inf, label=paste0("rho=",rho)),
            hjust=-0.1, vjust=1.5, inherit.aes=FALSE, size=3.5) +
  facet_wrap(~cell_type, ncol=4, scales="free") +
  labs(x="log2FC (raw RNA assay)", y="log2FC (DecontX assay)",
       title="DEG consistency between raw and DecontX-corrected counts",
       subtitle="Infected vs bystander, per cell type; dashed line = identity") +
  theme_bw() + theme(axis.text=element_text(size=7))
save_figs(p1, "fig18_1_decontx_DEG_consistency", 12, 8)

## (2) ISG score 两 assay 一致性
isg_plot <- list(); isg_tab <- list()
for (assay in c("RNA","DecontRNA")) {
  DefaultAssay(obj) <- assay
  sub <- NormalizeData(obj, verbose=FALSE)
  gg  <- intersect(ISG, rownames(sub))
  sub <- AddModuleScore(sub, features=list(gg), name="ISGsens", assay=assay)
  md <- sub@meta.data
  md$assay <- assay
  isg_plot[[assay]] <- md
  isg_tab[[assay]] <- md %>% filter(!is.na(ISGsens1)) %>%
    group_by(cell_type_fine, infected_final) %>%
    summarise(m=mean(ISGsens1), .groups="drop") %>% mutate(assay=assay)
}
isg_long <- bind_rows(isg_plot)
isg_delta <- bind_rows(isg_tab) %>%
  tidyr::pivot_wider(names_from=infected_final, values_from=m) %>%
  mutate(delta = `TRUE` - `FALSE`)
p2 <- ggplot(isg_long, aes(x=cell_type_fine, y=ISGsens1, fill=infected_final)) +
  geom_boxplot(outlier.size=0.1, linewidth=0.3) +
  coord_flip() + facet_wrap(~assay, ncol=2) +
  scale_fill_manual(values=c("grey75","#D95F02")) +
  labs(x="", y="ISG module score", fill="Infected",
       title="ISG score before vs after DecontX") +
  theme_bw() + theme(axis.text.y=element_text(size=6), legend.position="top")
save_figs(p2, "fig18_2_decontx_ISG_score", 11, 10)
write.csv(isg_delta, file.path(RES, "step18_ISG_delta_by_assay.csv"), row.names=FALSE)

cat("\n===== 结论判读 =====\n")
cat("若 rho_log2FC 普遍 >0.95 且 top500_overlap >0.9, 且 ISG delta 两 assay 同号同量级,\n")
cat("则可在 Response 中写: 去污染不改变生物学结论, 仅影响幅度.\n")
cat("完成: fig18_1/2 + step18_*.csv\n")
