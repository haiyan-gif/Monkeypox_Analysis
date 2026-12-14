#!/usr/bin/env Rscript
# ============================================================
# step10a (新增, 两步法之一步): 导出四期 CellChat 建网输入
# 背景: Linux 上 Seurat v5 与 CellChat 的 Matrix 版本冲突, 无法同环境跑 step10。
# 改用已验证的两步法: 本脚本在 Seurat 环境导出 counts+meta,
# step10b 在 Windows 纯 CellChat (旧 Matrix) 环境建网 (同 step22b 套路)。
# 抽样方案与原 step10 完全一致: 每类型每期 <=2500, seed=42。
# 环境: ~/r_env/bin/Rscript step10a_export.R (Linux, 1-2分钟)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
stages <- c("Normal","Vesicle","Pustule","Crust")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
DefaultAssay(obj) <- "RNA"
obj$stage <- factor(as.character(obj$stage), levels = stages)
cat("细胞数:", ncol(obj), "\n")

set.seed(42)
md <- obj@meta.data
idx <- unlist(tapply(seq_len(nrow(md)), paste(md$stage, md$cell_type_fine),
                     function(i) sample(i, min(2500, length(i)))))
obj <- subset(obj, cells = rownames(md)[idx, ])
cat("抽样后:", ncol(obj), "\n")

groups <- list()
for (st in stages) {
  cells <- colnames(obj)[obj$stage == st]
  if (length(cells) < 200) { cat("跳过:", st, "\n"); next }
  sub <- subset(obj, cells = cells)
  ok_types <- names(which(table(sub$cell_type_fine) >= 10))
  sub <- subset(sub, subset = cell_type_fine %in% ok_types)
  meta <- sub@meta.data
  meta$cell_type_fine <- factor(as.character(meta$cell_type_fine), levels = ok_types)
  groups[[st]] <- list(counts = GetAssayData(sub, layer = "counts", assay = "RNA"),
                       meta = meta)
  cat("导出:", st, ncol(sub), "细胞", length(ok_types), "类型\n")
}
saveRDS(groups, file.path(RES, "step10_prep.rds"))
cat("完成: step10_prep.rds (", length(groups), "期 )\n")
