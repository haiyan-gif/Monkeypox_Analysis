#!/usr/bin/env Rscript
# ============================================================
# step22a: 数据准备 (正常环境, 用 Seurat)
#   读对象 -> 分组降采样 -> 导出 6 组 counts+meta 到 step22_prep.rds
# 环境: micromamba run -p ~/r_cc ~/r_cc/bin/Rscript step22a_prepare.R (1-2分钟)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
stages <- c("Vesicle","Pustule","Crust")
states <- c("infected","bystander")

obj <- readRDS(file.path(RES, "annotated_fine.rds"))
obj@graphs$RNA_nn <- NULL
obj@graphs$RNA_snn <- NULL
obj <- subset(obj, subset = use_in_analysis & stage %in% stages)
obj$stage <- factor(as.character(obj$stage), levels = stages)
obj$state <- ifelse(obj$infected_final, "infected", "bystander")

set.seed(42)
md <- obj@meta.data
md$cell_id <- rownames(md)
keep <- md %>% group_by(stage, state, cell_type_fine) %>%
  slice_sample(n = 1500) %>% ungroup() %>% pull(cell_id)
obj <- subset(obj, cells = keep)

groups <- list()
for (st in stages) {
  for (state in states) {
    tag <- paste0(st, "_", state)
    cells <- colnames(obj)[obj$stage == st & obj$state == state]
    if (length(cells) < 200) { cat("跳过:", tag, "\n"); next }
    sub <- subset(obj, cells = cells)
    sub <- NormalizeData(sub, verbose = FALSE)
    ok_types <- names(which(table(sub$cell_type_fine) >= 10))
    sub <- subset(sub, subset = cell_type_fine %in% ok_types)
    if (ncol(sub) < 200 || length(ok_types) < 5) { cat("跳过(过少):", tag, "\n"); next }
    meta <- sub@meta.data
    meta$cell_type_fine <- factor(as.character(meta$cell_type_fine), levels = ok_types)
    groups[[tag]] <- list(counts = GetAssayData(sub, layer = "counts", assay = "RNA"),
                          meta = meta)
    cat("准备:", tag, ncol(sub), "细胞", length(ok_types), "类型\n")
  }
}
saveRDS(groups, file.path(RES, "step22_prep.rds"))
cat("完成: step22_prep.rds (", length(groups), "组 )\n")
