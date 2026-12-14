#!/usr/bin/env Rscript
# ============================================================
# step11a: 导出表达矩阵为 CSV (基因×细胞), 供 loompy 转 loom
# GRN 推断用 15,000 细胞分层抽样(AUCell 打分阶段用全细胞)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
BASE <- "/home/luhf/mpxv"
obj <- readRDS(file.path(BASE, "results/annotated_fine.rds"))
obj <- subset(obj, subset = use_in_analysis)
DefaultAssay(obj) <- "RNA"

set.seed(42)
md <- obj@meta.data
idx <- unlist(tapply(seq_len(nrow(md)), paste(md$stage, md$cell_type_fine),
                     function(i) sample(i, min(400, length(i)))))
sub <- subset(obj, cells = rownames(md)[idx])
cat("GRN 推断用细胞数:", ncol(sub), "\n")

counts <- GetAssayData(sub, layer = "counts", assay = "RNA")
# 保留表达量足够的基因 (至少 20 个细胞表达, 控制矩阵大小)
keep_g <- rowSums(counts > 0) >= 20
counts <- counts[keep_g, ]
cat("基因数:", nrow(counts), "\n")

dir.create(file.path(BASE, "pyscenic"), showWarnings = FALSE)
write.csv(as.matrix(counts), file.path(BASE, "pyscenic/expr_for_grn.csv"),
          quote = FALSE)
md_sub <- md[colnames(sub), c("stage","cell_type_fine","infected_final","k")]
write.csv(md_sub, file.path(BASE, "pyscenic/meta_for_grn.csv"), quote = FALSE)
cat("完成: pyscenic/expr_for_grn.csv + meta_for_grn.csv\n")
