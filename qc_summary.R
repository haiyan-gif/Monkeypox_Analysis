#!/usr/bin/env Rscript
# ============================================================
# qc_summary.R: 样本级 QC 汇总表 (配合 step4_final_pipeline.R 产出)
# 输入: results/final_cell_labels.csv (QC后) + filtered_feature_bc_matrix (QC前)
# 输出: results/QC_summary.tsv
# 用法: ~/r_env/bin/Rscript qc_summary.R   (约 2-5 分钟)
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

BASE <- "/home/luhf/mpxv"

STAGES <- c(NC_1="Normal", NC_2="Normal", NC_3="Normal",
            MPXV_2="Vesicle", MPXV_5="Vesicle",
            MPXV_1="Pustule", MPXV_6="Pustule",
            MPXV_3="Crust",   MPXV_4="Crust")
SAMPLES <- names(STAGES)

# ---------- 1. QC 后统计 (读 step4 的细胞标签表, 轻量) ----------
meta <- read.csv(file.path(BASE, "results/final_cell_labels.csv"),
                 check.names = FALSE)
# orig.ident = 样本名 (CreateSeuratObject 的 project)
after <- do.call(rbind, lapply(SAMPLES, function(s) {
  m <- meta[meta$orig.ident == s, ]
  data.frame(
    sample              = s,
    stage               = unname(STAGES[s]),
    cells_after_filter  = nrow(m),
    median_nFeature_RNA = round(median(m$nFeature_RNA), 1),
    IQR_nFeature_RNA    = round(IQR(m$nFeature_RNA), 1),
    median_percent_mt   = round(median(m$percent.mt), 2),
    IQR_percent_mt      = round(IQR(m$percent.mt), 2),
    # 顺带交叉核对感染判定 (与 final_infection_summary.csv 对账)
    virus_reads_cells   = sum(m$k > 0),
    confident_cells     = sum(m$infection == "confident"),
    rescued_cells       = sum(m$infection == "rescued"),
    final_infected      = sum(m$infected_final),
    stringsAsFactors    = FALSE)
}))
rownames(after) <- NULL

# ---------- 2. QC 前统计 (回读 10X 矩阵) ----------
before <- do.call(rbind, lapply(SAMPLES, function(s) {
  cat(sprintf("[读取] %s ...\n", s))
  m  <- Read10X(file.path(BASE, paste0(s, "_count"), "outs",
                          "filtered_feature_bc_matrix"))
  mt <- grep("^MT-", rownames(m), value = TRUE)
  nf <- Matrix::colSums(m > 0)
  pm <- 100 * Matrix::colSums(m[mt, , drop = FALSE]) / Matrix::colSums(m)
  data.frame(
    sample                = s,
    cells_before_filter   = ncol(m),
    prefilter_median_nFeature = round(median(nf), 1),
    prefilter_median_pct_mt   = round(median(pm), 2),
    stringsAsFactors      = FALSE)
}))
rownames(before) <- NULL

# ---------- 3. 合并 (按 sample; stage 从 after 带出) ----------
qc <- merge(before, after, by = "sample", sort = FALSE)
qc$pct_filtered <- round(100 * (1 - qc$cells_after_filter / qc$cells_before_filter), 2)
qc <- qc[, c("sample","stage",
             "cells_before_filter","cells_after_filter","pct_filtered",
             "prefilter_median_nFeature","median_nFeature_RNA","IQR_nFeature_RNA",
             "prefilter_median_pct_mt","median_percent_mt","IQR_percent_mt",
             "virus_reads_cells","confident_cells","rescued_cells","final_infected")]

out <- file.path(BASE, "results/QC_summary.tsv")
write.table(qc, out, sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== QC 汇总 (已写入", out, ") =====\n")
print(qc, row.names = FALSE)

# 与 step4 的感染总表对账
sm <- read.csv(file.path(BASE, "results/final_infection_summary.csv"))
chk <- merge(sm, qc[, c("sample","virus_reads_cells","confident_cells",
                        "rescued_cells","final_infected")], by = "sample")
stopifnot(all(chk$virus_positive == chk$virus_reads_cells),
          all(chk$confident     == chk$confident_cells),
          all(chk$rescued       == chk$rescued_cells),
          all(chk$final_infected.x == chk$final_infected.y))
cat("\n对账通过: 与 final_infection_summary.csv 完全一致\n")
