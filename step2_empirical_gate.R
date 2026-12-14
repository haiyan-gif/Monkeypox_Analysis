#!/usr/bin/env Rscript
# ============================================================
# step2: 经验分布门控（每液滴模型）——病毒判定主标准
# 对比：严格二项模型 vs 经验分布模型
# 用法: ~/r_env/bin/Rscript step2_empirical_gate.R
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

BASE    <- "/home/luhf/mpxv"
SAMPLES <- c("MPXV_5", "MPXV_6")
VIRAL   <- "^MPXV"
FDR     <- 0.01

bg_table <- read.csv(file.path(BASE, "results/ambient_baseline.csv"))
bg_rates <- with(bg_table, empty_viral_UMI / empty_total_UMI)
names(bg_rates) <- bg_table$sample

get_empty_viral_dist <- function(sample_id, umi_cutoff = 100) {
  raw_dir <- file.path(BASE, paste0(sample_id, "_count"), "outs",
                       "raw_feature_bc_matrix")
  m <- Read10X(raw_dir)
  rownames(m) <- gsub("_", "-", rownames(m))
  vrow <- grep(VIRAL, rownames(m), value = TRUE)
  cs <- Matrix::colSums(m)
  sub <- m[vrow, cs < umi_cutoff, drop = FALSE]
  as.numeric(Matrix::colSums(sub))
}

compare <- list()
for (s in SAMPLES) {
  cat(sprintf("\n================ %s (bg=%.6f) ================\n",
              s, bg_rates[s]))
  fdir <- file.path(BASE, paste0(s, "_count"), "outs",
                    "filtered_feature_bc_matrix")
  obj <- CreateSeuratObject(Read10X(fdir), project = s)
  vc  <- GetAssayData(obj, slot = "counts", assay = "RNA")
  vg  <- grep(VIRAL, rownames(vc), value = TRUE)
  k   <- as.numeric(Matrix::colSums(vc[vg, , drop = FALSE]))

  ev <- get_empty_viral_dist(s)
  cat(sprintf("空液滴数: %d | 空液滴病毒UMI: >=1:%d  >=3:%d  >=10:%d\n",
              length(ev), sum(ev >= 1), sum(ev >= 3), sum(ev >= 10)))

  p_emp <- sapply(k, function(ki) if (ki == 0) 1 else mean(ev >= ki))
  fdr_emp <- p.adjust(p_emp, method = "BH")

  bg <- bg_rates[s]
  if (bg == 0) {
    p_bin <- ifelse(k > 0, 0, 1)
  } else {
    p_bin <- pbinom(k - 1, size = obj$nCount_RNA, prob = bg, lower.tail = FALSE)
  }
  fdr_bin <- p.adjust(p_bin, method = "BH")

  status_emp <- ifelse(fdr_emp < FDR & k >= 3, "confident",
                ifelse(fdr_emp < FDR & k >= 2, "probable",
                ifelse(k >= 1, "ambient_like", "negative")))
  status_bin <- ifelse(fdr_bin < FDR & k >= 3, "confident",
                ifelse(fdr_bin < FDR & k >= 2, "probable",
                ifelse(k >= 1, "ambient_like", "negative")))

  compare[[s]] <- data.frame(
    sample = s, total_cells = ncol(obj), k = k,
    p_emp = p_emp, fdr_emp = fdr_emp,
    p_bin = p_bin, fdr_bin = fdr_bin,
    status_emp = status_emp, status_bin = status_bin
  )

  cat(sprintf(">>> 经验模型: confident %d | probable %d | ambient_like %d\n",
              sum(status_emp == "confident"), sum(status_emp == "probable"),
              sum(status_emp == "ambient_like")))
  cat(sprintf(">>> 二项模型: confident %d\n", sum(status_bin == "confident")))
}

df <- do.call(rbind, compare)
write.csv(df, file.path(BASE, "results/step2_empirical_vs_binomial.csv"),
          row.names = FALSE)
saveRDS(compare, file.path(BASE, "results/step2_comparison.rds"))

cat("\n===== 汇总对比 =====\n")
for (s in SAMPLES) {
  d <- compare[[s]]
  cat(sprintf("%s: 经验confident=%d | 二项confident=%d | 原始病毒+=%d\n",
              s, sum(d$status_emp == "confident"),
              sum(d$status_bin == "confident"), sum(d$k > 0)))
}
cat("\n输出: results/step2_empirical_vs_binomial.csv\n")
