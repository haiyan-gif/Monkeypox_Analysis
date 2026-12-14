#!/usr/bin/env Rscript
# ============================================================
# step3: BAM 每细胞病毒 reads 位置多样性（真感染 vs 碎片裁决）
# 判据：unique_positions 多 / 覆盖窗口广 = 真感染；单一位置 = 环境碎片
# 用法: ~/r_env/bin/Rscript step3_bam_diversity.R（约10-30分钟，建议screen）
# ============================================================
suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(Matrix)
  library(Seurat)
})

BASE    <- "/home/luhf/mpxv"
SAMPLES <- c("MPXV_5", "MPXV_6")
VIRAL   <- "^MPXV"
GENOME  <- "NC_063383.1"
GENLEN  <- 197209
BINW    <- 10000   # 10kb 窗口

for (s in SAMPLES) {
  cat(sprintf("\n================ %s ================\n", s))
  bam <- file.path(BASE, paste0(s, "_count"), "outs",
                   "possorted_genome_bam.bam")

  # 只扫病毒基因组区域，提取比对位置 + 细胞条形码(CB)
  param <- ScanBamParam(
    which = GRanges(GENOME, IRanges(1, GENLEN)),
    what  = c("pos", "strand"),
    tag   = "CB"
  )
  aln  <- scanBam(bam, param = param)[[1]]
  pos  <- aln$pos
  cb   <- aln$tag$CB
  keep <- !is.na(cb) & !is.na(pos)
  pos  <- pos[keep]; cb <- cb[keep]
  cat(sprintf("病毒 reads 总数: %d（带CB: %d）\n", length(keep), sum(keep)))

  # 每细胞统计
  cells <- split(pos, cb)
  stats <- t(vapply(cells, function(p) {
    c(n_reads = length(p),
      n_pos   = length(unique(p)),
      span    = max(p) - min(p) + 1,
      n_bins  = length(unique(p %/% BINW)))
  }, numeric(4)))
  st <- as.data.frame(stats)
  st$CB <- rownames(st)

  # 读 filtered 矩阵建对象（与 step2 同序）
  fdir <- file.path(BASE, paste0(s, "_count"), "outs",
                    "filtered_feature_bc_matrix")
  obj <- CreateSeuratObject(Read10X(fdir), project = s)
  obj$k <- as.numeric(Matrix::colSums(
    GetAssayData(obj, slot = "counts")[
      grep(VIRAL, rownames(obj)), , drop = FALSE]))

  # 合并 BAM 统计（Seurat barcode 与 BAM 的 CB 一致，如 AAACCTGAGC-1）
  m <- match(colnames(obj), st$CB)
  obj$viral_reads  <- st$n_reads[m]
  obj$viral_n_pos  <- st$n_pos[m]
  obj$viral_span   <- st$span[m]
  obj$viral_n_bins <- st$n_bins[m]
  for (cc in c("viral_reads", "viral_n_pos", "viral_span", "viral_n_bins")) {
    obj[[cc]][is.na(obj[[cc]])] <- 0
  }

  # 多样性分数：唯一位置数 / reads 数（接近1=每条read不同位置；极低=碎片/PCR堆积）
  obj$diversity <- ifelse(obj$viral_reads >= 2,
                          obj$viral_n_pos / obj$viral_reads, NA)

  # step2 标签（同序读取，直接对应）
  step2 <- readRDS(file.path(BASE, "results/step2_comparison.rds"))[[s]]
  obj$status_emp <- step2$status_emp

  cat("--- 多样性中位数（仅病毒+细胞，按 status_emp 分组）---\n")
  md <- obj@meta.data[obj$k > 0, ]
  print(aggregate(cbind(viral_n_pos, viral_n_bins, diversity) ~ status_emp,
                  data = md, FUN = function(x) round(median(x, na.rm = TRUE), 2)))

  saveRDS(obj, file.path(BASE, paste0("results/step3_", s, ".rds")))
  write.csv(obj@meta.data,
            file.path(BASE, paste0("results/step3_", s, "_cellstats.csv")))
  cat(sprintf("已存: results/step3_%s.rds + cellstats.csv\n", s))
}

cat("\n完成。判读：confident 组应呈高多样性（n_bins中位数大），ambient_like 若多样性也低则坐实碎片身份\n")
