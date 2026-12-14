#!/usr/bin/env Rscript
# ============================================================
# step4 v2: 9 样本全流程总装 (含标准QC过滤 nFeature>=200 & percent.mt<=25)
# 逐样本：读矩阵 -> 病毒UMI -> DecontX洗人基因(高背景) -> 经验门控 -> BAM多样性裁决
# 输出：合并 Seurat 对象（含分期注释 + 感染标签）+ 标签总表
# 用法: screen 挂后台: ~/r_env/bin/Rscript step4_final_pipeline.R
# 预计: 3-6 小时（DecontX 4个 + BAM扫描 6个）
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(celda)
  library(Matrix)
  library(Rsamtools)
  library(GenomicRanges)
})

BASE   <- "/home/luhf/mpxv"
VIRAL  <- "^MPXV"
GENOME <- "NC_063383.1"
GENLEN <- 197209
BINW   <- 10000
FDR    <- 0.01

STAGES <- c(NC_1="Normal", NC_2="Normal", NC_3="Normal",
            MPXV_2="Vesicle", MPXV_5="Vesicle",
            MPXV_1="Pustule", MPXV_6="Pustule",
            MPXV_3="Crust",   MPXV_4="Crust")
SAMPLES <- names(STAGES)

bg_table <- read.csv(file.path(BASE, "results/ambient_baseline.csv"))
bg_rates <- with(bg_table, empty_viral_UMI / empty_total_UMI)
names(bg_rates) <- bg_table$sample

# ---------- 工具函数 ----------
read_mat <- function(s) {
  Read10X(file.path(BASE, paste0(s, "_count"), "outs",
                    "filtered_feature_bc_matrix"))
}

get_empty_viral_dist <- function(s, umi_cutoff = 100) {
  m <- Read10X(file.path(BASE, paste0(s, "_count"), "outs",
                         "raw_feature_bc_matrix"))
  rownames(m) <- gsub("_", "-", rownames(m))
  cs  <- Matrix::colSums(m)
  sub <- m[grep(VIRAL, rownames(m), value = TRUE),
           cs < umi_cutoff, drop = FALSE]
  as.numeric(Matrix::colSums(sub))
}

bam_n_bins <- function(s, barcodes) {
  bam   <- file.path(BASE, paste0(s, "_count"), "outs",
                     "possorted_genome_bam.bam")
  param <- ScanBamParam(which = GRanges(GENOME, IRanges(1, GENLEN)),
                        what = "pos", tag = "CB")
  aln  <- scanBam(bam, param = param)[[1]]
  keep <- !is.na(aln$tag$CB) & !is.na(aln$pos)
  cells <- split(aln$pos[keep], aln$tag$CB[keep])
  nb <- vapply(cells, function(p) length(unique(p %/% BINW)), numeric(1))
  out <- setNames(rep(0, length(barcodes)), barcodes)
  hit <- barcodes %in% names(nb)
  out[hit] <- nb[barcodes[hit]]
  out
}

# ---------- 主循环 ----------
objs    <- list()
summary_rows <- list()

for (s in SAMPLES) {
  cat(sprintf("\n================ %s [%s] bg=%.6f ================\n",
              s, STAGES[s], bg_rates[s]))
  obj <- CreateSeuratObject(read_mat(s), project = s)
  obj$stage <- unname(STAGES[s])

  # ★ 修正 v2: 标准逐细胞 QC 过滤 (病毒判定之前执行)
  #   阈值: nFeature_RNA >= 200 且 percent.mt <= 25
  #   25% (而非惯例 20%): 保留线粒体丰富的汗腺分泌细胞与终末分化 KC (皮肤组织生理特征)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  n_before <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= 200 & percent.mt <= 25)
  cat(sprintf("[QC] %s: 过滤 %d -> %d 细胞 (nFeature>=200 & percent.mt<=25)\n",
              s, n_before, ncol(obj)))

  vc <- GetAssayData(obj, slot = "counts", assay = "RNA")
  vg <- grep(VIRAL, rownames(vc), value = TRUE)
  obj$k <- as.numeric(Matrix::colSums(vc[vg, , drop = FALSE]))
  bg  <- bg_rates[s]

  # A. DecontX 洗人基因（仅中高背景）
  if (bg >= 0.0001) {
    cat("[A] DecontX(background=空液滴)...\n")
    m <- Read10X(file.path(BASE, paste0(s, "_count"), "outs",
                           "raw_feature_bc_matrix"))
    rownames(m) <- gsub("_", "-", rownames(m))
    ec  <- m[, Matrix::colSums(m) < 100, drop = FALSE]
    sce <- as.SingleCellExperiment(obj)
    sce <- decontX(sce,
      background = SummarizedExperiment::SummarizedExperiment(
                     assays = list(counts = ec)))
    dc <- ceiling(decontXcounts(sce))
    obj[["DecontRNA"]] <- CreateAssayObject(counts = dc)
    obj$decont_viral <- as.numeric(Matrix::colSums(dc[vg, , drop = FALSE]))
  } else {
    cat("[A] 背景极低，跳过 DecontX\n")
    obj$decont_viral <- obj$k
  }

  # B. 经验分布门控
  ev <- get_empty_viral_dist(s)
  p_emp <- sapply(obj$k, function(ki) if (ki == 0) 1 else mean(ev >= ki))
  fdr_emp <- p.adjust(p_emp, method = "BH")
  obj$p_emp <- p_emp
  obj$fdr_emp <- fdr_emp

  # C. BAM 位置多样性（仅 MPXV 样本）
  if (startsWith(s, "MPXV")) {
    cat("[C] BAM 扫描病毒 reads...\n")
    obj$viral_n_bins <- bam_n_bins(s, colnames(obj))
  } else {
    obj$viral_n_bins <- 0
  }

  # D. 终判（双证据合并）
  confident <- fdr_emp < FDR & obj$k >= 3
  rescued   <- !confident & obj$k >= 2 & obj$viral_n_bins >= 3
  obj$infection <- ifelse(confident, "confident",
                   ifelse(rescued, "rescued",
                   ifelse(obj$k >= 1, "ambient_like", "negative")))
  obj$infected_final <- confident | rescued

  n_inf <- sum(obj$infected_final)
  cat(sprintf(">>> 细胞 %d | 最终感染 %d (%.1f%%)\n",
              ncol(obj), n_inf, 100 * n_inf / ncol(obj)))

  objs[[s]] <- obj
  summary_rows[[s]] <- data.frame(
    sample = s, stage = STAGES[s], total = ncol(obj),
    virus_positive = sum(obj$k > 0), confident = sum(confident),
    rescued = sum(rescued), final_infected = n_inf,
    infection_rate_pct = round(100 * n_inf / ncol(obj), 2))
  saveRDS(obj, file.path(BASE, paste0("results/step4_", s, ".rds")))
  rm(obj); gc()
}

# ---------- 合并 ----------
cat("\n================ 合并 9 样本 ================\n")
merged <- objs[[1]]
for (i in 2:length(objs)) { merged <- merge(merged, y = objs[[i]]); gc() }
merged$stage <- factor(merged$stage,
                       levels = c("Normal", "Vesicle", "Pustule", "Crust"))

saveRDS(merged, file.path(BASE, "results/merged_all_9samples.rds"))
sm <- do.call(rbind, summary_rows)
write.csv(sm, file.path(BASE, "results/final_infection_summary.csv"),
          row.names = FALSE)
write.csv(merged@meta.data,
          file.path(BASE, "results/final_cell_labels.csv"))

cat("\n===== 最终感染统计 =====\n")
print(sm)
cat("\n输出: merged_all_9samples.rds | final_infection_summary.csv | final_cell_labels.csv\n")
