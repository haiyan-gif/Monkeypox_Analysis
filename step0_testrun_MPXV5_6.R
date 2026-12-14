#!/usr/bin/env Rscript
# ============================================================
# MPXV 双样本试跑：MPXV_5（极低背景）+ MPXV_6（高背景）
# 用法: ~/r_env/bin/Rscript step0_testrun_MPXV5_6.R
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(celda)
  library(Matrix)
})

BASE    <- "/home/luhf/mpxv"
SAMPLES <- c("MPXV_5", "MPXV_6")
VIRAL   <- "^MPXV"          # 前缀匹配（Seurat会把下划线换成横线，MPXV_genome -> MPXV-genome）
FDR     <- 0.01

bg_table <- read.csv(file.path(BASE, "results/ambient_baseline.csv"))
bg_rates <- with(bg_table, empty_viral_UMI / empty_total_UMI)
names(bg_rates) <- bg_table$sample

extract_empty_droplets <- function(raw_dir, umi_cutoff = 100) {
  m  <- Read10X(raw_dir)
  cs <- Matrix::colSums(m)
  m[, cs < umi_cutoff, drop = FALSE]
}

process_sample <- function(sample_id) {
  cat(sprintf("\n================ %s (bg=%.6f) ================\n",
              sample_id, bg_rates[sample_id]))

  fdir <- file.path(BASE, paste0(sample_id, "_count"), "outs",
                    "filtered_feature_bc_matrix")
  robj <- Read10X(fdir)
  seurat_obj <- CreateSeuratObject(counts = robj, project = sample_id)

  raw_counts  <- GetAssayData(seurat_obj, slot = "counts", assay = "RNA")
  viral_genes <- grep(VIRAL, rownames(raw_counts), value = TRUE)
  cat("病毒基因行:", paste(viral_genes, collapse = ", "), "\n")
  stopifnot(length(viral_genes) > 0)

  raw_viral <- Matrix::colSums(raw_counts[viral_genes, , drop = FALSE])
  total_umi <- seurat_obj$nCount_RNA
  seurat_obj$raw_viral_umi <- raw_viral

  bg <- bg_rates[sample_id]

  if (bg < 0.0001) {
    cat("[Strategy] 背景极低，跳过 DecontX\n")
    decont_counts <- raw_counts
    seurat_obj$decontX_contamination <- 0
  } else {
    cat("[Strategy] DecontX（background=空液滴）...\n")
    raw_dir <- file.path(BASE, paste0(sample_id, "_count"), "outs",
                         "raw_feature_bc_matrix")
    ec <- extract_empty_droplets(raw_dir)
    rownames(ec) <- gsub("_", "-", rownames(ec))   # 与 Seurat 命名统一
    bg_sce <- SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = ec))
    sce <- as.SingleCellExperiment(seurat_obj)
    sce <- decontX(sce, background = bg_sce)
    decont_counts <- ceiling(decontXcounts(sce))
    seurat_obj$decontX_contamination <-
      SummarizedExperiment::colData(sce)$decontX_contamination
  }
  seurat_obj[["DecontRNA"]] <- CreateAssayObject(counts = decont_counts)
  seurat_obj$decont_viral_umi <-
    Matrix::colSums(decont_counts[viral_genes, , drop = FALSE])

  if (bg == 0) {
    p_vals <- ifelse(raw_viral > 0, 0, 1)
  } else {
    p_vals <- pbinom(raw_viral - 1, size = total_umi, prob = bg,
                     lower.tail = FALSE)
  }
  adj_p <- p.adjust(p_vals, method = "BH")
  seurat_obj$viral_p_val <- p_vals
  seurat_obj$viral_fdr   <- adj_p

  seurat_obj$viral_status <- ifelse(
    adj_p < FDR & seurat_obj$decont_viral_umi >= 3, "confident",
    ifelse(adj_p < FDR & seurat_obj$decont_viral_umi >= 2, "probable",
           ifelse(raw_viral >= 1, "ambient_like", "negative")))

  cat(sprintf(">>> 总细胞 %d | confident %d | probable %d | ambient_like %d | negative %d\n",
              ncol(seurat_obj),
              sum(seurat_obj$viral_status == "confident"),
              sum(seurat_obj$viral_status == "probable"),
              sum(seurat_obj$viral_status == "ambient_like"),
              sum(seurat_obj$viral_status == "negative")))
  seurat_obj
}

results <- list()
for (s in SAMPLES) {
  results[[s]] <- process_sample(s)
  gc()
}

summary_df <- do.call(rbind, lapply(SAMPLES, function(s) {
  o <- results[[s]]
  data.frame(
    sample = s,
    total_cells = ncol(o),
    raw_virus_cells = sum(o$raw_viral_umi > 0),
    confident = sum(o$viral_status == "confident"),
    probable  = sum(o$viral_status == "probable"),
    ambient_like = sum(o$viral_status == "ambient_like"),
    decont_removed_umi = sum(o$raw_viral_umi) - sum(o$decont_viral_umi)
  )
}))
print(summary_df)
write.csv(summary_df, file.path(BASE, "results/testrun_summary.csv"),
          row.names = FALSE)

saveRDS(results, file.path(BASE, "results/testrun_MPXV5_6.rds"))
cat("\n完成。输出: results/testrun_summary.csv + results/testrun_MPXV5_6.rds\n")
