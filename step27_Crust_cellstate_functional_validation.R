#!/usr/bin/env Rscript
# ============================================================
# step27_Crust_cellstate_functional_validation.R
# Crust 期 infected/bystander 细胞状态与功能验证（CellChat 表达矩阵版）
#   - COLLAGEN: 基质形成、ECM 重塑
#   - MIF: 受体表达能力；角质形成细胞活化；髓系炎症与抗原呈递
#   - 模块评分 = 各模块内逐基因 z-score 的均值
#   - 有样本编号时，在 sample x cell group x state 层面汇总并检验
#
# 输入: step22_cellchat_Crust_infected.rds / bystander.rds
# 不读取 annotated_fine.rds，不调用 Seurat，不重新建网。
# 注意: 表达数据来自建网时降采样后的细胞，属于同一批分析细胞的描述性验证。
# Windows RStudio: UTF-8 打开，确认 BASE 后 Source。
# ============================================================
suppressPackageStartupMessages({
  library(CellChat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "crust_cellstate_function")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CELLTYPE_COL <- "cell_type_fine"
SAMPLE_COL <- NULL   # 可自动识别 sample/orig.ident/donor 等；也可明确指定
STATES <- c("infected", "bystander")
MIN_GENES_PER_MODULE <- 4
MIN_CELLS_PER_SAMPLE <- 10
MIN_PAIRED_SAMPLES <- 3
MIN_UNPAIRED_PER_STATE <- 3
EPS_EXPR <- 1e-6
state_cols <- c(infected = "#D95F02", bystander = "grey55")

# 这些基因集用于验证相关细胞状态，不将其直接解释为 COLLAGEN/MIF 的因果效应。
MODULES <- list(
  Collagen_matrix_production = c(
    "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2",
    "COL5A1", "COL5A2", "COL6A1", "COL6A2", "COL6A3",
    "DCN", "LUM", "SPARC", "SERPINH1", "P4HA1", "P4HA2"
  ),
  ECM_remodeling = c(
    "FN1", "LOX", "LOXL1", "LOXL2", "MMP2", "MMP9",
    "TIMP1", "TIMP2", "CTSB", "CTSL"
  ),
  Keratinocyte_activation = c(
    "KRT6A", "KRT16", "KRT17", "S100A7", "S100A8",
    "S100A9", "KLK6", "SPRR2A", "SPRR3"
  ),
  MIF_receptor_competence = c(
    "CD74", "CD44", "CXCR4", "CXCR2", "ACKR3"
  ),
  Myeloid_inflammatory_response = c(
    "IL1B", "TNF", "CXCL8", "CCL2", "CCL3", "CCL4",
    "NFKBIA", "SOD2", "PTGS2"
  ),
  Antigen_presentation = c(
    "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1",
    "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"
  )
)

APPLICABLE <- list(
  Collagen_matrix_production = c("Fibroblast", "Pericyte_SMC", "Endothelium"),
  ECM_remodeling = c("Fibroblast", "Pericyte_SMC", "Endothelium"),
  Keratinocyte_activation = c("Keratinocyte", "Appendage_epithelial"),
  MIF_receptor_competence = c("Keratinocyte", "Appendage_epithelial", "Myeloid_Langerhans"),
  Myeloid_inflammatory_response = c("Myeloid_Langerhans"),
  Antigen_presentation = c("Myeloid_Langerhans")
)

assign_cell_group <- function(x) {
  x <- as.character(x)
  out <- rep("Other", length(x))
  out[x == "Fibroblast"] <- "Fibroblast"
  out[x == "Pericyte_SMC"] <- "Pericyte_SMC"
  out[x == "Endothelium"] <- "Endothelium"
  out[grepl("^KC_", x)] <- "Keratinocyte"
  out[x %in% c("Appendage_Cycling", "Epithelial_Stem_KRT15", "SweatDuct", "SweatGland_KIT")] <- "Appendage_epithelial"
  myeloid <- x %in% c("Langerhans", "cDC2_LC_mix", "Mac_inflammatory", "Mac_M2",
                      "Monocytes", "Neutrophils", "Macrophages", "Monocyte", "cDC2", "pDC", "Mig DC") |
    grepl("^Mac_|^Monocyte|^cDC|Langerhans|Neutrophil", x)
  out[myeloid] <- "Myeloid_Langerhans"
  out
}

# 每个样本 x state 先汇总，再优先进行同一样本内的 paired Wilcoxon 检验。
# 配对不足时才考虑非配对样本检验；重复不足时返回 NA。
test_one_group <- function(x, value_col) {
  inf <- x[x$state == "infected", , drop = FALSE]
  bys <- x[x$state == "bystander", , drop = FALSE]
  vi <- inf[[value_col]]
  vb <- bys[[value_col]]
  effect <- if (length(vi) > 0 && length(vb) > 0) mean(vi) - mean(vb) else NA_real_
  wide <- merge(inf[, c("sample", value_col)], bys[, c("sample", value_col)],
                by = "sample", suffixes = c("_inf", "_bys"))
  n_pair <- nrow(wide)
  method <- "insufficient_sample_replication"
  p <- NA_real_
  if (n_pair >= MIN_PAIRED_SAMPLES) {
    p <- tryCatch(
      wilcox.test(wide[[paste0(value_col, "_inf")]],
                  wide[[paste0(value_col, "_bys")]],
                  paired = TRUE, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
    method <- "paired_sample_Wilcoxon"
  } else if (length(vi) >= MIN_UNPAIRED_PER_STATE && length(vb) >= MIN_UNPAIRED_PER_STATE) {
    p <- tryCatch(
      wilcox.test(vi, vb, paired = FALSE, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
    method <- "unpaired_sample_Wilcoxon"
  }
  data.frame(n_infected = length(vi), n_bystander = length(vb), n_paired = n_pair,
             effect_Inf_minus_Bys = effect, method = method, pvalue = p)
}

test_by_sample <- function(d, keys, value_col) {
  if (nrow(d) == 0) return(data.frame())
  d <- d %>% filter(n_cells >= MIN_CELLS_PER_SAMPLE)
  if (nrow(d) == 0) return(data.frame())
  ans <- d %>%
    group_by(across(all_of(keys))) %>%
    group_modify(~test_one_group(.x, value_col)) %>%
    ungroup()
  if ("module" %in% colnames(ans)) {
    ans <- ans %>% group_by(module) %>% mutate(FDR = p.adjust(pvalue, method = "BH")) %>% ungroup()
  } else {
    ans$FDR <- p.adjust(ans$pvalue, method = "BH")
  }
  ans
}


## ---------- 从两个 Crust CellChat 对象读取表达和元数据 ----------
cc_files <- setNames(file.path(RES, paste0("step22_cellchat_Crust_", STATES, ".rds")), STATES)
missing_cc <- cc_files[!file.exists(cc_files)]
if (length(missing_cc) > 0) stop("缺少 CellChat 对象: ", paste(missing_cc, collapse = ", "))

expr_parts <- list()
meta_parts <- list()
for (st in STATES) {
  message("读取 ", cc_files[[st]])
  cc <- readRDS(cc_files[[st]])
  ex <- cc@data
  md <- cc@meta
  if (is.null(ex) || nrow(ex) == 0 || ncol(ex) == 0) stop(st, " 对象 @data 为空。")
  if (!CELLTYPE_COL %in% colnames(md)) stop(st, " 对象 @meta 缺少 ", CELLTYPE_COL)
  common <- intersect(colnames(ex), rownames(md))
  if (length(common) == 0) stop(st, " 对象表达矩阵与 meta 的细胞名称不对应。")
  ex <- ex[, common, drop = FALSE]
  md <- md[common, , drop = FALSE]
  new_id <- paste(st, common, sep = "__")
  colnames(ex) <- new_id
  md$analysis_cell_id <- new_id
  md$analysis_celltype <- trimws(as.character(md[[CELLTYPE_COL]]))
  md$analysis_state <- st
  expr_parts[[st]] <- ex
  meta_parts[[st]] <- md
}
if (!identical(rownames(expr_parts[[1]]), rownames(expr_parts[[2]]))) {
  stop("两个 CellChat 对象的表达矩阵基因顺序不一致。")
}
expr <- do.call(cbind, expr_parts)
meta <- bind_rows(meta_parts)
meta$cell_group <- assign_cell_group(meta$analysis_celltype)
meta <- meta %>% filter(cell_group != "Other", analysis_cell_id %in% colnames(expr))
if (nrow(meta) == 0) stop("CellChat 对象中未找到目标细胞群。")
expr <- expr[, meta$analysis_cell_id, drop = FALSE]

if (!is.null(SAMPLE_COL) && !nzchar(SAMPLE_COL)) SAMPLE_COL <- NULL
if (is.null(SAMPLE_COL)) {
  sample_candidates <- c("sample", "Sample", "sample_id", "SampleID", "orig.ident",
                         "donor", "Donor", "patient", "Patient", "lesion_id")
  hit <- sample_candidates[sample_candidates %in% colnames(meta)]
  if (length(hit) > 0) SAMPLE_COL <- hit[1]
}
if (!is.null(SAMPLE_COL) && !SAMPLE_COL %in% colnames(meta)) {
  stop("指定 SAMPLE_COL 不存在: ", SAMPLE_COL)
}
meta$sample <- if (!is.null(SAMPLE_COL)) as.character(meta[[SAMPLE_COL]]) else ".no_sample"
has_sample <- !is.null(SAMPLE_COL) && length(unique(na.omit(meta$sample))) > 1
message("合并表达矩阵: ", nrow(expr), " genes x ", ncol(expr), " cells")
message("细胞群: ", paste(unique(meta$cell_group), collapse = ", "))
message("样本列: ", if (!is.null(SAMPLE_COL)) SAMPLE_COL else "未提供；仅做描述性分析")

## ---------- 1. 基因集可用性与逐基因 z-score 模块评分 ----------
gene_availability <- bind_rows(lapply(names(MODULES), function(m) {
  data.frame(module = m, gene = MODULES[[m]], present = MODULES[[m]] %in% rownames(expr))
}))
write.csv(gene_availability, file.path(OUT, "01_functional_gene_availability.csv"), row.names = FALSE)
MODULES_PRESENT <- lapply(MODULES, function(g) intersect(g, rownames(expr)))
keep_module <- vapply(MODULES_PRESENT, length, integer(1)) >= MIN_GENES_PER_MODULE
if (any(!keep_module)) {
  warning("以下模块可用基因不足，已跳过: ", paste(names(MODULES_PRESENT)[!keep_module], collapse = ", "))
}
MODULES_PRESENT <- MODULES_PRESENT[keep_module]
if (length(MODULES_PRESENT) == 0) stop("所有功能模块的可用基因均不足。")

mean_gene_zscore <- function(genes) {
  z <- lapply(genes, function(g) {
    x <- as.numeric(expr[g, , drop = TRUE])
    sx <- sd(x)
    if (!is.finite(sx) || sx == 0) return(rep(0, length(x)))
    (x - mean(x)) / sx
  })
  colMeans(do.call(rbind, z))
}
for (m in names(MODULES_PRESENT)) {
  meta[[m]] <- mean_gene_zscore(MODULES_PRESENT[[m]])
}

module_map <- bind_rows(lapply(names(MODULES_PRESENT), function(m) {
  data.frame(module = m, cell_group = APPLICABLE[[m]], stringsAsFactors = FALSE)
}))
score_long <- meta %>%
  mutate(state = analysis_state) %>%
  select(analysis_cell_id, sample, state, cell_group, all_of(names(MODULES_PRESENT))) %>%
  pivot_longer(cols = all_of(names(MODULES_PRESENT)), names_to = "module", values_to = "score") %>%
  inner_join(module_map, by = c("module", "cell_group"))

score_summary <- score_long %>%
  group_by(module, cell_group, state) %>%
  summarise(mean_score = mean(score), median_score = median(score), sd_score = sd(score),
            n_cells = n_distinct(analysis_cell_id), .groups = "drop")
write.csv(score_summary, file.path(OUT, "02_Crust_functional_module_score_summary.csv"), row.names = FALSE)

if (has_sample) {
  score_sample <- score_long %>%
    group_by(module, cell_group, sample, state) %>%
    summarise(mean_score = mean(score), median_score = median(score),
              n_cells = n_distinct(analysis_cell_id), .groups = "drop")
  write.csv(score_sample, file.path(OUT, "03_Crust_functional_module_score_by_sample.csv"), row.names = FALSE)
  score_tests <- test_by_sample(score_sample, c("module", "cell_group"), "mean_score")
  write.csv(score_tests, file.path(OUT, "04_Crust_functional_module_sample_level_tests.csv"), row.names = FALSE)
} else {
  write.csv(data.frame(status = "No usable sample column; cell-level significance testing intentionally skipped."),
            file.path(OUT, "04_Crust_functional_module_sample_level_tests.csv"), row.names = FALSE)
}

## ---------- 2. 功能基因平均表达与状态比较 ----------
# 有样本时先计算每个样本内的均值；后续状态比较对样本均值等权平均。
gene_expr_list <- list()
idx <- 0
for (i in seq_len(nrow(module_map))) {
  m <- module_map$module[i]
  cg <- module_map$cell_group[i]
  genes <- MODULES_PRESENT[[m]]
  sm <- meta %>% filter(cell_group == cg)
  units <- if (has_sample) unique(sm$sample) else ".no_sample"
  for (u in units) {
    for (st in STATES) {
      su <- sm %>% filter(analysis_state == st, if (has_sample) sample == u else TRUE)
      if (nrow(su) == 0) next
      mat <- expr[genes, su$analysis_cell_id, drop = FALSE]
      idx <- idx + 1
      gene_expr_list[[idx]] <- data.frame(
        module = m, cell_group = cg, sample = u, state = st, gene = genes,
        avg_expression = as.numeric(Matrix::rowMeans(mat)),
        pct_expressed = as.numeric(100 * Matrix::rowMeans(mat > 0)),
        n_cells = nrow(su), stringsAsFactors = FALSE
      )
    }
  }
}
gene_expr <- bind_rows(gene_expr_list)
if (nrow(gene_expr) == 0) stop("适用细胞群中未获得功能基因表达结果。")
write.csv(gene_expr, file.path(OUT, "05_Crust_functional_gene_average_expression.csv"), row.names = FALSE)

gene_for_stats <- if (has_sample) gene_expr %>% filter(n_cells >= MIN_CELLS_PER_SAMPLE) else gene_expr
# 若样本细胞数过滤导致结果为空，描述性比较回退到未过滤数据；统计检验仍使用过滤后数据。
gene_for_compare <- if (nrow(gene_for_stats) > 0) gene_for_stats else gene_expr
gene_state <- gene_for_compare %>%
  group_by(module, cell_group, gene, state) %>%
  summarise(avg_expression = mean(avg_expression), pct_expressed = mean(pct_expressed),
            n_units = n(), .groups = "drop")
gene_compare <- gene_state %>%
  select(module, cell_group, gene, state, avg_expression, pct_expressed) %>%
  pivot_wider(names_from = state, values_from = c(avg_expression, pct_expressed), values_fill = 0)
for (nm in c("avg_expression_infected", "avg_expression_bystander",
             "pct_expressed_infected", "pct_expressed_bystander")) {
  if (!nm %in% colnames(gene_compare)) gene_compare[[nm]] <- 0
}
gene_compare <- gene_compare %>%
  mutate(
    delta_avg_Inf_minus_Bys = avg_expression_infected - avg_expression_bystander,
    log2FC_avg_Inf_vs_Bys = log2((avg_expression_infected + EPS_EXPR) /
                                 (avg_expression_bystander + EPS_EXPR)),
    delta_pct_Inf_minus_Bys = pct_expressed_infected - pct_expressed_bystander
  )

if (has_sample && nrow(gene_for_stats) > 0) {
  gene_tests <- test_by_sample(gene_for_stats, c("module", "cell_group", "gene"), "avg_expression")
  if (nrow(gene_tests) > 0) {
    gene_compare <- gene_compare %>% left_join(gene_tests, by = c("module", "cell_group", "gene"))
  }
}
write.csv(gene_compare, file.path(OUT, "06_Crust_functional_gene_state_comparison.csv"), row.names = FALSE)

## ---------- 3. 图：模块评分与功能基因 log2FC ----------
pdf(file.path(OUT, "Fig4D_Crust_functional_module_scores.pdf"), width = 11, height = 6.5)
for (m in names(MODULES_PRESENT)) {
  if (has_sample) {
    dd <- score_sample %>% filter(module == m, n_cells >= MIN_CELLS_PER_SAMPLE) %>% mutate(value = mean_score)
  } else {
    dd <- score_long %>% filter(module == m) %>% mutate(value = score)
  }
  if (nrow(dd) == 0) next
  dd$state <- factor(dd$state, levels = STATES)
  pp <- ggplot(dd, aes(x = state, y = value, fill = state)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.65) +
    scale_fill_manual(values = state_cols, name = NULL) +
    facet_wrap(~cell_group, scales = "free_y") +
    labs(x = NULL, y = if (has_sample) "Mean gene-wise z-score per sample" else "Cell-level mean gene-wise z-score",
         title = paste("Crust", m),
         subtitle = if (has_sample) "Sample-level summaries; points represent samples" else "Descriptive only; no usable sample column") +
    theme_bw(base_size = 10) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
  if (has_sample) pp <- pp + geom_point(position = position_jitter(width = 0.15, height = 0), size = 1.6, alpha = 0.75)
  print(pp)
}
dev.off()

for (m in names(MODULES_PRESENT)) {
  dd <- gene_compare %>% filter(module == m)
  if (nrow(dd) == 0) next
  dd$gene <- factor(dd$gene, levels = intersect(MODULES[[m]], unique(as.character(dd$gene))))
  lim <- max(abs(dd$log2FC_avg_Inf_vs_Bys), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  pp <- ggplot(dd, aes(x = gene, y = cell_group, fill = log2FC_avg_Inf_vs_Bys)) +
    geom_tile(color = "grey90") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim), name = "log2FC\ninfected/bystander") +
    labs(x = NULL, y = NULL, title = paste("Crust", m, "functional genes"),
         subtitle = if (has_sample) "Mean of sample-level normalized expression" else "Normalized expression; descriptive comparison") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  ggsave(file.path(OUT, paste0("Fig4E_Crust_", m, "_gene_log2FC.pdf")), pp,
         width = max(6, 2.5 + 0.45 * n_distinct(dd$gene)),
         height = max(3, 2 + 0.65 * n_distinct(dd$cell_group)), limitsize = FALSE)
}

cat("\n细胞状态与功能验证完成: ", OUT,
    "\n模块评分用于描述相关转录状态，不等于 COLLAGEN/MIF 通路活性或因果效应。",
    "\nMIF_receptor_competence 仅表示受体基因表达能力。",
    "\n无样本编号时，不进行细胞水平显著性检验。\n", sep = "")
