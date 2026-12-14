#!/usr/bin/env Rscript
# ============================================================
# step26_Crust_LR_expression_validation.R
# Crust 期 COLLAGEN/MIF:
#   1) 主要 LR pairs、infected/bystander 贡献、sender-receiver 组合
#   2) 使用 Crust CellChat 对象中的标准化表达矩阵验证配体/受体表达
#
# 前半部分使用 all_LR_pairs_combined.csv；后半部分使用两个 Crust CellChat RDS。
# 不读取 annotated_fine.rds，不调用 Seurat，不重新建网。
# Windows RStudio: UTF-8 打开，确认 BASE 后 Source。
# ============================================================
suppressPackageStartupMessages({
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "crust_LR_expression")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 留空时自动在 results 和 BASE 下寻找 all_LR_pairs_combined.csv
LR_FILE <- ""

# CellChat 对象的 @data 为建网时使用的标准化表达矩阵，@meta 为对应细胞元数据
CELLTYPE_COL <- "cell_type_fine"

PATHWAYS <- c("COLLAGEN", "MIF")
STAGES <- "Crust"
STATES <- c("infected", "bystander")
TOP_N_LR <- 10          # 每条通路用于展示的 LR pairs 数；MIF 不足时全部保留
TOP_N_CELLPAIR <- 12    # 每条通路展示的 source-target 组合数
TOP_N_EXPR_CELLS <- 8   # 每个 state 选择的主要 sender/receiver 细胞类型数
EPS_PROB <- 1e-12
EPS_EXPR <- 1e-6
state_cols <- c(infected = "#D95F02", bystander = "grey55")

## ---------- 输入定位与检查 ----------
lr_candidates <- c(
  if (nzchar(LR_FILE)) LR_FILE else character(0),
  file.path(RES, "figure_tables", "LR_pairs", "all_LR_pairs_combined.csv"),
  file.path(RES, "all_LR_pairs_combined.csv"),
  file.path(BASE, "all_LR_pairs_combined.csv")
)
lr_candidates <- lr_candidates[file.exists(lr_candidates)]
if (length(lr_candidates) == 0) {
  stop("未找到 all_LR_pairs_combined.csv；请在 LR_FILE 中填写完整路径。")
}
LR_FILE <- lr_candidates[1]
message("读取 LR 表: ", LR_FILE)

lr0 <- read.csv(LR_FILE, stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("source", "target", "ligand", "receptor", "ligand.receptor",
                   "prob", "pval", "pathway_name", "stage", "state")
missing_cols <- setdiff(required_cols, colnames(lr0))
if (length(missing_cols) > 0) stop("LR 表缺少字段: ", paste(missing_cols, collapse = ", "))

lr <- lr0 %>%
  mutate(
    stage = trimws(as.character(stage)),
    state = tolower(trimws(as.character(state))),
    pathway_name = trimws(as.character(pathway_name)),
    prob = as.numeric(prob),
    pval = as.numeric(pval)
  ) %>%
  filter(stage == STAGES, pathway_name %in% PATHWAYS,
         state %in% STATES, is.finite(prob), prob > 0)
if (nrow(lr) == 0) stop("筛选后无 Crust COLLAGEN/MIF 的 prob>0 记录。")

## ---------- 1. LR pair 在各 state 内的总贡献 ----------
# 注意: pval 是原始 sender-receiver-LR 链接的检验值，不能合并成 LR pair 的总体 P 值。
lr_state <- lr %>%
  group_by(pathway_name, state, ligand, receptor, ligand.receptor) %>%
  summarise(
    prob = sum(prob),
    n_links = n(),
    n_links_p_lt_0.05 = sum(pval < 0.05, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(pathway_name, state) %>%
  mutate(
    pct_within_state = 100 * prob / sum(prob),
    rank_within_state = min_rank(-prob)
  ) %>%
  ungroup() %>%
  arrange(pathway_name, state, rank_within_state)
write.csv(lr_state, file.path(OUT, "01_Crust_COLLAGEN_MIF_LR_state_summary.csv"), row.names = FALSE)

## ---------- 2. 同一 LR pair 的 infected/bystander 描述性比较 ----------
lr_compare <- lr_state %>%
  select(pathway_name, ligand, receptor, ligand.receptor, state, prob, pct_within_state) %>%
  pivot_wider(names_from = state,
              values_from = c(prob, pct_within_state),
              values_fill = 0)
for (nm in c("prob_infected", "prob_bystander",
             "pct_within_state_infected", "pct_within_state_bystander")) {
  if (!nm %in% colnames(lr_compare)) lr_compare[[nm]] <- 0
}
lr_compare <- lr_compare %>%
  mutate(
    total_prob = prob_infected + prob_bystander,
    max_prob = pmax(prob_infected, prob_bystander),
    delta_prob_Inf_minus_Bys = prob_infected - prob_bystander,
    log2FC_Inf_vs_Bys = log2((prob_infected + EPS_PROB) / (prob_bystander + EPS_PROB)),
    direction = case_when(
      prob_infected > prob_bystander ~ "higher_in_infected",
      prob_infected < prob_bystander ~ "higher_in_bystander",
      TRUE ~ "equal"
    )
  ) %>%
  arrange(pathway_name, -max_prob)
write.csv(lr_compare, file.path(OUT, "02_Crust_COLLAGEN_MIF_LR_state_comparison.csv"), row.names = FALSE)

top_lr <- lr_compare %>%
  group_by(pathway_name) %>%
  slice_max(order_by = max_prob, n = TOP_N_LR, with_ties = FALSE) %>%
  ungroup()
top_lr_keys <- top_lr %>% distinct(pathway_name, ligand.receptor)

# 所有 sender-receiver-LR 明细，以及入选主要 LR pairs 的明细
lr_detail <- lr %>%
  arrange(pathway_name, state, ligand.receptor, -prob)
write.csv(lr_detail, file.path(OUT, "03_Crust_COLLAGEN_MIF_all_sender_receiver_LR_detail.csv"), row.names = FALSE)
lr_top_detail <- lr_detail %>% inner_join(top_lr_keys, by = c("pathway_name", "ligand.receptor"))
write.csv(lr_top_detail, file.path(OUT, "04_Crust_COLLAGEN_MIF_top_LR_sender_receiver_detail.csv"), row.names = FALSE)

## ---------- 3. 主要 LR pair 气泡图 ----------
plot_lr <- top_lr %>%
  distinct(pathway_name, ligand, receptor, ligand.receptor) %>%
  crossing(state = STATES) %>%
  left_join(lr_state, by = c("pathway_name", "state", "ligand", "receptor", "ligand.receptor")) %>%
  mutate(
    prob = ifelse(is.na(prob), 0, prob),
    pct_within_state = ifelse(is.na(pct_within_state), 0, pct_within_state),
    log10_prob = log10(prob + EPS_PROB),
    state = factor(state, levels = STATES),
    pathway_name = factor(pathway_name, levels = PATHWAYS)
  )

lr_order <- top_lr %>%
  arrange(pathway_name, -max_prob) %>% pull(ligand.receptor) %>% unique()
plot_lr$ligand.receptor <- factor(plot_lr$ligand.receptor, levels = rev(lr_order))

p_lr <- ggplot(plot_lr,
               aes(x = state, y = ligand.receptor, size = pct_within_state, color = log10_prob)) +
  geom_point(alpha = 0.9) +
  facet_wrap(~pathway_name, scales = "free_y") +
  scale_size_continuous(range = c(0.5, 7), name = "% pathway contribution\nwithin state") +
  scale_color_gradient(low = "#DCEAF7", high = "#B2182B", name = "log10(probability + 1e-12)") +
  labs(x = NULL, y = NULL,
       title = "Crust COLLAGEN and MIF ligand-receptor contributions",
       subtitle = "Probabilities summed over sender-receiver links; descriptive state comparison") +
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(OUT, "Fig4A_Crust_COLLAGEN_MIF_LR_bubble.pdf"), p_lr, width = 11, height = 6.5)

## ---------- 4. 主要 source-target 组合（整合同一通路的 LR pairs） ----------
cellpair_state <- lr %>%
  group_by(pathway_name, state, source, target) %>%
  summarise(prob = sum(prob), n_LR_pairs = n_distinct(ligand.receptor), .groups = "drop")
cellpair_compare <- cellpair_state %>%
  pivot_wider(names_from = state, values_from = prob, values_fill = 0)
for (nm in c("infected", "bystander")) {
  if (!nm %in% colnames(cellpair_compare)) cellpair_compare[[nm]] <- 0
}
cellpair_compare <- cellpair_compare %>%
  mutate(max_prob = pmax(infected, bystander),
         log2FC_Inf_vs_Bys = log2((infected + EPS_PROB) / (bystander + EPS_PROB)))
write.csv(cellpair_compare, file.path(OUT, "05_Crust_COLLAGEN_MIF_cellpair_state_comparison.csv"), row.names = FALSE)

top_cellpairs <- cellpair_compare %>%
  group_by(pathway_name) %>%
  slice_max(order_by = max_prob, n = TOP_N_CELLPAIR, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(cell_pair = paste(source, "->", target))
plot_cp <- top_cellpairs %>%
  select(pathway_name, source, target, cell_pair) %>%
  crossing(state = STATES) %>%
  left_join(cellpair_state, by = c("pathway_name", "state", "source", "target")) %>%
  mutate(prob = ifelse(is.na(prob), 0, prob),
         state = factor(state, levels = STATES),
         pathway_name = factor(pathway_name, levels = PATHWAYS))
cp_order <- top_cellpairs %>% arrange(pathway_name, -max_prob) %>% pull(cell_pair) %>% unique()
plot_cp$cell_pair <- factor(plot_cp$cell_pair, levels = rev(cp_order))

p_cp <- ggplot(plot_cp, aes(x = prob, y = cell_pair, fill = state)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  facet_wrap(~pathway_name, scales = "free_y") +
  scale_fill_manual(values = state_cols, name = NULL) +
  labs(x = "Summed communication probability", y = NULL,
       title = "Crust sender-receiver pairs contributing to COLLAGEN and MIF") +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", strip.text = element_text(face = "bold"))
ggsave(file.path(OUT, "Fig4B_Crust_COLLAGEN_MIF_cellpair_contributions.pdf"),
       p_cp, width = 13, height = 8)

message("LR 汇总与作图完成。")

## ---------- 5. 从 Crust CellChat 对象读取配体/受体表达 ----------
message("LR 汇总完成；开始读取 Crust CellChat 表达矩阵。")
cc_files <- setNames(
  file.path(RES, paste0("step22_cellchat_Crust_", STATES, ".rds")), STATES
)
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
  # 加 state 前缀，防止合并两组时出现重复细胞条形码
  new_id <- paste(st, common, sep = "__")
  colnames(ex) <- new_id
  md$.cell_barcode <- new_id
  md$.celltype <- trimws(as.character(md[[CELLTYPE_COL]]))
  md$.state <- st
  expr_parts[[st]] <- ex
  meta_parts[[st]] <- md
}
if (!identical(rownames(expr_parts[[1]]), rownames(expr_parts[[2]]))) {
  stop("两个 CellChat 对象的表达矩阵基因顺序不一致。")
}
expr <- do.call(cbind, expr_parts)
meta <- bind_rows(meta_parts)
message("合并表达矩阵: ", nrow(expr), " genes x ", ncol(expr), " cells")

split_complex_genes <- function(x) {
  genes <- trimws(unlist(strsplit(as.character(x), "_", fixed = TRUE)))
  unique(genes[nzchar(genes)])
}

get_relevant_celltypes <- function(d, cell_col, n_each_state = TOP_N_EXPR_CELLS) {
  d$cell <- as.character(d[[cell_col]])
  d %>% group_by(state, cell) %>%
    summarise(prob = sum(prob), .groups = "drop") %>%
    group_by(state) %>%
    slice_max(order_by = prob, n = n_each_state, with_ties = FALSE) %>%
    ungroup() %>% pull(cell) %>% unique()
}

calc_expression_summary <- function(genes, celltypes, pathway, role) {
  genes <- unique(genes)
  celltypes <- intersect(celltypes, unique(meta$.celltype))
  if (length(celltypes) == 0) return(list(result = NULL, missing = genes))
  sm <- meta %>% filter(.celltype %in% celltypes)
  present <- intersect(genes, rownames(expr))
  missing <- setdiff(genes, present)
  if (length(present) == 0) return(list(result = NULL, missing = missing))
  ans <- lapply(present, function(g) {
    x <- as.numeric(expr[g, sm$.cell_barcode, drop = TRUE])
    data.frame(state = sm$.state, celltype = sm$.celltype, value = x,
               stringsAsFactors = FALSE) %>%
      group_by(state, celltype) %>%
      summarise(avg_expression = mean(value),
                pct_expressed = 100 * mean(value > 0),
                n_cells = n(), .groups = "drop") %>%
      mutate(gene = g, pathway = pathway, role = role)
  })
  list(result = bind_rows(ans), missing = missing)
}

expression_results <- list()
missing_genes <- list()
for (pw in PATHWAYS) {
  pw_top <- top_lr %>% filter(pathway_name == pw)
  if (nrow(pw_top) == 0) next
  pw_lr <- lr_top_detail %>% filter(pathway_name == pw)
  gene_sets <- list(
    ligand = split_complex_genes(pw_top$ligand),
    receptor = split_complex_genes(pw_top$receptor)
  )
  cell_sets <- list(
    ligand = get_relevant_celltypes(pw_lr, "source"),
    receptor = get_relevant_celltypes(pw_lr, "target")
  )
  for (role in c("ligand", "receptor")) {
    z <- calc_expression_summary(gene_sets[[role]], cell_sets[[role]], pw, role)
    if (!is.null(z$result)) expression_results[[paste(pw, role)]] <- z$result
    if (length(z$missing) > 0) {
      missing_genes[[paste(pw, role)]] <- data.frame(pathway = pw, role = role, gene = z$missing)
    }
  }
}

if (length(expression_results) > 0) {
  expr_summary <- bind_rows(expression_results) %>%
    select(pathway, role, gene, state, celltype, avg_expression, pct_expressed, n_cells) %>%
    arrange(pathway, role, gene, celltype, state)
  write.csv(expr_summary, file.path(OUT, "06_Crust_LR_gene_expression_summary.csv"), row.names = FALSE)

  expr_compare <- expr_summary %>%
    select(pathway, role, gene, state, celltype, avg_expression, pct_expressed) %>%
    pivot_wider(names_from = state, values_from = c(avg_expression, pct_expressed), values_fill = 0)
  for (nm in c("avg_expression_infected", "avg_expression_bystander",
               "pct_expressed_infected", "pct_expressed_bystander")) {
    if (!nm %in% colnames(expr_compare)) expr_compare[[nm]] <- 0
  }
  expr_compare <- expr_compare %>%
    mutate(
      delta_avg_Inf_minus_Bys = avg_expression_infected - avg_expression_bystander,
      log2FC_avg_Inf_vs_Bys = log2((avg_expression_infected + EPS_EXPR) /
                                   (avg_expression_bystander + EPS_EXPR)),
      delta_pct_Inf_minus_Bys = pct_expressed_infected - pct_expressed_bystander
    )
  write.csv(expr_compare, file.path(OUT, "07_Crust_LR_gene_expression_state_comparison.csv"), row.names = FALSE)

  # 颜色为 CellChat 建网时标准化表达的平均值；点大小为表达细胞比例。
  for (pw in PATHWAYS) {
    for (role in c("ligand", "receptor")) {
      dd <- expr_summary %>% filter(pathway == pw, role == .env$role)
      if (nrow(dd) == 0) next
      dd$state <- factor(dd$state, levels = STATES)
      gene_levels <- if (role == "ligand") {
        split_complex_genes((top_lr %>% filter(pathway_name == pw))$ligand)
      } else {
        split_complex_genes((top_lr %>% filter(pathway_name == pw))$receptor)
      }
      dd$gene <- factor(dd$gene, levels = intersect(gene_levels, unique(as.character(dd$gene))))
      pp <- ggplot(dd, aes(x = gene, y = celltype, size = pct_expressed, color = avg_expression)) +
        geom_point(alpha = 0.9) +
        facet_wrap(~state) +
        scale_size_continuous(range = c(0.4, 7), name = "% expressing cells") +
        scale_color_gradient(low = "#E5E5E5", high = "#2166AC", name = "Average expression") +
        labs(x = NULL, y = NULL,
             title = paste("Crust", pw, role, "expression"),
             subtitle = "CellChat normalized expression data; descriptive infected/bystander comparison") +
        theme_bw(base_size = 9) +
        theme(axis.text.x = element_text(angle = 40, hjust = 1),
              strip.text = element_text(face = "bold"))
      w <- max(6, 3.5 + 0.75 * n_distinct(dd$gene) * 2)
      h <- max(4.5, 2.2 + 0.28 * n_distinct(dd$celltype))
      ggsave(file.path(OUT, paste0("Fig4C_Crust_", pw, "_", role, "_expression.pdf")),
             pp, width = w, height = h, limitsize = FALSE)
    }
  }
}

if (length(missing_genes) > 0) {
  write.csv(bind_rows(missing_genes), file.path(OUT, "08_LR_genes_missing_from_expression_matrix.csv"), row.names = FALSE)
}

cat("\n分析完成。输出目录:", OUT,
    "\nLR pval 为单条 sender-receiver-LR 链接的 CellChat nominal P 值。",
    "\n表达数据来自建网时降采样后的 CellChat 对象，仅作描述性验证，未进行细胞水平显著性检验。\n")
