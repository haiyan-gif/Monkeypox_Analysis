## ============================================================
## Step 29: Neutrophil communication audit across all pathways
## ============================================================
## 目的：
## 1. 检查中性粒细胞在 Vesicle/Pustule/Crust × infected/bystander
##    所有 CellChat pathways 中的 outgoing/incoming signaling。
## 2. 同时给出：
##    - strength：该细胞类型在该 pathway 中的通讯概率之和；
##    - pct_of_pathway：占该 pathway 全部细胞类型通讯的百分比；
##    - rank：在该 pathway 的全部细胞类型中按 strength 降序排名；
##    - prominence_percentile：考虑细胞类型数量后的相对排名。
## 3. 输出中性粒细胞所有 pathway-level routes，并单独提取 CXCL/IL1。
##
## 注意：
## - 不重新运行 CellChat，不读取 Seurat。
## - 高感染率、高病毒载量和高通讯强度是不同维度，本脚本仅评估通讯。
## - 不同条件下仍应结合 pathway share 和 rank，而不要只比较 raw strength。
## - 本脚本进行描述性审计，不产生样本层面显著性检验。

## ---------- 1. 参数 ----------
BASE_DIR <- "E:/mpxv_windows_input_20261021"
RESULT_DIR <- file.path(BASE_DIR, "results")
OUT <- file.path(RESULT_DIR, "neutrophil_communication_audit")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

STAGES <- c("Vesicle", "Pustule", "Crust")
STATES <- c("infected", "bystander")

## 若自动识别失败，在这里明确填写 CellChat 中的细胞类型名称，
## 例如 NEUTROPHIL_LABEL <- "Neutrophil"
NEUTROPHIL_LABEL <- NULL
NEUTRO_PATTERN <- "neutro"

TOP_N_PATHWAYS <- 12
TOP_N_ROUTES <- 15
FOCUS_PATHWAYS <- c("CXCL", "IL1")

required_packages <- c("dplyr", "tidyr", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("缺少 R 包: ", paste(missing_packages, collapse = ", "),
       "\n请先运行 install.packages(c(",
       paste(sprintf("'%s'", missing_packages), collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

## ---------- 2. 读取六个 CellChat 对象 ----------
expected_files <- unlist(lapply(STAGES, function(stage) {
  file.path(RESULT_DIR, paste0("step22_cellchat_", stage, "_", STATES, ".rds"))
}))
missing_files <- expected_files[!file.exists(expected_files)]
if (length(missing_files) > 0) {
  stop("以下 CellChat 文件不存在:\n", paste(missing_files, collapse = "\n"))
}

cc_list <- list()
for (stage in STAGES) {
  for (state in STATES) {
    key <- paste(stage, state, sep = "_")
    cc_list[[key]] <- readRDS(file.path(
      RESULT_DIR, paste0("step22_cellchat_", stage, "_", state, ".rds")
    ))
  }
}

all_labels <- unique(unlist(lapply(cc_list, function(cc) {
  prob <- cc@netP$prob
  dn <- dimnames(prob)
  c(dn[[1]], dn[[2]])
})))

if (is.null(NEUTROPHIL_LABEL)) {
  candidates <- sort(all_labels[grepl(NEUTRO_PATTERN, all_labels, ignore.case = TRUE)])
  if (length(candidates) != 1) {
    stop("中性粒细胞自动识别失败。候选名称为: ",
         paste(candidates, collapse = ", "),
         "\n请在脚本顶部设置 NEUTROPHIL_LABEL。\n全部细胞类型为:\n",
         paste(sort(all_labels), collapse = "\n"))
  }
  NEUTROPHIL_LABEL <- candidates[1]
}
message("中性粒细胞标签: ", NEUTROPHIL_LABEL)

label_presence <- vapply(cc_list, function(cc) {
  dn <- dimnames(cc@netP$prob)
  NEUTROPHIL_LABEL %in% dn[[1]] && NEUTROPHIL_LABEL %in% dn[[2]]
}, logical(1))
if (!all(label_presence)) {
  stop("以下对象缺少该中性粒细胞标签: ",
       paste(names(label_presence)[!label_presence], collapse = ", "),
       "\n请检查各对象的细胞类型命名是否一致。")
}

condition_levels <- unlist(lapply(STAGES, function(stage) {
  paste(stage, STATES, sep = "_")
}))

## ---------- 3. 提取所有细胞类型、所有通路的 outgoing/incoming ----------
extract_pathway_strength <- function(cc, stage, state) {
  prob <- cc@netP$prob
  if (length(dim(prob)) != 3) stop("cc@netP$prob 不是三维数组: ", stage, " ", state)
  dn <- dimnames(prob)
  sources <- dn[[1]]
  targets <- dn[[2]]
  pathways <- dn[[3]]
  if (is.null(pathways)) pathways <- cc@netP$pathways
  if (is.null(sources) || is.null(targets) || is.null(pathways)) {
    stop("netP 数组缺少 source/target/pathway dimnames: ", stage, " ", state)
  }

  ans <- vector("list", length(pathways))
  for (k in seq_along(pathways)) {
    mat <- matrix(
      prob[, , k], nrow = dim(prob)[1], ncol = dim(prob)[2],
      dimnames = list(sources, targets)
    )
    out_strength <- rowSums(mat, na.rm = TRUE)
    in_strength <- colSums(mat, na.rm = TRUE)
    ans[[k]] <- bind_rows(
      data.frame(
        stage = stage, state = state, pathway = pathways[k],
        direction = "outgoing", celltype = names(out_strength),
        strength = as.numeric(out_strength), stringsAsFactors = FALSE
      ),
      data.frame(
        stage = stage, state = state, pathway = pathways[k],
        direction = "incoming", celltype = names(in_strength),
        strength = as.numeric(in_strength), stringsAsFactors = FALSE
      )
    )
  }
  bind_rows(ans)
}

all_strength <- bind_rows(lapply(names(cc_list), function(key) {
  parts <- strsplit(key, "_", fixed = TRUE)[[1]]
  extract_pathway_strength(cc_list[[key]], parts[1], parts[2])
})) %>%
  mutate(condition = paste(stage, state, sep = "_")) %>%
  group_by(stage, state, pathway, direction) %>%
  mutate(
    pathway_total = sum(strength, na.rm = TRUE),
    pct_of_pathway = ifelse(pathway_total > 0, 100 * strength / pathway_total, 0),
    n_celltypes = n(),
    raw_rank = min_rank(-strength),
    rank = ifelse(strength > 0, raw_rank, NA_integer_),
    prominence_percentile = ifelse(
      strength > 0 & n_celltypes > 1,
      100 * (n_celltypes - raw_rank) / (n_celltypes - 1),
      ifelse(strength > 0, 100, NA_real_)
    )
  ) %>%
  ungroup() %>%
  select(-raw_rank)

write.csv(
  all_strength,
  file.path(OUT, "03_all_celltypes_all_pathways_strength_rank.csv"),
  row.names = FALSE, na = ""
)

neut_long <- all_strength %>%
  filter(celltype == NEUTROPHIL_LABEL)

write.csv(
  neut_long,
  file.path(OUT, "02_neutrophil_all_pathways_strength_rank_long.csv"),
  row.names = FALSE, na = ""
)

neut_summary <- neut_long %>%
  select(stage, state, condition, pathway, direction,
         strength, pct_of_pathway, rank, prominence_percentile) %>%
  pivot_wider(
    names_from = direction,
    values_from = c(strength, pct_of_pathway, rank, prominence_percentile)
  ) %>%
  mutate(
    total_strength = strength_outgoing + strength_incoming,
    max_pathway_share = pmax(pct_of_pathway_outgoing,
                             pct_of_pathway_incoming, na.rm = TRUE),
    best_rank = pmin(rank_outgoing, rank_incoming, na.rm = TRUE),
    stage = factor(stage, levels = STAGES),
    state = factor(state, levels = STATES),
    condition = factor(condition, levels = condition_levels)
  ) %>%
  arrange(stage, state, desc(total_strength))

write.csv(
  neut_summary,
  file.path(OUT, "01_neutrophil_all_pathways_outgoing_incoming_summary.csv"),
  row.names = FALSE, na = ""
)

## ---------- 4. 提取中性粒细胞的 pathway-level 细胞路由 ----------
extract_neutrophil_routes <- function(cc, stage, state) {
  prob <- cc@netP$prob
  dn <- dimnames(prob)
  sources <- dn[[1]]
  targets <- dn[[2]]
  pathways <- dn[[3]]
  if (is.null(pathways)) pathways <- cc@netP$pathways

  ans <- list()
  idx <- 0L
  for (k in seq_along(pathways)) {
    mat <- matrix(
      prob[, , k], nrow = dim(prob)[1], ncol = dim(prob)[2],
      dimnames = list(sources, targets)
    )

    outgoing <- mat[NEUTROPHIL_LABEL, ]
    keep <- which(!is.na(outgoing) & outgoing > 0)
    if (length(keep) > 0) {
      idx <- idx + 1L
      ans[[idx]] <- data.frame(
        stage = stage, state = state, pathway = pathways[k],
        direction = "outgoing", sender = NEUTROPHIL_LABEL,
        receiver = names(outgoing)[keep], counterpart = names(outgoing)[keep],
        strength = as.numeric(outgoing[keep]), stringsAsFactors = FALSE
      )
    }

    incoming <- mat[, NEUTROPHIL_LABEL]
    keep <- which(!is.na(incoming) & incoming > 0)
    if (length(keep) > 0) {
      idx <- idx + 1L
      ans[[idx]] <- data.frame(
        stage = stage, state = state, pathway = pathways[k],
        direction = "incoming", sender = names(incoming)[keep],
        receiver = NEUTROPHIL_LABEL, counterpart = names(incoming)[keep],
        strength = as.numeric(incoming[keep]), stringsAsFactors = FALSE
      )
    }
  }
  if (length(ans) == 0) return(data.frame())
  bind_rows(ans)
}

neut_routes <- bind_rows(lapply(names(cc_list), function(key) {
  parts <- strsplit(key, "_", fixed = TRUE)[[1]]
  extract_neutrophil_routes(cc_list[[key]], parts[1], parts[2])
}))

if (nrow(neut_routes) > 0) {
  neut_routes <- neut_routes %>%
    mutate(condition = paste(stage, state, sep = "_")) %>%
    group_by(stage, state, pathway, direction) %>%
    mutate(
      pct_within_neutrophil_pathway = 100 * strength / sum(strength, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    arrange(stage, state, pathway, direction, desc(strength))

  top_routes <- neut_routes %>%
    group_by(stage, state, condition, pathway, direction) %>%
    slice_max(order_by = strength, n = TOP_N_ROUTES, with_ties = FALSE) %>%
    ungroup()

  focus_routes <- neut_routes %>%
    filter(toupper(pathway) %in% toupper(FOCUS_PATHWAYS))
} else {
  top_routes <- neut_routes
  focus_routes <- neut_routes
}

write.csv(
  neut_routes,
  file.path(OUT, "04_neutrophil_all_pathway_level_routes.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  top_routes,
  file.path(OUT, "05_neutrophil_top_routes_per_pathway.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  focus_routes,
  file.path(OUT, "06_neutrophil_CXCL_IL1_routes.csv"),
  row.names = FALSE, na = ""
)

## ---------- 5. 跨条件概览与每个条件的 Top pathways ----------
neut_overview <- neut_summary %>%
  group_by(pathway) %>%
  summarise(
    n_conditions_detected = sum(total_strength > 0, na.rm = TRUE),
    mean_total_strength = mean(total_strength, na.rm = TRUE),
    max_total_strength = max(total_strength, na.rm = TRUE),
    max_outgoing_share = max(pct_of_pathway_outgoing, na.rm = TRUE),
    max_incoming_share = max(pct_of_pathway_incoming, na.rm = TRUE),
    best_outgoing_rank = ifelse(all(is.na(rank_outgoing)), NA_integer_,
                                min(rank_outgoing, na.rm = TRUE)),
    best_incoming_rank = ifelse(all(is.na(rank_incoming)), NA_integer_,
                                min(rank_incoming, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(max_pathway_share = pmax(max_outgoing_share, max_incoming_share)) %>%
  arrange(desc(max_pathway_share), desc(max_total_strength))

write.csv(
  neut_overview,
  file.path(OUT, "07_neutrophil_pathway_overview_across_conditions.csv"),
  row.names = FALSE, na = ""
)

top_pathways <- neut_summary %>%
  filter(total_strength > 0) %>%
  group_by(stage, state, condition) %>%
  slice_max(order_by = total_strength, n = TOP_N_PATHWAYS, with_ties = FALSE) %>%
  ungroup()

write.csv(
  top_pathways,
  file.path(OUT, "08_neutrophil_top_pathways_per_condition.csv"),
  row.names = FALSE, na = ""
)

## ---------- 6. 图一：所有 pathway 的通讯占比热图 ----------
## 颜色 = 中性粒细胞占该 pathway 全部 outgoing/incoming 的百分比；
## #数字 = 中性粒细胞在该 pathway 全部细胞类型中的排名。
pathway_order <- neut_long %>%
  group_by(pathway) %>%
  summarise(max_share = max(pct_of_pathway, na.rm = TRUE), .groups = "drop") %>%
  arrange(max_share) %>%
  pull(pathway)

heat_df <- neut_long %>%
  mutate(
    pathway = factor(pathway, levels = pathway_order),
    condition = factor(condition, levels = condition_levels),
    direction = factor(direction, levels = c("outgoing", "incoming"))
  )

p_heat <- ggplot(heat_df, aes(x = condition, y = pathway, fill = pct_of_pathway)) +
  geom_tile(color = "grey90", linewidth = 0.1) +
  geom_text(
    aes(label = ifelse(strength > 0 & !is.na(rank), paste0("#", rank), "")),
    size = 2.2, color = "black"
  ) +
  facet_wrap(~direction) +
  scale_fill_gradient(
    low = "#F7FBFF", high = "#CB181D", limits = c(0, 100),
    trans = "sqrt", name = "Neutrophil share\nof pathway (%)"
  ) +
  labs(
    title = paste0(NEUTROPHIL_LABEL, " communication across all CellChat pathways"),
    subtitle = "Fill: contribution to each pathway; #rank: rank among all cell types",
    x = NULL, y = NULL,
    caption = "Outgoing: neutrophil-to-receiver probability summed over receivers; incoming: sender-to-neutrophil probability summed over senders."
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0)
  )

heat_height <- min(40, max(8, 0.22 * length(pathway_order) + 3))
ggsave(
  file.path(OUT, "FigS_Neutrophil_all_pathways_share_and_rank_heatmap.pdf"),
  p_heat, width = 13, height = heat_height, limitsize = FALSE
)

## ---------- 7. 图二：每个条件下中性粒细胞的 Top pathways ----------
pdf(
  file.path(OUT, "Neutrophil_top_pathways_outgoing_incoming_by_condition.pdf"),
  width = 13, height = 8, onefile = TRUE
)
for (cond in condition_levels) {
  dd <- top_pathways %>%
    filter(as.character(condition) == cond) %>%
    arrange(total_strength)
  if (nrow(dd) == 0) next

  pathway_levels <- unique(as.character(dd$pathway))
  dd_long <- dd %>%
    select(pathway, strength_outgoing, strength_incoming) %>%
    pivot_longer(
      cols = c(strength_outgoing, strength_incoming),
      names_to = "direction", values_to = "strength",
      names_prefix = "strength_"
    ) %>%
    mutate(
      pathway = factor(as.character(pathway), levels = pathway_levels),
      direction = factor(direction, levels = c("outgoing", "incoming"))
    )

  pp <- ggplot(dd_long, aes(x = pathway, y = strength, fill = direction)) +
    geom_col() +
    coord_flip() +
    facet_wrap(~direction, scales = "free_y") +
    scale_fill_manual(values = c(outgoing = "#D95F02", incoming = "#1B9E77")) +
    labs(
      title = paste0(NEUTROPHIL_LABEL, " top communication pathways: ", cond),
      subtitle = "Top pathways ranked by outgoing plus incoming strength",
      x = NULL, y = "Summed communication probability"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )
  print(pp)
}
dev.off()

## ---------- 8. 结果使用说明 ----------
writeLines(c(
  "Neutrophil communication audit",
  "==============================",
  paste0("Neutrophil label: ", NEUTROPHIL_LABEL),
  "",
  "01: 中性粒细胞各 pathway 的 outgoing/incoming 宽表汇总，优先查看。",
  "02: 中性粒细胞各 pathway 的长表，含 strength、pathway share、rank。",
  "03: 全部细胞类型各 pathway 的通讯强度和排名，用于复核中性粒细胞的相对位置。",
  "04: 中性粒细胞所有 pathway-level sender/receiver routes。",
  "05: 每个 pathway 的 Top routes。",
  "06: CXCL/IL1 的中性粒细胞相关 routes。",
  "07: 跨六个条件的 pathway 概览。",
  "08: 每个条件下按 outgoing+incoming 排名的 Top pathways。",
  "",
  "判读原则：",
  "1. 高 strength + 高 pathway share + 接近第 1 名：支持中性粒细胞是该 pathway 的主要参与者。",
  "2. 高 strength 但 pathway share 低或 rank 靠后：该 pathway 整体较强，但并非中性粒细胞特异突出。",
  "3. 只看 raw strength 容易受整体通路强度和对象差异影响，建议优先结合 share 与 rank。",
  "4. 若 CXCL/IL1 突出，可进一步查看 06 中的具体 sender/receiver routes。",
  "5. 这些结果均为 CellChat 推断的描述性通讯模式，不提供样本层面显著性证据。"
), file.path(OUT, "README_interpretation.txt"), useBytes = TRUE)

message("分析完成。输出目录: ", OUT)
message("首先查看: 01_neutrophil_all_pathways_outgoing_incoming_summary.csv")
message("然后查看: 06_neutrophil_CXCL_IL1_routes.csv 和两张 PDF 图。")
