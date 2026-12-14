#!/usr/bin/env Rscript
# ============================================================
# step13: 图表-数据表对齐导出 (每张图对应一个同名 CSV)
# 输出: results/figure_tables/figXX_描述_table.csv
# 用法: micromamba run -p ~/r_cc Rscript step13_export_figure_tables.R
# ============================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})
BASE   <- "/home/luhf/mpxv"
RES    <- file.path(BASE, "results")
OUT    <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
stages <- c("Normal","Vesicle","Pustule","Crust")

cp <- function(src, dst_name) {
  if (file.exists(src)) { file.copy(src, file.path(OUT, dst_name), overwrite = TRUE)
    cat("复制:", dst_name, "\n") }
}

# ---------- fig08 系列 ----------
cp(file.path(RES, "main_infection_rate_overall.csv"),        "fig08_1_infection_rate_overall_table.csv")
cp(file.path(RES, "main_infection_rate_by_type_stage.csv"),  "fig08_2_infection_rate_heatmap_table.csv")
cp(file.path(RES, "main_myeloid_focus_table.csv"),           "fig08_2b_myeloid_focus_table.csv")

main <- read.csv(file.path(RES, "main_infection_rate_by_type_stage.csv"), stringsAsFactors = FALSE)
main %>% select(cell_type_fine, stage, median_viral_umi_infected) %>%
  pivot_wider(names_from = stage, values_from = median_viral_umi_infected) %>%
  write.csv(file.path(OUT, "fig08_3_viral_load_heatmap_table.csv"), row.names = FALSE)
cat("生成: fig08_3\n")

major <- main %>% mutate(major = case_when(
    grepl("^KC", cell_type_fine) ~ "Keratinocytes",
    cell_type_fine %in% c("T_cells","NK_cells","CD4_T_naive_TCM","CD8_T_effector",
      "T_cycling_CTL","Treg_effector","Treg_resting","T_effector","gdT_TRDC","gdT_TRGC2",
      "Cytotoxic_gdT_NK") ~ "T/NK",
    cell_type_fine %in% c("MacMono_Mixed","Neutrophil_Mast_Mixed","pDC","APC_Mixed",
      "Neutrophils","Mac_M2","Mac_inflammatory","Monocytes","Langerhans","Mast_cells",
      "MigDC","cDC2_LC_mix") ~ "Myeloid",
    cell_type_fine %in% c("Fibroblast","Pericyte_SMC","Endothelium") ~ "Stromal",
    TRUE ~ "Other")) %>%
  group_by(major, stage) %>%
  summarise(n_total = sum(n_total), n_infected = sum(n_infected),
            rate = round(100*n_infected/n_total, 2), .groups = "drop")
write.csv(major, file.path(OUT, "fig08_4_major_lineage_trajectory_table.csv"), row.names = FALSE)
cat("生成: fig08_4\n")

if (file.exists(file.path(RES, "annotated_fine.rds")) &&
    requireNamespace("Seurat", quietly = TRUE)) {   # ★ 修正: 纯CellChat环境无Seurat时跳过本块
  obj <- readRDS(file.path(RES, "annotated_fine.rds"))
  obj <- subset(obj, subset = use_in_analysis)
  vl <- obj@meta.data %>% filter(k > 0) %>% group_by(cell_type_fine) %>%
    summarise(n = n(), median = median(k), p25 = quantile(k, .25),
              p75 = quantile(k, .75), max = max(k), .groups = "drop")
  write.csv(vl, file.path(OUT, "fig08_6_viral_load_violin_table.csv"), row.names = FALSE)
  cat("生成: fig08_6\n")
  rm(obj); gc()
}

# ---------- fig09 系列 ----------
cp(file.path(RES, "step9_ISG_by_celltype.csv"), "fig09_1_ISG_summary_table.csv")
cp(file.path(RES, "step9_DEG_infected_vs_bystander.csv"), "fig09_DEG_full_table.csv")

if (file.exists(file.path(RES, "step9_DEG_infected_vs_bystander.csv"))) {
  deg <- read.csv(file.path(RES, "step9_DEG_infected_vs_bystander.csv"), stringsAsFactors = FALSE)
  deg %>% filter(p_val_adj < 0.05) %>%
    group_by(cell_type, direction = ifelse(avg_log2FC > 0, "up_in_infected", "down_in_infected")) %>%
    summarise(n = n(), .groups = "drop") %>%
    pivot_wider(names_from = direction, values_from = n, values_fill = 0) %>%
    write.csv(file.path(OUT, "fig09_2_DEG_counts_table.csv"), row.names = FALSE)
  cat("生成: fig09_2\n")
}

# ---------- fig10 系列 (需 CellChat 对象) ----------
suppressPackageStartupMessages(library(CellChat))
cc_list <- lapply(stages, function(st) {
  f <- file.path(RES, sprintf("step10_cellchat_%s.rds", st))
  if (file.exists(f)) readRDS(f) else NULL })
names(cc_list) <- stages
cc_list <- cc_list[!sapply(cc_list, is.null)]

if (length(cc_list) == 4) {
  iw <- data.frame(
    stage = stages,
    interaction_count = sapply(cc_list, function(cc) sum(cc@net$count)),
    interaction_weight = sapply(cc_list, function(cc) sum(cc@net$weight)))
  write.csv(iw, file.path(OUT, "fig10_1_interaction_count_weight_table.csv"), row.names = FALSE)
  cat("生成: fig10_1\n")

  groups_list <- lapply(cc_list, function(cc) levels(cc@idents))
  common_groups <- Reduce(intersect, groups_list)
  diff_all <- data.frame()
  for (pair in list(c("Pustule","Normal"), c("Crust","Normal"), c("Crust","Pustule"))) {
    A <- pair[1]; B <- pair[2]
    wa <- cc_list[[A]]@net$weight[common_groups, common_groups]
    wb <- cc_list[[B]]@net$weight[common_groups, common_groups]
    df <- (wa - wb) %>% as.data.frame() %>%
      tibble::rownames_to_column("sender") %>%
      pivot_longer(-sender, names_to = "receiver", values_to = "diff") %>%
      filter(sender != receiver) %>%
      mutate(comparison = paste(A, "vs", B)) %>%
      slice_max(order_by = abs(diff), n = 50, with_ties = FALSE)
    diff_all <- rbind(diff_all, df)
  }
  write.csv(diff_all, file.path(OUT, "fig10_3_diffnet_top50_table.csv"), row.names = FALSE)
  cat("生成: fig10_3\n")
}

cp(file.path(RES, "step10_pathway_information_flow.csv"), "fig10_2_pathway_flow_table.csv")
cp(file.path(RES, "step10_celltype_hub_flow.csv"),        "fig10_2b_celltype_hub_table.csv")

if (file.exists(file.path(RES, "step10_pathway_information_flow.csv"))) {
  flow <- read.csv(file.path(RES, "step10_pathway_information_flow.csv"), stringsAsFactors = FALSE)
  flow %>% pivot_wider(names_from = stage, values_from = flow) %>%
    mutate(across(all_of(stages), ~ ifelse(Normal > 0, . / Normal, NA))) %>%
    select(pathway, Vesicle, Pustule, Crust) %>%
    write.csv(file.path(OUT, "fig10_5_foldchange_table.csv"), row.names = FALSE)
  cat("生成: fig10_5\n")
  AXIS <- c("MIF","CXCL","CCL","IL6","TNF","IFN-II","LIGHT","BAFF")
  flow %>% filter(pathway %in% AXIS) %>%
    write.csv(file.path(OUT, "fig10_6_key_axes_table.csv"), row.names = FALSE)
  cat("生成: fig10_6\n")
}

# ---------- fig11 系列 ----------
cp(file.path(RES, "step11_regulon_infected_vs_bystander.csv"), "fig11_1_regulon_wilcox_table.csv")
if (file.exists(file.path(BASE, "pyscenic/auc_mtx.csv"))) {
  auc <- read.csv(file.path(BASE, "pyscenic/auc_mtx.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  meta <- read.csv(file.path(BASE, "pyscenic/meta_for_grn.csv"), stringsAsFactors = FALSE, row.names = 1)
  common <- intersect(colnames(auc), rownames(meta))
  df <- as.data.frame(t(auc[, common])); df$cell <- rownames(df)
  md <- meta[common, , drop = FALSE]; md$cell <- rownames(md)
  long <- df %>% pivot_longer(-cell, names_to = "regulon", values_to = "auc") %>%
    left_join(md %>% select(cell, stage), by = "cell")
  traj <- long %>% group_by(regulon, stage) %>%
    summarise(mean_auc = round(mean(auc), 4), .groups = "drop") %>%
    pivot_wider(names_from = stage, values_from = mean_auc)
  write.csv(traj, file.path(OUT, "fig11_2_regulon_auc_by_stage_table.csv"), row.names = FALSE)
  cat("生成: fig11_2\n")
}

# ---------- fig12 系列 ----------
cp(file.path(RES, "step12_gsea_by_celltype.csv"),            "fig12_1_gsea_table.csv")
cp(file.path(RES, "step12_viralload_ISG_correlation.csv"),   "fig12_2_rho_table.csv")
cp(file.path(RES, "step12_recruitment_axes.csv"),            "fig12_3_recruitment_axes_table.csv")

cat("\n全部完成。目录:", OUT, "\n")
print(list.files(OUT))
