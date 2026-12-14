#!/usr/bin/env Rscript
# ============================================================
# step7 v2: 亚聚类精细注释写回总对象
# ★ 修正 (2026-10-20): 髓系簇 6/9/19 不再并入 pDC。
#   依据: 该群体 843 细胞 中位基因数仅 428、MT>50%、IL3RA/TCF4/LILRA4
#   阳性率 3-16%, 判定为低置信注释 (环境RNA/濒死细胞为主, 混极少量真pDC),
#   统一标记为 Excluded_lowconf_pDC 并剔除出 use_in_analysis。
#   下游 step8-22 全部重跑。
# 用法: ~/r_env/bin/Rscript step7_writeback_fine.R（几分钟）
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr)})

BASE <- "/home/luhf/mpxv"
obj <- readRDS(file.path(BASE, "results/annotated_final.rds"))
t   <- readRDS(file.path(BASE, "results/T_subclustered.rds"))
mye <- readRDS(file.path(BASE, "results/myeloid_subclustered.rds"))

obj$cell_type_fine <- obj$cell_type   # 非免疫细胞继承全局注释
obj$lowconf        <- FALSE

# ---------- T/NK 注释（14簇）----------
t_map <- c(
  "0"  = "CD4_T_naive_TCM",
  "1"  = "T_mixed_lowconf",
  "2"  = "CD8_T_effector",
  "3"  = "T_cycling_CTL",
  "4"  = "Treg_effector",
  "5"  = "NK_cells",
  "6"  = "T_effector",
  "7"  = "Treg_resting",
  "8"  = "gdT_TRDC",
  "9"  = "gdT_TRGC2",
  "10" = "Cytotoxic_gdT_NK",
  "11" = "T_IL2RA_lowconf",
  "12" = "T_effector",
  "13" = "B_cells"
)
m <- match(colnames(obj), colnames(t))
sel <- !is.na(m)
tlab <- unname(t_map[as.character(t$seurat_clusters[m[sel]])])
obj$cell_type_fine[sel] <- tlab
obj$lowconf[sel] <- tlab %in% c("T_mixed_lowconf", "T_IL2RA_lowconf")

# ---------- 髓系注释（21簇 -> 收敛, pDC 三簇剔除）----------
mye_map <- c(
  "0"  = "Neutrophils",             # ISG+ 带病毒
  "1"  = "LowQuality_MT",           # 剔除
  "2"  = "Mac_inflammatory",        # IL1B+ INHBA+
  "3"  = "Mac_M2",                  # C1Q+ FOLR2+ MERTK+
  "4"  = "Neutrophils",             # 并入中性粒
  "5"  = "Monocytes",               # VCAN+ CD14+
  "6"  = "Excluded_lowconf_pDC",    # ★ 修正: 原"弱信号并入pDC", 质量不达标, 剔除
  "7"  = "LowQuality_ambient",      # 剔除
  "8"  = "cDC2_LC_mix",             # CD1C+ FCER1A+
  "9"  = "Excluded_lowconf_pDC",    # ★ 修正: 原"CADM1+并入pDC", 同上剔除
  "10" = "Langerhans",              # CD207+ CD1A+
  "11" = "Langerhans",
  "12" = "Mast_cells",              # HDC+
  "13" = "Mac_M2",                  # C1Q+，并入
  "14" = "LowQuality_tiny",         # 剔除（11细胞）
  "15" = "Doublet_T_Neut",          # 剔除（双联体）
  "16" = "Mast_cells",              # TPSAB1+ TPSB2+ 纯
  "17" = "B_cells",                 # 增殖期B
  "18" = "Mac_M2",                  # C1Q+，并入
  "19" = "Excluded_lowconf_pDC",    # ★ 修正: 原"纯IL3RA+TCF4+pDC", 群体级验证
                                    #   marker阳性率仅7-16%, MT>50%, 整体剔除
  "20" = "MigDC"                    # CCR7+ LAMP3+ FSCN1+
)
m2 <- match(colnames(obj), colnames(mye))
sel2 <- !is.na(m2)
mlab <- unname(mye_map[as.character(mye$seurat_clusters[m2[sel2]])])
obj$cell_type_fine[sel2] <- mlab
obj$lowconf[sel2] <- obj$lowconf[sel2] |
  mlab %in% c("LowQuality_MT", "LowQuality_ambient", "LowQuality_tiny",
              "Doublet_T_Neut", "Excluded_lowconf_pDC")

# ---------- 更新分析准入标记 ----------
obj$use_in_analysis <- !obj$is_doublet & !obj$lowconf

# ---------- 统计输出 ----------
cat("===== 精细细胞类型统计 =====\n")
print(sort(table(obj$cell_type_fine), decreasing = TRUE))

cat("\n===== 低置信/剔除细胞数 =====\n")
cat("lowconf:", sum(obj$lowconf),
    "| doublet:", sum(obj$is_doublet),
    "| Excluded_lowconf_pDC:", sum(obj$cell_type_fine == "Excluded_lowconf_pDC"),
    "| 最终入分析:", sum(obj$use_in_analysis), "/", ncol(obj), "\n")

write.csv(data.frame(cell_type_fine = sort(unique(obj$cell_type_fine))),
          file.path(BASE, "results/fine_annotation_key.csv"),
          row.names = FALSE)
write.csv(as.data.frame.matrix(table(obj$cell_type_fine, obj$stage)),
          file.path(BASE, "results/celltype_fine_by_stage.csv"))
write.csv(as.data.frame.matrix(table(obj$cell_type_fine, obj$infection)),
          file.path(BASE, "results/celltype_fine_by_infection.csv"))
write.csv(obj@meta.data,
          file.path(BASE, "results/final_cell_metadata.csv"))

saveRDS(obj, file.path(BASE, "results/annotated_fine.rds"))
cat("\n完成: annotated_fine.rds + 三张统计表 (★ pDC 已剔除, 请重跑 step8 及以后全部脚本)\n")
