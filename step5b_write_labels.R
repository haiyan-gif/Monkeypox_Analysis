#!/usr/bin/env Rscript
# ============================================================
# step5b: 写入细胞类型注释 + 标记问题簇（终版）
# 输出: annotated_final.rds + cluster_annotation.csv + celltype_by_stage.csv
# 用法: ~/r_env/bin/Rscript step5b_write_labels.R（几分钟）
# ============================================================
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(dplyr))

BASE <- "/home/luhf/mpxv"
obj  <- readRDS(file.path(BASE, "results/annotated_clusters.rds"))

ct <- c(
  "0"="KC_Spinous","1"="KC_Basal_KRT15","2"="KC_Basal_Activated",
  "3"="KC_Inflammatory","4"="KC_Granular","5"="KC_Cycling",
  "6"="T_cells","7"="Endothelium","8"="KC_Spinous","9"="KC_Spinous",
  "10"="MacMono_Mixed","11"="KC_Basal_KRT17","12"="Neutrophil_Mast_Mixed",
  "13"="pDC","14"="SweatDuct","15"="Fibroblast","16"="Pericyte_SMC",
  "17"="SweatGland_KIT","18"="KC_Activated_Inflamed","19"="KC_Spinous",
  "20"="SweatGland","21"="NK_cells","22"="KC_Spinous_Activated",
  "23"="Melanocyte","24"="APC_Mixed","25"="Epithelial_Stem_KRT15",
  "26"="Appendage_Cycling","27"="Doublet_Suspect","28"="SweatDuct",
  "29"="KC_Spinous"
)

cl <- as.character(obj$RNA_snn_res.0.8)
obj$cell_type <- unname(ct[cl])
obj$cell_type[is.na(obj$cell_type)] <- "Unassigned"

obj$cell_type_major <- ifelse(grepl("^KC", obj$cell_type), "Keratinocytes",
  ifelse(obj$cell_type %in% c("T_cells","NK_cells"), "T/NK",
  ifelse(obj$cell_type %in% c("MacMono_Mixed","Neutrophil_Mast_Mixed","pDC","APC_Mixed"), "Myeloid",
  ifelse(obj$cell_type %in% c("Fibroblast","Pericyte_SMC","Endothelium"), "Stromal",
  ifelse(grepl("^Sweat|^Appendage|^Epithelial", obj$cell_type), "Appendage",
  ifelse(obj$cell_type == "Doublet_Suspect", "Doublet", "Other"))))))

obj$is_doublet      <- obj$cell_type == "Doublet_Suspect"
obj$is_mixed_apc    <- obj$cell_type == "APC_Mixed"
obj$use_in_analysis <- !obj$is_doublet

write.csv(data.frame(cluster = names(ct), cell_type = unname(ct)),
          file.path(BASE, "results/cluster_annotation.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(table(obj$cell_type, obj$stage)),
          file.path(BASE, "results/celltype_by_stage.csv"))
write.csv(as.data.frame.matrix(table(obj$cell_type_major, obj$stage)),
          file.path(BASE, "results/celltype_major_by_stage.csv"))

cat("===== 细胞类型统计 =====\n")
print(sort(table(obj$cell_type), decreasing = TRUE))
cat("\n双联体(剔除):", sum(obj$is_doublet),
    "| 混合APC(待拆):", sum(obj$is_mixed_apc), "\n")

saveRDS(obj, file.path(BASE, "results/annotated_final.rds"))
cat("\n完成: annotated_final.rds + 三个注释表\n")
