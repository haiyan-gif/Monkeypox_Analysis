cat > /home/luhf/mpxv/scripts/step24_marker_dotplot_fine.R << 'EOF'
#!/usr/bin/env Rscript
# ============================================================
# step24: 30 精细细胞类型 canonical marker 气泡图 (Fig 1b 级)
# 输入: annotated_fine.rds (v4) | 输出: fig24_marker_dotplot_fine png/pdf/csv
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(ggplot2)})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
obj  <- readRDS(file.path(RES, "annotated_fine.rds"))
obj  <- subset(obj, subset = use_in_analysis)
cat("cells:", ncol(obj), "\n")

## 谱系分组的类型顺序 (按Fig1b惯例: 上皮->附属器->基质->T/NK->髓系)
TYPE_ORDER <- c(
  "KC_Basal_KRT15","KC_Basal_KRT17","KC_Basal_Activated","KC_Inflammatory",
  "KC_Spinous","KC_Spinous_Activated","KC_Granular","KC_Cycling",
  "KC_Activated_Inflamed",
  "Epithelial_Stem_KRT15","SweatDuct","SweatGland","SweatGland_KIT","Appendage_Cycling",
  "Fibroblast","Endothelium","Pericyte_SMC","Melanocyte",
  "CD4_T","CD8_T","Treg","NK_cells","gdT","B_cells",
  "Neutrophils","Monocytes","Mac_inflammatory","Mac_M2",
  "Langerhans","cDC2_LC_mix","Mast_cells")
obj$cell_type_fine <- factor(as.character(obj$cell_type_fine), levels = TYPE_ORDER)

MARKERS <- c(
  ## KC
  "KRT5","KRT14","KRT15","KRT17","KRT1","KRT10","LOR","FLG","MKI67","TOP2A",
  "KRT16","KRT6A","KRT6B","SPRR1B",
  ## Appendage
  "KRT19","KRT7","KRT8","KRT18","KIT","DCD","SCGB2A2",
  ## Stroma
  "COL1A1","COL1A2","DCN","LUM","PECAM1","VWF","CDH5","RGS5","ACTA2","MCAM",
  "PMEL","MLANA","TYRP1",
  ## T/NK/B
  "CD3D","CD3E","TRAC","CD4","IL7R","CCR7","CD8A","CD8B","GZMK","FOXP3","IL2RA",
  "CTLA4","NKG7","GNLY","KLRD1","TRDC","TRGC1","TRGC2","CD79A","MS4A1",
  ## Myeloid
  "FCGR3B","CSF3R","S100A8","S100A9","MPO","VCAN","CD14","LST1","S100A12",
  "IL1B","TNF","CCL3","CD163","MRC1","MERTK","C1QA","C1QB","C1QC",
  "CD1C","FCER1A","CLEC10A","CD207","CD1A","TPSAB1","TPSB2","CPA3"
)
have <- MARKERS[MARKERS %in% rownames(obj)]
cat("markers in matrix:", length(have), "/", length(MARKERS), "\n")
missing <- setdiff(MARKERS, have)
if (length(missing)) cat("缺失:", paste(missing, collapse = ", "), "\n")

p <- DotPlot(obj, features = have, group.by = "cell_type_fine", assay = "RNA") +
  RotatedAxis() +
  scale_color_gradientn(colors = c("lightgrey", "#2166AC", "#B2182B")) +
  theme(axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 10))

ggsave(file.path(RES, "fig24_marker_dotplot_fine.png"), p, width = 26, height = 9, dpi = 300)
ggsave(file.path(RES, "fig24_marker_dotplot_fine.pdf"), p, width = 26, height = 9)
write.csv(p$data, file.path(RES, "fig24_marker_dotplot_fine_data.csv"), row.names = FALSE)
cat("完成: fig24_marker_dotplot_fine.png/.pdf/_data.csv\n")
EOF

/home/luhf/r_env/bin/Rscript /home/luhf/mpxv/scripts/step24_marker_dotplot_fine.R 2>&1 | tee /home/luhf/mpxv/results/logs_rerun/step24.log