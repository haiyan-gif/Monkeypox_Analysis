#!/usr/bin/env Rscript
# ============================================================
# step22C_centrality_figures_rerun.R
# ------------------------------------------------------------
# 只重画 step22b C 节的中心性热图, 不重建 CellChat 网络。
# 输入: results/step22_cellchat_{Vesicle|Pustule|Crust}_{infected|bystander}.rds
#       (step22b_network_enhanced_fixed.R 已生成)
# 输出: results/centrality/centrality_{Stage}_{Class}_combined.pdf
#         阶段: Pustule, Crust
#         类别: Inflammatory/Immune, Cell Adhesion/ECM
#         每页 2x2: 行 = Bystander / Infected, 列 = Outgoing / Incoming
#       results/centrality/centrality_celltype_colors.csv (颜色-细胞对照表)
# 需求实现:
#   1) 细胞颜色全部固定: 所有 panel 使用同一命名色板 celltype_cols;
#   2) 横坐标(细胞列)不标名字, 细胞身份由底部颜色条 + 右下角图例指示;
#   3) 细胞颜色图例置于页面右下角。
# 方法学说明:
#   热图自建, 数值与 CellChat::netAnalysis_signalingRole_heatmap 完全一致
#   (outgoing=outdeg / incoming=indeg, 每条通路按细胞行内最大值归一化,
#   0 值显示为白色 NA); 不调用该函数是为绕开其 color.use 内部按
#   names(color.use)<-colnames(mat) 强制改写、跨对象细胞数不一致即报错的缺陷。
# RStudio / Windows: 用 UTF-8 打开, 确认 BASE 后直接 Source (Ctrl+Shift+S)。
# ============================================================
suppressPackageStartupMessages({ library(CellChat); library(grid) })
for (pkg in c("ComplexHeatmap", "circlize", "RColorBrewer"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("需要 R 包: ", pkg)

BASE <- "E:/mpxv_windows_input_20261021"
RES  <- file.path(BASE, "results")
dir.create(file.path(RES, "centrality"), showWarnings = FALSE, recursive = TRUE)

stages_all    <- c("Vesicle", "Pustule", "Crust")
stages_plot   <- c("Pustule", "Crust")          # 只画这两个阶段
states        <- c("infected", "bystander")
classes_plot  <- c("Inflammatory/Immune", "Cell Adhesion/ECM")
state_labels   <- c(infected = "Infected", bystander = "Bystander")
pattern_labels <- c(outgoing = "Outgoing", incoming = "Incoming")

safe_pdf <- function(path, w, h, f) {
  dev_open <- FALSE
  tryCatch({ grDevices::pdf(path, width = w, height = h); dev_open <- TRUE; f() },
    error = function(e) cat("  [跳过]", basename(path), ":", conditionMessage(e), "\n"),
    finally = { if (dev_open) try(grDevices::dev.off(), silent = TRUE) })
  if (file.exists(path) && file.size(path) < 2000)   # 空页 PDF 体积极小, 多半是画图未执行
    cat("  [警告]", basename(path), "体积异常小, 可能为空白/损坏, 请检查\n")
}
classify_pathway <- function(pw) {   # 与 step22b 完全一致
  vapply(pw, function(p) {
    u <- toupper(p)
    if (grepl("IFN|IL[0-9]|TNF|MIF|OSM|CHEMERIN|LCK|GALECTIN|PROSTAGLANDIN|CYPA|CD39|ADENOSINE|MHC|SEMA|VCAM|CD46|VISFATIN|CCL|CXCL|BAFF|LIGHT|COMPLEMENT", u)) return("Inflammatory/Immune")
    if (grepl("LAMININ|FN1|THBS|TENASCIN|HSPG|CSPG4|CLDN|DESMOSOME|CDH|NCAM|L1CAM|EPH|PVR|CNTN|COLLAGEN|COL", u)) return("Cell Adhesion/ECM")
    if (grepl("TGF|EGF|EPGN|MK|GRN|ANGPTL|BMP|NOTCH|WNT|SLITRK|RELN|EDA|VEGF|FGF|PDGF|KIT", u)) return("Growth/Development")
    if (grepl("VWF|PAR|MPZ|FLRT|ADGRL", u)) return("Coagulation/Protease")
    "Other"
  }, character(1))
}

## ==================== 0. 读取已建网络 ====================
cc_list <- list()
for (st in stages_all) for (state in states) {
  tag <- paste0(st, "_", state)
  f <- file.path(RES, sprintf("step22_cellchat_%s.rds", tag))
  if (file.exists(f)) { cc_list[[tag]] <- readRDS(f); cat("读取:", tag, "\n") }
  else cat("[缺少, 跳过]", f, "\n")
}
if (length(cc_list) < 2) stop("可用 CellChat rds 不足, 请先运行 step22b 建网")

## ==================== 1. 固定细胞颜色 ====================
all_cells <- sort(unique(unlist(lapply(cc_list, function(cc) dimnames(cc@netP$prob)[[1]]))))
base_pal <- c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#A65628","#F781BF",
              "#999999","#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#FFD92F",
              "#E5C494","#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02",
              "#A6761D","#8DD3C7","#BEBADA","#FB8072","#80B1D3","#FDB462","#B3DE69",
              "#FCCDE5","#BC80BD","#CCEBC5","#1F78B4","#33A02C","#FF9E99")
if (length(all_cells) > length(base_pal))
  base_pal <- grDevices::colorRampPalette(base_pal)(length(all_cells))
celltype_cols <- setNames(base_pal[seq_along(all_cells)], all_cells)
write.csv(data.frame(celltype = all_cells, color = celltype_cols),
          file.path(RES, "centrality", "centrality_celltype_colors.csv"), row.names = FALSE)
cat("固定颜色细胞数:", length(all_cells), "\n")

## ==================== 2. 单 panel 热图 (复刻 CellChat 数值, 固定颜色, 隐藏列名) ====================
heat_col <- circlize::colorRamp2(seq(0, 1, length.out = 9), RColorBrewer::brewer.pal(9, "BuGn"))

make_ht <- function(tag, cl, pattern) {
  cc <- cc_list[[tag]]
  prob  <- cc@netP$prob
  centr <- cc@netP$centr
  if (is.null(prob) || is.null(centr)) { cat("  [跳过]", tag, ": 缺 prob/centr\n"); return(NULL) }
  cells <- dimnames(prob)[[1]]
  pws_sub <- dimnames(prob)[[3]][classify_pathway(dimnames(prob)[[3]]) == cl]
  pws_sub <- intersect(pws_sub, names(centr))
  if (length(pws_sub) < 2) { cat("  [跳过]", tag, cl, pattern, ": 通路数 < 2\n"); return(NULL) }
  key <- if (pattern == "outgoing") "outdeg" else "indeg"
  mat <- t(vapply(pws_sub, function(p) {        # 行=通路, 列=细胞; 与 CellChat 一致
    v <- centr[[p]][[key]][cells]; v[is.na(v)] <- 0; unname(v)
  }, numeric(length(cells))))
  dimnames(mat) <- list(pws_sub, cells)
  mat.ori <- mat
  mat <- sweep(mat, 1L, apply(mat, 1, max), "/", check.margin = FALSE)   # 行内 max 归一化
  mat[mat == 0] <- NA
  cell_cols <- celltype_cols[cells]                                     # 按名字取固定颜色
  col_ann <- ComplexHeatmap::HeatmapAnnotation(
    df = data.frame(group = cells), col = list(group = celltype_cols),
    which = "column", show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(0.2, "cm"))
  top_ann <- ComplexHeatmap::HeatmapAnnotation(
    Strength = ComplexHeatmap::anno_barplot(colSums(mat.ori), border = FALSE,
      gp = grid::gpar(fill = cell_cols, col = cell_cols)), show_annotation_name = FALSE)
  pSum <- rowSums(mat.ori); pSum.ori <- pSum                            # 右侧通路强度条 (同 CellChat 变换)
  pSum <- -1 / log(pSum); pSum[is.na(pSum)] <- 0
  idx1 <- which(is.infinite(pSum) | pSum < 0)
  if (length(idx1) > 0) {
    values.assign <- seq(max(pSum) * 1.1, max(pSum) * 1.5, length.out = length(idx1))
    pSum[idx1] <- values.assign[match(seq_along(idx1), sort(pSum.ori[idx1], index.return = TRUE)$ix)]
  }
  right_ann <- ComplexHeatmap::rowAnnotation(
    Strength = ComplexHeatmap::anno_barplot(pSum, border = FALSE), show_annotation_name = FALSE)
  ComplexHeatmap::Heatmap(mat, col = heat_col, na_col = "white", name = "Relative strength",
    bottom_annotation = col_ann, top_annotation = top_ann, right_annotation = right_ann,
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_column_names = FALSE,                                          # 横坐标不标细胞名
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 8),
    column_title = paste0(state_labels[strsplit(tag, "_")[[1]][2]], " - ", pattern_labels[pattern]),
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 8),
      title_position = "leftcenter-rot", border = NA, at = c(0, 1),
      legend_height = grid::unit(20, "mm"), labels_gp = grid::gpar(fontsize = 8),
      grid_width = grid::unit(2, "mm")))
}

## ==================== 3. 每阶段 x 每类别一页 (2x2, 右下角图例) ====================
plot_stage_class <- function(stage, cl) {
  tb <- paste0(stage, "_bystander"); ti <- paste0(stage, "_infected")
  if (!all(c(tb, ti) %in% names(cc_list))) { cat("  [跳过]", stage, cl, ": 缺 rds\n"); return(invisible()) }
  h_bys_out <- make_ht(tb, cl, "outgoing"); h_bys_in <- make_ht(tb, cl, "incoming")
  h_inf_out <- make_ht(ti, cl, "outgoing"); h_inf_in <- make_ht(ti, cl, "incoming")
  if (any(vapply(list(h_bys_out, h_bys_in, h_inf_out, h_inf_in), is.null, TRUE))) return(invisible())
  fname <- file.path(RES, "centrality",
                     sprintf("centrality_%s_%s_combined.pdf", stage, gsub("[^A-Za-z]", "", cl)))
  safe_pdf(fname, 15, 17, function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(3, 1,
                          heights = grid::unit.c(grid::unit(1, "null"),
                                                 grid::unit(1, "null"),
                                                 grid::unit(36, "mm")))))  # 底部图例条
    pushViewport(viewport(layout.pos.row = 1))   # 上行: Bystander
    ComplexHeatmap::draw(h_bys_out + h_bys_in, newpage = FALSE,
      column_title = paste0(stage, " Bystander - ", cl))
    popViewport()
    pushViewport(viewport(layout.pos.row = 2))   # 下行: Infected
    ComplexHeatmap::draw(h_inf_out + h_inf_in, newpage = FALSE,
      column_title = paste0(stage, " Infected - ", cl))
    popViewport()
    pushViewport(viewport(layout.pos.row = 3))   # 底部: 颜色-细胞图例 (右侧)
    grid::grid.text("Cell type", x = grid::unit(0.02, "npc"), y = grid::unit(0.5, "npc"),
                    just = c("left", "center"), gp = grid::gpar(fontface = "bold", fontsize = 9))
    lg <- grid::legendGrob(labels = names(celltype_cols), pch = 22,
                           gp = grid::gpar(fill = celltype_cols, fontsize = 8),
                           ncol = 6, byrow = TRUE,
                           hgap = grid::unit(2, "mm"), vgap = grid::unit(0.8, "mm"))
    pushViewport(viewport(x = grid::unit(0.99, "npc"), y = grid::unit(0.5, "npc"),
                          width = grid::unit(0.75, "npc"), height = grid::unit(1, "npc"),
                          just = c("right", "center")))
    grid.draw(lg)
    popViewport()
    popViewport()
    popViewport()
  })
  cat("  centrality/", basename(fname), "\n")
}

cat("\n===== 重画中心性热图 (Pustule/Crust, 合并 bystander+infected) =====\n")
for (st in stages_plot) for (cl in classes_plot) plot_stage_class(st, cl)
cat("完成\n")
