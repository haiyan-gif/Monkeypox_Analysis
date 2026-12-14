#!/usr/bin/env Rscript
# ============================================================
# step22C_centrality_figures_unifiedRows.R
# ------------------------------------------------------------
# step22C_centrality_figures_rerun.R 的"统一通路行"变体版本:
#   每页 4 个 panel 共享同一套通路行 (bystander+infected 并集,
#   按合计强度降序统一排序; 某 panel 缺失的通路整行补白),
#   细胞列也统一为两对象并集、按全局固定顺序排列, 缺失补白。
# 与上一版输出互不覆盖: 文件名带 _unifiedRows 后缀。
# 输入: results/step22_cellchat_{Vesicle|Pustule|Crust}_{infected|bystander}.rds
# 输出: results/centrality/centrality_{Stage}_{Class}_combined_unifiedRows.pdf
#       results/centrality/centrality_celltype_colors.csv
# 数值口径与 CellChat::netAnalysis_signalingRole_heatmap 一致
#   (outgoing=outdeg / incoming=indeg, 通路行内 max 归一化, 0/缺失显示白色)。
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

## ==================== 2. 单 panel 热图 (统一行/列, 缺失补白) ====================
heat_col <- circlize::colorRamp2(seq(0, 1, length.out = 9), RColorBrewer::brewer.pal(9, "BuGn"))

class_pathways <- function(tag, cl) {   # 该对象中属于功能类 cl 的通路
  pws <- dimnames(cc_list[[tag]]@netP$prob)[[3]]
  intersect(pws[classify_pathway(pws) == cl], names(cc_list[[tag]]@netP$centr))
}

make_ht <- function(tag, cl, pattern, rows_fix, cols_fix) {
  cc <- cc_list[[tag]]
  centr <- cc@netP$centr
  if (is.null(centr)) { cat("  [跳过]", tag, ": 缺 centr\n"); return(NULL) }
  pws_obj <- class_pathways(tag, cl)
  cells_obj <- dimnames(cc@netP$prob)[[1]]
  key <- if (pattern == "outgoing") "outdeg" else "indeg"
  mat <- matrix(0, nrow = length(rows_fix), ncol = length(cols_fix),
                dimnames = list(rows_fix, cols_fix))
  for (p in intersect(rows_fix, pws_obj)) {     # 只填该对象真实存在的通路, 其余留 0->白
    v <- centr[[p]][[key]]
    cp <- intersect(cols_fix, names(v))
    if (length(cp) > 0) { vv <- v[cp]; cp2 <- cp[!is.na(cp)]; mat[p, cp2] <- unname(v[cp2]) }
  }
  mat.ori <- mat
  rmax <- apply(mat, 1, max)
  mat <- sweep(mat, 1L, rmax, "/", check.margin = FALSE)   # 行内 max 归一化
  mat[mat == 0 | is.nan(mat)] <- NA                        # 全零行 -> 整行白色
  cell_cols <- celltype_cols[cols_fix]
  col_ann <- ComplexHeatmap::HeatmapAnnotation(
    df = data.frame(group = cols_fix), col = list(group = celltype_cols),
    which = "column", show_legend = FALSE, show_annotation_name = FALSE,
    simple_anno_size = grid::unit(0.2, "cm"))
  top_ann <- ComplexHeatmap::HeatmapAnnotation(
    Strength = ComplexHeatmap::anno_barplot(colSums(mat.ori), border = FALSE,
      gp = grid::gpar(fill = cell_cols, col = cell_cols)), show_annotation_name = FALSE)
  pSum <- rowSums(mat.ori); pSum.ori <- pSum                # 右侧通路强度条 (同 CellChat 变换)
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
    show_column_names = FALSE,                               # 横坐标不标细胞名
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 8),
    column_title = paste0(state_labels[strsplit(tag, "_")[[1]][2]], " - ", pattern_labels[pattern]),
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 8),
      title_position = "leftcenter-rot", border = NA, at = c(0, 1),
      legend_height = grid::unit(20, "mm"), labels_gp = grid::gpar(fontsize = 8),
      grid_width = grid::unit(2, "mm")))
}

## ==================== 3. 每阶段 x 每类别一页 (2x2, 统一行/列, 右下角图例) ====================
plot_stage_class <- function(stage, cl) {
  tb <- paste0(stage, "_bystander"); ti <- paste0(stage, "_infected")
  if (!all(c(tb, ti) %in% names(cc_list))) { cat("  [跳过]", stage, cl, ": 缺 rds\n"); return(invisible()) }
  ## 统一通路行: 两对象并集, 按四 panel 合计强度 (outdeg+indeg) 降序
  rows_union <- union(class_pathways(tb, cl), class_pathways(ti, cl))
  if (length(rows_union) < 2) { cat("  [跳过]", stage, cl, ": 通路数 < 2\n"); return(invisible()) }
  pw_score <- vapply(rows_union, function(p) {
    s <- 0
    for (tg in c(tb, ti)) {
      cen <- cc_list[[tg]]@netP$centr[[p]]
      if (!is.null(cen)) s <- s + sum(cen$outdeg, na.rm = TRUE) + sum(cen$indeg, na.rm = TRUE)
    }
    s
  }, numeric(1))
  rows_fix <- names(sort(pw_score, decreasing = TRUE))
  ## 统一细胞列: 两对象并集, 按全局 all_cells 顺序
  cols_fix <- intersect(all_cells,
                        union(dimnames(cc_list[[tb]]@netP$prob)[[1]],
                              dimnames(cc_list[[ti]]@netP$prob)[[1]]))
  h_bys_out <- make_ht(tb, cl, "outgoing", rows_fix, cols_fix)
  h_bys_in  <- make_ht(tb, cl, "incoming", rows_fix, cols_fix)
  h_inf_out <- make_ht(ti, cl, "outgoing", rows_fix, cols_fix)
  h_inf_in  <- make_ht(ti, cl, "incoming", rows_fix, cols_fix)
  if (any(vapply(list(h_bys_out, h_bys_in, h_inf_out, h_inf_in), is.null, TRUE))) return(invisible())
  fname <- file.path(RES, "centrality",
                     sprintf("centrality_%s_%s_combined_unifiedRows.pdf", stage, gsub("[^A-Za-z]", "", cl)))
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

cat("\n===== 重画中心性热图 (统一通路行版本, Pustule/Crust) =====\n")
for (st in stages_plot) for (cl in classes_plot) plot_stage_class(st, cl)
cat("完成\n")
