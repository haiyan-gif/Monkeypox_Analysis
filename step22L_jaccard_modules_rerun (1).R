#!/usr/bin/env Rscript
# ============================================================
# step22L_jaccard_modules_rerun.R
# 只重跑 step22b_network_enhanced 的 L 节, 不重新计算 CellChat 网络。
# 输入: results/step22_cellchat_{Vesicle|Pustule|Crust}_{infected|bystander}.rds
# RStudio / Windows: 用 UTF-8 打开, 确认 BASE 后直接 Source (Ctrl+Shift+S)。
# 输出: results/networks/jaccard_* 和 results/networks/jaccard_modules/*
# 注意: 模块/社区是描述性动态分组; infected vs bystander 显著性以 enhanced D 节为准。
# ============================================================
suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(ggplot2); library(tidyr); library(igraph)
})
.has_ph <- requireNamespace("pheatmap", quietly = TRUE)
if (!.has_ph) cat("[提示] 未安装 pheatmap: 热图用基础绘图, 以行名颜色标记社区\n")
BASE <- "E:/mpxv_windows_input_20261021"
RES <- file.path(BASE, "results")
dir.create(file.path(RES, "networks"), showWarnings = FALSE, recursive = TRUE)
stages <- c("Vesicle", "Pustule", "Crust")
states <- c("infected", "bystander")
class_cols <- c("Inflammatory/Immune" = "#E41A1C", "Cell Adhesion/ECM" = "#377EB8",
                "Growth/Development" = "#4DAF4A", "Coagulation/Protease" = "#984EA3",
                "Other" = "#999999")
`%||%` <- function(a, b) if (is.null(a)) b else a

safe_pdf <- function(path, w, h, f) {
  dev_open <- FALSE
  tryCatch({ grDevices::pdf(path, width = w, height = h); dev_open <- TRUE; f() },
    error = function(e) cat("  [跳过]", basename(path), ":", conditionMessage(e), "\n"),
    finally = { if (dev_open) try(grDevices::dev.off(), silent = TRUE) })
}
classify_pathway <- function(pw) {
  vapply(pw, function(p) {
    u <- toupper(p)
    if (grepl("IFN|IL[0-9]|TNF|MIF|OSM|CHEMERIN|LCK|GALECTIN|PROSTAGLANDIN|CYPA|CD39|ADENOSINE|MHC|SEMA|VCAM|CD46|VISFATIN|CCL|CXCL|BAFF|LIGHT|COMPLEMENT", u)) return("Inflammatory/Immune")
    if (grepl("LAMININ|FN1|THBS|TENASCIN|HSPG|CSPG4|CLDN|DESMOSOME|CDH|NCAM|L1CAM|EPH|PVR|CNTN|COLLAGEN|COL", u)) return("Cell Adhesion/ECM")
    if (grepl("TGF|EGF|EPGN|MK|GRN|ANGPTL|BMP|NOTCH|WNT|SLITRK|RELN|EDA|VEGF|FGF|PDGF|KIT", u)) return("Growth/Development")
    if (grepl("VWF|PAR|MPZ|FLRT|ADGRL", u)) return("Coagulation/Protease")
    "Other"
  }, character(1))
}
get_flow <- function(cc) {
  prob <- cc@netP$prob
  if (is.null(prob) || length(dim(prob)) != 3) return(NULL)
  v <- apply(prob, 3, sum); names(v) <- dimnames(prob)[[3]]
  sort(v, decreasing = TRUE)
}

cc_list <- list()
for (st in stages) for (state in states) {
  tag <- paste0(st, "_", state)
  f <- file.path(RES, sprintf("step22_cellchat_%s.rds", tag))
  if (file.exists(f)) {
    cc_list[[tag]] <- readRDS(f)
    cat("读取:", tag, "\n")
  } else cat("[缺少, 跳过]", f, "\n")
}
all_tags <- names(cc_list)
if (length(all_tags) < 2) stop("可用 CellChat rds 少于 2 组, 请先运行 step22b 建网")

## ==================== L. Jaccard 模块聚类 (infected + bystander) ====================
cat("\n===== L. Jaccard 模块聚类 =====\n")
## 方法学说明:
##   1) 模块成员只由 CellChatDB 中通路的配体/受体基因集 Jaccard 相似性决定, 与 state 无关;
##      k 默认仍为 4, 同时输出 k=2..8 的平均 silhouette, 供方法学复核。
##   2) 为比较两种感染状态, 通路全集取 infected 和 bystander 三期网络通路的并集;
##      每个模块分别输出 infected/bystander 的热图、轨迹和相关网络。
##   3) 模块内网络补充 louvain 社区检测; 热图行注释条和行顺序均标记这些社区。
##      community=0 表示该通路未进入 |r|>=0.7 的网络(孤立点), 不是一个生物学社区。
##      社区编号仅在当前“模块 x state”内有效; 不同 state 独立检测, 编号不强行对应。
##   4) z-score 在各 state 内部按通路跨三期计算, 适合看该状态内的相对动态;
##      infected-bystander 表为原始 flow 的描述性差值/log2FC, 不作为显著性检验。
##      infected vs bystander 的统计显著性仍以 D 节置换检验 + FDR 为准。
K_JACCARD  <- 4                 ## 参考 jaccard_k_silhouette.csv 调整; 不自动改 k, 保证结果可复现
COR_METHOD <- "pearson"        ## 与既有 Module_* 输出一致; n=3 时相关仅作定性分组
COR_CUT    <- 0.7

db <- CellChatDB.human$interaction
cplx <- CellChatDB.human$complex
expand_genes <- function(x) {
  if (x %in% rownames(cplx)) { g <- as.character(cplx[x, ]); g[!is.na(g) & g != ""] } else x
}
pw_gs <- tapply(seq_len(nrow(db)), db$pathway_name, function(ii)
  unique(unlist(lapply(ii, function(i) c(db$ligand[i], expand_genes(db$receptor[i]))))))

## 通路全集: 两种 state 均纳入, 保证后续 infected/bystander 使用同一套模块定义
allpw_net <- unique(unlist(lapply(all_tags, function(t) names(get_flow(cc_list[[t]])))))
allpw_net <- allpw_net[!is.na(allpw_net)]
jac <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) 0 else length(intersect(a, b)) / length(union(a, b))
}
n <- length(allpw_net)
jm <- matrix(0, n, n, dimnames = list(allpw_net, allpw_net))
for (i in 1:n) for (j in 1:n) if (i < j) {
  v <- jac(pw_gs[[allpw_net[i]]] %||% allpw_net[i], pw_gs[[allpw_net[j]]] %||% allpw_net[j])
  jm[i, j] <- v; jm[j, i] <- v
}
dm <- 1 - jm; dm[is.na(dm)] <- 1; diag(dm) <- 0
hcj <- hclust(as.dist(dm), method = "ward.D2")

## k 的依据: 不依赖 cluster 包, 直接由距离矩阵计算平均 silhouette
silhouette_base <- function(dmat, cl) {
  m <- as.matrix(dmat); nn <- length(cl); s <- numeric(nn)
  for (i in seq_len(nn)) {
    same <- which(cl == cl[i] & seq_len(nn) != i)
    if (length(same) == 0) { s[i] <- 0; next }
    a <- mean(m[i, same])
    other <- setdiff(unique(cl), cl[i])
    b <- if (length(other)) min(vapply(other, function(cc) mean(m[i, cl == cc]), numeric(1))) else 0
    s[i] <- if (max(a, b) == 0) 0 else (b - a) / max(a, b)
  }
  s
}
k_eval <- data.frame()
for (kk in 2:max(2, min(8, n - 1))) {
  clk <- cutree(hcj, k = kk)
  k_eval <- rbind(k_eval, data.frame(k = kk,
    mean_silhouette = mean(silhouette_base(dm, clk)),
    min_cluster_size = min(table(clk)), max_cluster_size = max(table(clk))))
}
write.csv(k_eval, file.path(RES, "networks", "jaccard_k_silhouette.csv"), row.names = FALSE)
k_suggest <- k_eval$k[which.max(k_eval$mean_silhouette)]
cat("  silhouette 建议 k=", k_suggest, "; 本次使用 k=", K_JACCARD, "\n", sep = "")
safe_pdf(file.path(RES, "networks", "jaccard_k_silhouette.pdf"), 7, 5, function() {
  par(mar = c(4.5, 4.5, 3, 1))
  plot(k_eval$k, k_eval$mean_silhouette, type = "b", pch = 19,
       xlab = "Number of Jaccard modules (k)", ylab = "Mean silhouette width",
       main = "Jaccard module number assessment")
  abline(v = K_JACCARD, lty = 2, col = "grey50")
})

cl <- cutree(hcj, k = K_JACCARD)
mem <- data.frame(Pathway = names(cl), Module = paste0("Module_", cl), stringsAsFactors = FALSE)
mem$Class <- vapply(mem$Pathway, classify_pathway, "")
write.csv(mem, file.path(RES, "networks", "jaccard_module_membership.csv"), row.names = FALSE)
if (.has_ph && max(jm) > 0) safe_pdf(file.path(RES, "networks", "jaccard_similarity_heatmap.pdf"), 14, 14, function() {
  o <- order(cl)
  ann <- data.frame(Cluster = factor(cl[o]), row.names = names(cl)[o])
  pheatmap::pheatmap(jm[o, o], color = colorRampPalette(c("white", "lightblue", "darkblue"))(50),
    breaks = seq(0, max(jm), length.out = 51),
    cluster_rows = FALSE, cluster_cols = FALSE, annotation_row = ann,
    fontsize_row = 6, fontsize_col = 6, main = "Pathway Jaccard similarity (clustered)")
}) else cat("  [跳过] Jaccard 热图: pheatmap 不可用或相似度矩阵全零\n")

## 每个 state 的 pathway x stage 原始 flow 矩阵和 state 内 z-score 矩阵
get_stage_flow_mat <- function(state) {
  tags <- intersect(paste0(stages, "_", state), all_tags)
  fm <- vapply(tags, function(t) {
    f <- get_flow(cc_list[[t]]); v <- f[allpw_net]; v[is.na(v)] <- 0; unname(v)
  }, numeric(length(allpw_net)))
  rownames(fm) <- allpw_net
  colnames(fm) <- gsub(paste0("_", state), "", tags)
  fm[, intersect(stages, colnames(fm)), drop = FALSE]
}
states_run <- states[vapply(states, function(s) any(paste0(stages, "_", s) %in% all_tags), logical(1))]
flow_raw <- lapply(states_run, get_stage_flow_mat); names(flow_raw) <- states_run
flow_z <- lapply(flow_raw, function(fm) {
  z <- t(scale(t(fm))); z[is.na(z)] <- 0; z
})

## 统一输出原始 flow 长表, 避免将两个 state 各自计算的 z-score 直接作强弱比较
flow_long <- bind_rows(lapply(states_run, function(s) {
  data.frame(Pathway = allpw_net, Module = mem$Module, Class = mem$Class,
             state = s, flow_raw[[s]], check.names = FALSE, row.names = NULL)
}))
write.csv(flow_long, file.path(RES, "networks", "jaccard_module_flow_by_state.csv"), row.names = FALSE)

## 描述性差值: 正数表示 infected 更高; 显著性请看 diff_pathways/01~03 表
if (all(c("infected", "bystander") %in% names(flow_raw))) {
  common_st <- intersect(colnames(flow_raw$infected), colnames(flow_raw$bystander))
  cmp <- data.frame(Pathway = allpw_net, Module = mem$Module, Class = mem$Class, row.names = NULL)
  for (st in common_st) {
    vi <- flow_raw$infected[allpw_net, st]; vb <- flow_raw$bystander[allpw_net, st]
    cmp[[paste0(st, "_delta")]] <- vi - vb
    cmp[[paste0(st, "_log2FC")]] <- log2((vi + 1e-6) / (vb + 1e-6))
  }
  write.csv(cmp, file.path(RES, "networks", "jaccard_module_infected_minus_bystander.csv"), row.names = FALSE)
}

community_cols <- function(lev) {
  lev <- as.character(lev); out <- character(length(lev)); names(out) <- lev
  out[lev == "0"] <- "grey80"
  if (any(lev != "0")) out[lev != "0"] <- grDevices::hcl.colors(sum(lev != "0"), "Dark 3")
  out
}

## 每模块 x 每 state: louvain 网络 -> 热图社区注释 -> 轨迹 -> 网络图
community_log <- list()
for (mn in unique(mem$Module)) {
  pws <- mem$Pathway[mem$Module == mn]
  if (length(pws) < 3) next
  subd <- file.path(RES, "networks", "jaccard_modules")
  dir.create(subd, showWarnings = FALSE, recursive = TRUE)

  for (s in states_run) {
    mat <- flow_z[[s]][pws, , drop = FALSE]; mat[is.na(mat)] <- 0
    if (ncol(mat) < 2) next

    ## 先做相关网络和 louvain, 热图与网络图共用同一份 community 编号
    cm <- cor(t(mat), method = COR_METHOD, use = "pairwise.complete.obs"); cm[is.na(cm)] <- 0
    cfl <- cm; cfl[abs(cfl) < COR_CUT] <- 0; diag(cfl) <- 0
    gm <- graph_from_adjacency_matrix(cfl, mode = "undirected", weighted = TRUE, diag = FALSE)
    gm <- delete.vertices(gm, degree(gm) == 0)
    comm <- rep(0, length(pws)); names(comm) <- pws
    if (vcount(gm) > 2) {
      lou <- cluster_louvain(gm, weights = abs(E(gm)$weight))
      comm[V(gm)$name] <- as.numeric(membership(lou))
      hubv <- tryCatch(as.numeric(hub_score(gm, weights = abs(E(gm)$weight))$vector),
                       error = function(e) rep(0.5, vcount(gm)))
      nd <- data.frame(id = V(gm)$name,
                       Class = mem$Class[match(V(gm)$name, mem$Pathway)],
                       community = as.numeric(membership(lou)), hub = hubv) %>%
        arrange(dplyr::desc(hub))
      nd$Class[is.na(nd$Class)] <- "Other"
      ed <- as.data.frame(as_edgelist(gm, names = TRUE)); colnames(ed) <- c("source", "target")
      ed$correlation <- E(gm)$weight; ed$sign <- ifelse(ed$correlation > 0, "positive", "negative")
      write.csv(nd, file.path(subd, paste0(mn, "_network_nodes_", s, ".csv")), row.names = FALSE)
      write.csv(ed, file.path(subd, paste0(mn, "_network_edges_", s, ".csv")), row.names = FALSE)
      write.csv(slice_head(nd, n = min(10, nrow(nd))),
                file.path(subd, paste0(mn, "_top_hubs_", s, ".csv")), row.names = FALSE)
    }
    community_log[[length(community_log) + 1]] <- data.frame(
      Pathway = pws, Module = mn, state = s, community = comm[pws],
      in_network = pws %in% V(gm)$name, row.names = NULL)

    ## 行顺序: 大社区在前, 社区内部沿用 z-score 的层次聚类顺序
    rs <- hclust(dist(mat)); hc_order <- rownames(mat)[rs$order]
    lev <- names(sort(table(comm), decreasing = TRUE))
    ord <- unlist(lapply(lev, function(cc) hc_order[comm[hc_order] == cc]))
    ccols <- community_cols(lev)
    ann <- data.frame(Community = factor(comm[ord], levels = lev), row.names = ord)
    ttl <- paste0(mn, " (", s, ", ", length(pws), " pathways): row strip = louvain community")

    if (.has_ph) {
      safe_pdf(file.path(subd, paste0(mn, "_heatmap_", s, ".pdf")), 10,
               max(7, length(pws) * 0.18), function() {
        print(pheatmap::pheatmap(mat[ord, , drop = FALSE],
          color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
          annotation_row = ann, annotation_colors = list(Community = ccols),
          cluster_rows = FALSE, cluster_cols = FALSE,
          fontsize_row = 5, fontsize_col = 11, main = ttl))
      })
    } else {
      ## 无 pheatmap 回退: 行名按 community 着色, 并加图例
      safe_pdf(file.path(subd, paste0(mn, "_heatmap_", s, ".pdf")), 10,
               max(7, length(pws) * 0.18), function() {
        par(mar = c(4, 8, 4, 2))
        image(t(mat[ord, , drop = FALSE]),
              col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
              xaxt = "n", yaxt = "n", main = ttl)
        axis(1, at = seq(0, 1, length.out = ncol(mat)), labels = colnames(mat), las = 2)
        for (ii in seq_along(ord))
          mtext(ord[ii], side = 2, at = seq(0, 1, length.out = length(ord))[ii],
                las = 2, cex = 0.45, line = 0.5, col = ccols[as.character(comm[ord[ii]])])
        legend("topright", legend = paste("Community", lev), fill = ccols, cex = 0.65, bty = "n")
      })
    }

    ## 轨迹: 与原脚本一致, 表示该 state 内各类通路的平均 z-score 动态
    ltd <- data.frame(Pathway = pws, mat, check.names = FALSE) %>%
      mutate(Class = mem$Class[match(pws, mem$Pathway)]) %>%
      tidyr::pivot_longer(cols = -c(Pathway, Class), names_to = "Stage", values_to = "z") %>%
      dplyr::group_by(Class, Stage) %>% dplyr::summarise(Mean = mean(z), SD = sd(z), .groups = "drop")
    p_tj <- ggplot(ltd, aes(x = factor(Stage, levels = stages), y = Mean, color = Class, group = Class)) +
      geom_line(linewidth = 1.4) + geom_point(size = 3) +
      geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD, fill = Class), alpha = 0.15, color = NA) +
      scale_color_manual(values = class_cols) + scale_fill_manual(values = class_cols) +
      labs(x = "Stage", y = "z-score", title = paste0(mn, " trajectory (", s, ", ", length(pws), " pathways)")) +
      theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(subd, paste0(mn, "_trajectory_", s, ".pdf")), p_tj, width = 9, height = 6)

    ## 网络图: 填色仍为功能 Class, 外框颜色为 louvain community (与热图注释一致)
    if (vcount(gm) > 2) {
      lay <- tryCatch(layout_with_fr(gm, weights = abs(E(gm)$weight), niter = 1000),
                      error = function(e) layout_with_fr(gm))
      safe_pdf(file.path(subd, paste0(mn, "_network_", s, ".pdf")), 16, 14, function() {
        par(mar = c(2, 2, 4, 2))
        hr <- range(hubv); vsz <- if (hr[2] > hr[1]) 5 + (hubv - hr[1]) / (hr[2] - hr[1]) * 18 else 10
        plot(gm, vertex.size = vsz, vertex.label.cex = 0.5, vertex.label.dist = 0.4,
             vertex.color = class_cols[nd$Class[match(V(gm)$name, nd$id)]],
             vertex.frame.color = ccols[as.character(comm[V(gm)$name])],
             edge.width = abs(E(gm)$weight) * 4, layout = lay,
             edge.color = ifelse(E(gm)$weight > 0, "#D73027", "#4575B4"),
             main = paste0(mn, " (", s, "): correlation network (|r| >= ", COR_CUT,
                           "); frame = louvain community"))
        legend("topleft", legend = names(class_cols), fill = class_cols, title = "Class", cex = 0.8, bty = "n")
        legend("topright", legend = paste("Community", lev), fill = ccols, title = "Community", cex = 0.7, bty = "n")
        legend("bottomright", legend = c("Positive", "Negative"), col = c("#D73027", "#4575B4"),
               lwd = 3, cex = 0.8, bty = "n")
      })
    }
  }
}
comm_df <- bind_rows(community_log)
write.csv(comm_df, file.path(RES, "networks", "jaccard_module_network_communities.csv"), row.names = FALSE)
cat("  Jaccard 聚类完成: silhouette + 两种 state 模块动态 + louvain 社区注释\n")

cat("\nJaccard / louvain 模块重跑完成\n")
