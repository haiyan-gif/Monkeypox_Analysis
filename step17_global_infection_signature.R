#!/usr/bin/env Rscript
# ============================================================
# step17: 跨细胞类型 meta 分析 (感染 vs 旁观) + GSEA + STRING hub
# 输入: results/step9_DEG_infected_vs_bystander.csv (step9 已产出, 不重跑DE)
# 逻辑: 每基因 meta_score = Σ_types sign(log2FC) * (-log10 p)  ——
#       避免"不分类型全局DE"的细胞组成混杂; 回答"跨类型保守的感染应答"
# 输出: fig17_0/1/2/3 + step17_*.csv
# 环境: micromamba run -p ~/r_cc Rscript step17_global_infection_signature.R
# 依赖: STRING 静态文件 (一次性下载, 见脚本尾部注释)
# ============================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(fgsea); library(igraph)
})
BASE <- "/home/luhf/mpxv"
RES  <- file.path(BASE, "results")
OUT  <- file.path(RES, "figure_tables")
dir.create(OUT, showWarnings = FALSE)
save_figs <- function(p, name, w, h) {
  ggsave(file.path(RES, paste0(name, ".png")), p, width=w, height=h, dpi=200)
  ggsave(file.path(RES, paste0(name, ".pdf")), p, width=w, height=h)
}

# ---------- ISG 核心 (hub 网络高亮用) ----------
ISG <- c("IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3",
         "RSAD2","GBP1","GBP4","IFI6","IFI27","IFI44L","IFI44","SIGLEC1",
         "CXCL10","CCL5","XAF1","IFIH1","DDX58","STAT1","IRF7","IRF9","TNFSF10")

# ================= 1. 跨类型 meta 排名 =================
deg <- read.csv(file.path(RES, "step9_DEG_infected_vs_bystander.csv"),
                stringsAsFactors = FALSE)
cat("step9 DEG 表:", nrow(deg), "行, ", length(unique(deg$cell_type)), "个细胞类型\n")
deg$p_val[deg$p_val < 1e-300] <- 1e-300          # 防 Inf
deg <- deg %>% mutate(slp = sign(avg_log2FC) * -log10(p_val))

meta <- deg %>%
  group_by(gene) %>%
  summarise(meta_score = round(sum(slp), 2),
            n_types    = n(),
            n_up       = sum(avg_log2FC > 0 & p_val_adj < 0.05),
            n_down     = sum(avg_log2FC < 0 & p_val_adj < 0.05),
            mean_l2fc  = round(mean(avg_log2FC), 3),
            .groups = "drop") %>%
  mutate(concordance = pmax(n_up, n_down),
         direction   = ifelse(n_up >= n_down, "up_in_infected", "down_in_infected")) %>%
  arrange(desc(meta_score))
write.csv(meta, file.path(RES, "step17_meta_gene_table.csv"), row.names = FALSE)
cat("meta 基因数:", nrow(meta), "\n")
cat("一致上调 (>=3 类型 FDR<0.05):", sum(meta$n_up >= 3),
    " | 一致下调:", sum(meta$n_down >= 3), "\n")

# ---- fig17_0: 一致性总览 (n_up vs n_down 每基因) ----
lab_genes <- bind_rows(
  meta %>% arrange(desc(n_up)) %>% slice_head(n = 8),
  meta %>% arrange(desc(n_down)) %>% slice_head(n = 8)) %>%
  distinct(gene)
p0 <- ggplot(meta, aes(x = n_up, y = n_down)) +
  geom_point(size = 1.2, alpha = 0.4, color = "grey60") +
  geom_point(data = meta %>% filter(gene %in% lab_genes$gene),
             aes(color = direction), size = 2.5) +
  {if (requireNamespace("ggrepel", quietly = TRUE))
     ggrepel::geom_text_repel(data = meta %>% filter(gene %in% lab_genes$gene),
                              aes(label = gene, color = direction), size = 3,
                              max.overlaps = 30)
   else
     geom_text(data = meta %>% filter(gene %in% lab_genes$gene),
               aes(label = gene, color = direction), size = 3)} +
  scale_color_manual(values = c(up_in_infected = "#B2182B",
                                down_in_infected = "#2166AC"), guide = "none") +
  labs(x = "N cell types: up in infected (FDR < 0.05)",
       y = "N cell types: down in infected (FDR < 0.05)",
       title = "Cross-cell-type concordance of infection response",
       subtitle = "Genes in the upper-left / lower-right are cell-type-specific; upper-right are shared") +
  theme_bw()
save_figs(p0, "fig17_0_meta_concordance", 8, 7)

# ================= 2. GSEA (Hallmark + GO-BP) =================
ranks <- setNames(meta$meta_score, meta$gene)
set.seed(42)

run_gsea <- function(pathways, label) {
  fg <- suppressWarnings(
    fgsea(pathways = pathways, stats = ranks,
          minSize = 10, maxSize = 500, nperm = 1000))
  fg <- fg %>% arrange(desc(NES)) %>%
    mutate(pathway = sub("^HALLMARK_", "", pathway)) %>%
    select(-any_of("leadingEdge")) %>%          # list 列不能写 CSV
    as.data.frame()
  write.csv(fg, file.path(RES, paste0("step17_gsea_", label, ".csv")),
            row.names = FALSE)
  fg
}
MSIG_DIR <- file.path(BASE, "db/msigdb")
GMT_H  <- file.path(MSIG_DIR, "h.all.v2023.2.Hs.symbols.gmt")
GMT_BP <- file.path(MSIG_DIR, "c5.go.bp.v2023.2.Hs.symbols.gmt")
stopifnot("缺少 GMT 文件, 见脚本头部注释" = file.exists(GMT_H) && file.exists(GMT_BP))

cat("跑 Hallmark GSEA...\n")
hallmark <- fgsea::gmtPathways(GMT_H)
cat("Hallmark 通路数:", length(hallmark), "\n")
fg_h <- run_gsea(hallmark, "hallmark")

top_plot <- function(fg, title, fname, n = 15) {
  d <- fg %>% filter(!is.na(NES))
  d <- bind_rows(slice_head(d, n = n), slice_tail(d, n = n)) %>%
    mutate(pathway = reorder(pathway, NES))
  p <- ggplot(d, aes(x = pathway, y = NES, fill = NES > 0)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#B2182B", "FALSE" = "#2166AC"),
                      guide = "none") +
    labs(x = "", y = "NES (cross-cell-type meta ranked list)",
         title = title) +
    theme_bw() + theme(axis.text.y = element_text(size = 8))
  save_figs(p, fname, 8.5, 7.5)
}
top_plot(fg_h, "Hallmark pathways of the conserved infection signature",
         "fig17_1_meta_gsea_hallmark")
cat("\nHallmark top 正/负:\n")
print(head(fg_h[, c("pathway","NES","padj")], 10))

cat("跑 GO-BP GSEA...\n")
gobp <- fgsea::gmtPathways(GMT_BP)
cat("GO-BP 通路数:", length(gobp), "\n")
fg_g <- run_gsea(gobp, "gobp")
top_plot(fg_g, "GO Biological Process of the conserved infection signature",
         "fig17_2_meta_gsea_gobp", n = 20)

# ================= 3. STRING PPI hub =================
STRING_DIR <- file.path(BASE, "db/STRING")
LINKS <- file.path(STRING_DIR, "9606.protein.links.v11.5.txt.gz")
INFO  <- file.path(STRING_DIR, "9606.protein.info.v11.5.txt.gz")

if (file.exists(LINKS) && file.exists(INFO)) {
  ## 3.1 选基因: meta 前150 + 所有一致上调基因, 并入 ISG
  ## 候选聚焦到"保守感染应答模块": meta top150 + ISG 核心 (~170个基因)。
  ## 不放大候选集 -- degree hub 天然偏向高表达管家基因(RPS/RPL/HSP90),
  ## 模块内网络才能让 STAT1/IRF9 等真正的 IFN 枢纽显现。
  cand <- unique(c(meta %>% slice_head(n = 150) %>% pull(gene),
                   ISG[ISG %in% meta$gene]))
  cat("入网候选基因(模块):", length(cand), "\n")

  ## protein.info 首行为 "#string_protein_id ..." (带#), 必须 skip=1 并显式列名
  info <- data.table::fread(cmd = paste("zcat", shQuote(INFO)), skip = 1,
                            col.names = c("string_protein_id", "preferred_name",
                                          "protein_size", "annotation"))
  info <- as.data.frame(info, stringsAsFactors = FALSE)
  ids  <- info$string_protein_id[info$preferred_name %in% cand]
  cat("候选基因映射到 STRING ID:", length(ids), "/", length(cand), "\n")
  name_map <- setNames(info$preferred_name, info$string_protein_id)

  cat("读取 STRING links (combined_score >= 700)...\n")
  lk <- data.table::fread(cmd = paste("zcat", shQuote(LINKS)))
  lk <- as.data.frame(lk)
  lk <- lk[lk$combined_score >= 700, ]
  sub_e <- lk[lk$protein1 %in% ids & lk$protein2 %in% ids, ]
  rm(lk); gc()
  cat("子图边数:", nrow(sub_e), "\n")

  if (nrow(sub_e) >= 20) {
    g <- graph_from_data_frame(sub_e[, c("protein1","protein2")],
                               directed = FALSE)
    V(g)$gene <- name_map[names(V(g))]
    V(g)$isg  <- V(g)$gene %in% ISG
    cent <- data.frame(
      gene = V(g)$gene,
      degree      = degree(g),
      betweenness = round(betweenness(g, normalized = TRUE), 4),
      is_ISG      = V(g)$isg) %>%
      arrange(desc(degree))
    write.csv(cent, file.path(RES, "step17_hub_genes.csv"), row.names = FALSE)
    cat("\nTop hub 基因:\n"); print(head(cent, 15))

    ## 3.2 画图: hub top20 的 1阶 ego 子网络
    hub_top <- head(cent$gene, 15)
    ## make_ego_graph 返回 list; 取多个 ego 图的节点并集
    nodes_use <- unique(unlist(lapply(
      make_ego_graph(g, order = 1, nodes = V(g)[V(g)$gene %in% hub_top]),
      function(x) V(x)$name)))
    sub_g <- induced_subgraph(g, nodes_use)
    ## 只保留最大连通分量: 砍掉外围松散尾巴
    comp <- components(sub_g)
    main_comp <- names(which(comp$membership == which.max(comp$csize)))
    sub_g <- induced_subgraph(sub_g, main_comp)
    cat("主连通分量:", length(main_comp), "节点 /", ecount(sub_g), "边\n")

    ## ---- 社区检测 (Louvain): 功能层自动分色 ----
    cl <- cluster_louvain(sub_g)
    comm_df <- data.frame(name = names(membership(cl)),
                          comm = as.integer(membership(cl)))
    comm_gene_list <- split(V(sub_g)$gene, membership(cl))
    name_comm <- function(genes) {
      if (any(c("STAT1", "IRF7", "IFI35") %in% genes)) return("Transcriptional hub")
      if (any(c("CXCL10", "CCL5") %in% genes))        return("Chemokine output")
      "Antiviral effectors"
    }
    raw_names <- sapply(comm_gene_list, name_comm)
    comm_names <- raw_names   ## 允许不同社区共享层名(同色), 不强行去重
    comm_df$layer <- comm_names[comm_df$comm]
    cat("检测到", length(comm_names), "个社区(",
        length(unique(comm_names)), "个功能层):",
        paste(unique(comm_names), collapse = " | "), "\n")

    ## ---- 结构化布局: 中心 STAT1/IRF7 + 各社区独立团块环绕 ----
    key_ids <- V(sub_g)$name[V(sub_g)$gene %in% c("STAT1", "IRF7")]
    center_genes <- V(sub_g)$gene[V(sub_g)$name %in% key_ids]

    ## 逐社区: 内部 FR 布局(只看社区内边 -> 自然紧凑),
    ## 缩放到半径 rc 的圆盘, 圆心按角度均布在中心周围
    n_comm <- length(comm_names)
    rc  <- 2.6   # 社区团块半径: 模块内宽松, 给基因标签留空间
    gap <- 0.4   # 相邻团块边缘之间的留白
    R   <- (2 * rc + gap) / (2 * sin(pi / n_comm))   # 自适应: 块间紧凑但不重叠
    nd_parts <- list()
    for (i in seq_len(n_comm)) {
        cid <- as.integer(names(comm_names))[i]
        nodes_ci <- comm_df$name[comm_df$comm == cid &
                                 !(comm_df$name %in% key_ids)]
        th <- pi / 2 + (i - 1) * 2 * pi / n_comm   # 90° 起, 逆时针均分
        cx <- R * cos(th); cy <- R * sin(th)
        if (length(nodes_ci) >= 2) {
            sub_ci <- induced_subgraph(sub_g, nodes_ci)
            lay_ci <- layout_with_fr(sub_ci)
            m <- max(abs(lay_ci))
            if (m > 0) lay_ci <- lay_ci / m * rc
            nd_parts[[i]] <- data.frame(
                name  = nodes_ci,
                gene  = V(sub_ci)$gene,
                layer = unname(comm_names[as.character(cid)]),
                x = lay_ci[, 1] + cx, y = lay_ci[, 2] + cy)
        } else if (length(nodes_ci) == 1) {
            nd_parts[[i]] <- data.frame(
                name  = nodes_ci,
                gene  = V(sub_g)$gene[V(sub_g)$name == nodes_ci],
                layer = unname(comm_names[as.character(cid)]),
                x = cx, y = cy)
        }
    }
    ## 中心: STAT1 (0,0), IRF7 旁边
    kx <- c(0, 1.1)[seq_along(key_ids)]
    ky <- c(0, 0.7)[seq_along(key_ids)]
    nd_key <- data.frame(name = key_ids, gene = center_genes,
                         layer = "Key hubs", x = kx, y = ky)
    nd <- bind_rows(nd_parts, nd_key)
    nd$degree <- degree(sub_g)[nd$name]
    nd$is_key <- nd$layer == "Key hubs"

    ed <- as.data.frame(as_edgelist(sub_g)); names(ed) <- c("s", "t")
    pos_map <- nd %>% select(name, x, y)
    ed <- ed %>% left_join(pos_map, by = c("s" = "name")) %>%
      left_join(pos_map, by = c("t" = "name"), suffix = c("", ".e"))

    ## 颜色: 已知层固定色, 意外社区自动取色, 保证不报错
    u_layers <- unique(nd$layer)
    base_cols <- c("#B2182B", "#2166AC", "#1B9E77", "#E6AB02",
                   "#7570B3", "#66A61E", "#A6761D", "#666666")
    LAYER_COLS <- setNames(base_cols[seq_along(u_layers)], u_layers)
    known <- c("Key hubs" = "#E6AB02", "Transcriptional hub" = "#B2182B",
               "Antiviral effectors" = "#2166AC", "Chemokine output" = "#1B9E77")
    hit <- intersect(names(known), u_layers)
    LAYER_COLS[hit] <- known[hit]

    p3 <- ggplot() +
      geom_segment(data = ed, aes(x = x, y = y, xend = x.e, yend = y.e),
                   color = "grey88", linewidth = 0.35) +
      geom_point(data = nd,
                 aes(x = x, y = y, size = degree, fill = layer, shape = is_key),
                 alpha = 0.92, color = "white",
                 stroke = as.numeric(nd$is_key) * 0.9 + 0.3) +
      ggrepel::geom_text_repel(
        data = nd, aes(x = x, y = y, label = gene),
        size = 2.7, fontface = "italic", seed = 42,
        box.padding = 0.35, point.padding = 0.25,
        min.segment.length = 0, max.overlaps = Inf,
        segment.linewidth = 0.25, segment.color = "grey75") +
      scale_fill_manual(values = LAYER_COLS, name = "Functional layer") +
      scale_shape_manual(values = c(`TRUE` = 23, `FALSE` = 21), guide = "none") +
      scale_size_continuous(range = c(2, 8), name = "degree") +
      labs(title = "PPI hub network of the conserved infection signature",
           subtitle = paste0("Largest connected component; node color = functional layer",
                             " (Louvain communities); diamond = STAT1/IRF7, centered")) +
      theme_void() +
      theme(legend.position = "right",
            plot.title = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5, size = 9))
    save_figs(p3, "fig17_3_STRING_hub_network", 8.5, 8)
    cat("\n完成: fig17_3 hub 网络\n")
  } else {
    cat("警告: STRING 子图边数不足 (<20), 跳过网络图; 已输出 hub 表\n")
  }
} else {
  cat("跳过 STRING hub: 未找到", LINKS, "\n")
  cat("一次性下载:\n")
  cat("  mkdir -p", STRING_DIR, "&& cd", STRING_DIR, "\n")
  cat("  wget https://stringdb-static.org/download/protein.links.v11.5/9606.protein.links.v11.5.txt.gz\n")
  cat("  wget https://stringdb-static.org/download/protein.info.v11.5/9606.protein.info.v11.5.txt.gz\n")
}


# ================= 4. fig17_4: 保守签名热图 (基因按功能模块分组) =================
## 模块注释 (互斥人工标注, 未命中归 Other)
GENE_MODULES <- list(
  `Epithelial barrier & defense` = c("SERPINB4","SERPINB3","SERPINB13","LGALS7",
    "TMPRSS4","UPK3BL1","SPRR1B","SPINK5","DEFB1","DEFB4A","CCL27","KLK8","KLK10",
    "KLK13","SLPI","LY6D","MIR205HG","S100A7A","PI3","PDZK1IP1"),
  `Acute-phase & complement` = c("SAA1","SAA2","SAA4","CFB","C3","C1R","C1S",
    "CFD","C2","C4A","C4B","SERPING1","LCN2","LTF","TCN1","CHI3L1","CHI3L2"),
  `Interferon & ISG` = c("BST2","ISG15","IFITM1","IFITM2","IFITM3","IFI6","IFI27",
    "IFI44","IFI44L","XAF1","IRF7","IRF9","STAT1","MX1","MX2","OAS1","OAS2","OAS3",
    "OASL","RSAD2","ISG20","IFIT1","IFIT2","IFIT3","IFIH1","DDX58","GBP1","GBP2",
    "GBP4","LGALS3BP","LY6E","UBE2L6","IFI35","IFI16","APOL1","APOL3","CXCL9",
    "CXCL10","CXCL11","SAMD9","SAMD9L","DDX60","DDX60L","HERC5","HERC6","MOV10",
    "CMPK2","PARP9","PARP14","DTX3L","RTP4","PLSCR1","TRIM25","IFIT5","EPSTI1",
    "NMI","SP110","SP140","SP140L","TRIM22","TRIM5","IFNGR1","IFNGR2","IFNAR2",
    "IL12RB2","IL27RA","IRF2","IRF3"),
  `Cytotoxicity` = c("GNLY","NKG7","GZMB","GZMH","GZMK","GZMA","PRF1","TNFSF10",
    "FASLG","CCL5","XCL1","XCL2"),
  `Suppressed in infected` = c("KRT17","KRT6A","KRT6B","KRT16","KRT1","KRT10",
    "KRT2","S100A2","S100A8","S100A9","KRT5","KRT14","KRT15","IVL","LOR","FLG",
    "FLG2","DSG3","DSC1","DSG1","DSP","KRTDAP","AQP3","KRT4","KRT13","KRT19",
    "CLDN4","OCLN","CDH1","PERP","GJB2","GJB6","TACSTD2","FXYD3","KRTCAP2"),
  `Metabolism & proteostasis` = c("SLC35F1","TYMP","ETHE1","POLR2J3","HK2",
    "SLC2A1","SLC2A3","PGK1","LDHA","LDHB","PKM","ENO1","GAPDH","ALDOA","TKT",
    "GPI","TPI1","PFKP","ACSL1","ACSL4","FASN","SCD","ELOVL5","ELOVL6","ACLY",
    "ACADVL","ACAD9","HADHA","HADHB","CPT1A","CPT2","ACAA2","ECHS1","ECH1",
    "ACOX1","ACOX3","HMGCS1","HMGCR","SQLE","FDFT1","FDPS","SC5D","DHCR7",
    "DHCR24","CYP51A1","TM7SF2","NSDHL","MVK","PMVK","MVD","GGPS1","MCT1",
    "SLC16A1","SLC16A3","CA2","CA9","CA12","BNIP3","BNIP3L","NDUFA4L2","P4HA1",
    "P4HA2","P4HA3","EGLN1","EGLN2","EGLN3","HILPDA","DDIT4","WARS1","ODC1",
    "AMD1","SMS","SRM","PSAT1","PHGDH","SHMT2","MTHFD2","MTHFD1L","ATIC",
    "IMPDH1","IMPDH2","CAD","CTPS1","UCK2","NME1","NME2","DTYMK","TK1","TYMS",
    "RRM1","RRM2","RRM2B","POLA1","POLA2","POLD1","PRIM1","PRIM2","PCNA","MCM2",
    "MCM3","MCM4","MCM5","MCM6","MCM7","CDC6","CDC45","RPA1","RPA2","RPA3"),
  `Proteolysis & tissue repair` = c("CTSC","CTSB","CTSD","CTSS","CTSL","CTSZ",
    "TIMP1","TIMP2","MMP7","MMP9","MMP12","MMP14","MMP19","S100A6","S100A10",
    "S100A11","S100A13","S100A16","ANXA1","ANXA2","ANXA3","ANXA4","ANXA5",
    "ANXA6","ANXA8","ANXA11","LGALS1","LGALS3","LGALS9","CD9","CD81","CD63",
    "CD47","CD44","ITGA3","ITGA5","ITGA6","ITGAV","ITGB1","ITGB4","TGM2",
    "FBN2","FN1","COL1A1","COL1A2","COL3A1","DCN","LUM","FMOD","THBS1","SPARC"),
  `Cytoskeleton & migration` = c("ARPC1B","ARPC1A","ARPC2","ARPC3","ARPC4",
    "ARPC5","ACTR3","ACTR2","CFL1","CFL2","PFN1","TMSB4X","TMSB10","CAP1","CAPG",
    "CORO1A","CORO1B","CORO1C","FLNA","FLNB","MYL6","MYL12A","MYL12B","TAGLN2",
    "TPM4","GSN","GSN","PLS3","VIL1","VIM","S100A4","S100A14","MARCKS",
    "MARCKSL1","CLIC1","CLIC4")
)
mod_of <- setNames(rep(names(GENE_MODULES), lengths(GENE_MODULES)),
                   unlist(GENE_MODULES))

## 基因集: meta top30 (剔除病毒基因) + 被抑制模块的角化基因补充
top30_genes <- meta %>% filter(!grepl("^MPXV", gene)) %>%
  slice_head(n = 30) %>% pull(gene)
supp_extra <- c("KRT17","KRT6B","S100A2","S100A8")  ## mean log2FC<0, 感染抑制分化
plot_genes <- unique(c(top30_genes, supp_extra))

MOD_LEVELS <- c("Epithelial barrier & defense", "Acute-phase & complement",
                "Interferon & ISG", "Cytotoxicity", "Suppressed in infected",
                "Metabolism & proteostasis", "Proteolysis & tissue repair",
                "Cytoskeleton & migration", "Other")

## 行序: 模块内按 meta_score 降序
gene_ord <- meta %>% filter(gene %in% plot_genes) %>%
  arrange(desc(meta_score)) %>% pull(gene)

CT_GROUPS <- list(
  `KC & appendage` = c("KC_Basal_KRT15","KC_Basal_KRT17","KC_Basal_Activated",
                       "KC_Spinous","KC_Spinous_Activated","KC_Granular",
                       "KC_Cycling","KC_Activated_Inflamed","KC_Inflammatory",
                       "Epithelial_Stem_KRT15","Appendage_Cycling",
                       "SweatDuct","SweatGland","SweatGland_KIT"),
  Stromal = c("Fibroblast","Endothelium","Pericyte_SMC","Melanocyte"),
  Immune = c("B_cells","CD4_T_naive_TCM","CD8_T_effector","Cytotoxic_gdT_NK",
             "gdT_TRDC","gdT_TRGC2","T_cycling_CTL","T_effector",
             "Treg_effector","Treg_resting","NK_cells",
             "cDC2_LC_mix","Langerhans","MigDC","pDC","Monocytes",
             "Mac_inflammatory","Mac_M2","Neutrophils","Mast_cells")
)
ct_group <- setNames(rep(names(CT_GROUPS), lengths(CT_GROUPS)),
                     unlist(CT_GROUPS))

hm_data <- deg %>%
  filter(gene %in% plot_genes) %>%
  select(gene, cell_type, avg_log2FC) %>%
  mutate(gene_group = ifelse(gene %in% names(mod_of), mod_of[gene], "Other"),
         gene_group = factor(gene_group, levels = MOD_LEVELS),
         group      = ct_group[cell_type],
         cell_type  = factor(cell_type, levels = unlist(CT_GROUPS)),
         gene       = factor(gene, levels = rev(gene_ord)))

p4 <- ggplot(hm_data, aes(x = cell_type, y = gene, fill = avg_log2FC)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       name = "Avg log2FC\n(infected vs\nbystander)") +
  facet_grid(gene_group ~ group, scales = "free", space = "free", switch = "y") +
  labs(x = "", y = "",
       title = "Conserved infection signature across cell types",
       caption = paste0("Genes grouped by functional module (ordered by meta score within module); ",
                        "columns grouped by lineage. Top-30 meta genes plus suppressed keratinocyte ",
                        "differentiation genes (KRT17, KRT6B, S100A2, S100A8).")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7),
        axis.text.y = element_text(size = 8),
        strip.text.x = element_text(size = 9.5, face = "bold"),
        strip.text.y = element_text(size = 8.5, face = "bold", angle = 0),
        strip.text.y.left = element_text(angle = 0),
        panel.spacing = unit(0.5, "lines"),
        plot.title = element_text(size = 11.5, face = "bold"),
        plot.caption = element_text(size = 7.5))
save_figs(p4, "fig17_4_conserved_signature_heatmap", 10.5, 8.5)

## ---- fig17_4b: 行 z-score 版 (每基因跨细胞类型标准化, 展示类型特异模式) ----
hm_z <- hm_data %>%
  group_by(gene) %>%
  mutate(z = as.numeric(scale(avg_log2FC))) %>%
  ungroup()
p4b <- ggplot(hm_z, aes(x = cell_type, y = gene, fill = z)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       limits = c(-2.5, 2.5), oob = scales::squish,
                       name = "Row z-score\nof avg_log2FC") +
  facet_grid(gene_group ~ group, scales = "free", space = "free", switch = "y") +
  labs(x = "", y = "",
       title = "Cell-type-specific patterns of the conserved infection signature",
       caption = paste0("Row-wise z-score of per-cell-type avg_log2FC: color shows each gene's ",
                        "relative enrichment across cell types (absolute magnitude not comparable ",
                        "across genes). See fig17_4 for absolute log2FC.")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7),
        axis.text.y = element_text(size = 8),
        strip.text.x = element_text(size = 9.5, face = "bold"),
        strip.text.y.left = element_text(angle = 0, size = 8.5, face = "bold"),
        panel.spacing = unit(0.5, "lines"),
        plot.title = element_text(size = 11.5, face = "bold"),
        plot.caption = element_text(size = 7.5))
save_figs(p4b, "fig17_4b_conserved_signature_heatmap_zscore", 10.5, 8.5)
write.csv(hm_z %>% select(gene, gene_group, cell_type, group, avg_log2FC, z),
          file.path(RES, "step17_conserved_signature_zscore_table.csv"),
          row.names = FALSE)
cat("完成: fig17_4b 行 z-score 版\n")
cat("完成: fig17_4 保守签名热图\n")

# ================= 5. fig17_5: 病毒载量 x 保守签名 (细胞级剂量效应) =================
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(file.path(RES, "step9_object_with_ISG.rds"))
sig_genes <- meta %>%
  filter(direction == "up_in_infected", concordance >= 3) %>%
  slice_head(n = 50) %>%
  pull(gene)
sig_genes <- intersect(sig_genes, rownames(obj))
cat("保守签名基因 (n>=3类型一致上调, top50):", length(sig_genes), "个入对象\n")

obj <- AddModuleScore(obj, features = list(sig_genes),
                      name = "conserved_sig", assay = "RNA")
md <- obj@meta.data %>%
  filter(infected_final, k >= 2, !is.na(conserved_sig1))
overall_rho <- round(cor(md$k, md$conserved_sig1, method = "spearman"), 3)

rho_df <- md %>%
  group_by(cell_type_fine) %>%
  summarise(rho = round(cor(k, conserved_sig1, method = "spearman"), 2),
            n = n(), .groups = "drop") %>%
  filter(n >= 30) %>%
  arrange(desc(rho))
write.csv(rho_df,
          file.path(RES, "step17_viralload_signature_correlation.csv"),
          row.names = FALSE)
cat("整体 Spearman rho (k x 保守签名):", overall_rho,
    " | 满足n>=30的类型数:", nrow(rho_df), "\n")

p5 <- ggplot(md %>% filter(cell_type_fine %in% rho_df$cell_type_fine),
             aes(x = k, y = conserved_sig1)) +
  geom_point(size = 0.3, alpha = 0.25, color = "grey60") +
  geom_smooth(method = "loess", color = "#D95F02", se = TRUE, linewidth = 0.8) +
  facet_wrap(~ cell_type_fine, ncol = 5, scales = "free_y") +
  geom_text(data = rho_df, aes(x = Inf, y = Inf, label = paste0("rho=", rho)),
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.8, size = 3) +
  scale_x_log10() +
  labs(x = "Viral UMIs per cell (log10)",
       y = "Conserved infection signature score",
       title = "Viral load - conserved signature dose response",
       subtitle = paste0("Infected cells (k >= 2); overall Spearman rho = ",
                         overall_rho)) +
  theme_bw() + theme(axis.text = element_text(size = 7))
save_figs(p5, "fig17_5_viralload_signature_dose", 13, 12)
cat("完成: fig17_5 病毒载量-签名剂量效应\n")

cat("\n完成: fig17_0~5 + step17_*.csv\n")
