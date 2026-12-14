# Windows 端传输与运行指南 (双机版, CellChat 在 Windows 跑)

## 0. 分工总览 (★ 与初版不同: CellChat 因 Linux Matrix 冲突, 全程在 Windows)
- Linux (t630ip79): step4 → annotate(5,5b,6a,6b,7,5c,8,9,10a导出,m1m2) → scenic 链 → day2(step14a)
- Windows 纯 CellChat 环境 (旧 Matrix, 同 step22b): step10b 建网 → finish5 → polish
  → 10c → 10d → (day2 之后) 13 → 22b_network_enhanced
- Windows 主 R 环境 (Seurat v5): 11e → 12 → 14b → 14c → 15系列 → 16系列
  → 17 → 18 → 19 → 19b → 20 → 22a

## 1. Linux 端打包 (annotate+scenic+step14a 全部跑完后)
```bash
cd /home/luhf/mpxv
TS=$(date +%Y%m%d)
tar czf mpxv_for_windows_$TS.tar.gz \
    results/ scripts/ \
    pyscenic/auc_mtx.csv pyscenic/regulons.csv pyscenic/meta_for_grn.csv \
    pyscenic/hallmark.gmt pyscenic/db/MPXV.gff pyscenic/viral_genes/ db/
```
拉到 Windows 解压到例如 E:\mpxv_results_v2\ (含 results, scripts, pyscenic, db)

## 2. Windows 路径替换 (关键, 只做一次)
脚本里硬编码 /home/luhf/mpxv, 需全部替换为本地路径。
PowerShell (路径按实际改):

powershell -Command "Get-ChildItem 'E:\mpxv_results_v2\scripts\*.R' | ForEach-Object { (Get-Content $_.FullName -Raw) -replace '/home/luhf/mpxv','E:/mpxv_results_v2' | Set-Content $_.FullName -NoNewline }"

然后手工改两个 BASE:
- step10b_network.R 顶部 BASE (脚本内已是 E:/mpxv_results_v2, 核对即可)
- step22b_network_enhanced.R / step22b_windows.R 的 BASE
- step22b_network.R 如用, 其 BASE 与 .libPaths 指向你 Windows 的旧库

## 3. Windows 运行顺序 (三个脚本, 严格按序)
# ① CellChat 建网 + 收尾 (纯 CellChat 环境; 先核对 $RCELLCHAT 路径)
powershell -ExecutionPolicy Bypass -File run_windows_cellchat.ps1 core
#   (step10b -> finish5 -> polish -> 10c -> 10d, 约 2-4h)

# ② 主分析 (Seurat 环境; 依赖 ① 产出的 step10_all_LR_pairs.csv)
powershell -ExecutionPolicy Bypass -File run_windows_day2.ps1
#   (11e -> 12 -> 14b -> 14c -> 15 -> 15b -> 15c -> 15d -> 16 -> 16c -> 16d -> 16e
#    -> 17 -> 18 -> 19 -> 19b -> 20 -> 22a, 大半天到过夜)

# ③ 收尾 (纯 CellChat 环境; 依赖 ② 产出的 step22_prep.rds)
powershell -ExecutionPolicy Bypass -File run_windows_cellchat.ps1 tail
#   (13 -> 22b_network_enhanced, 约 1-3h+)

每步日志: results\logs_rerun\stepXX_win.log; 出错即停, 修正后重跑该步。

## 4. 环境前提
- 纯 CellChat 环境: 旧版 Matrix 1.5.4 + CellChat + dplyr/ggplot2/tidyr/igraph
  (该机此前跑过 step22b, 沿用即可; step10b/10c/10d/finish5/13/22b 全部只在
   该环境跑, 均不加载 Seurat)
- 主 R 环境: Seurat v5 + harmony + fgsea/msigdbr(12) + slingshot(15) +
  monocle3(20) + igraph/ggrepel + pheatmap/ggnewscale(14c/16e) + loom 读取不需要
- step16 系列需要 pyscenic/auc_mtx.csv (Linux 端 SCENIC 产物, 已打包)

