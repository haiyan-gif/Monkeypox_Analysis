# MPXV 单细胞分析 · V2 标准QC过滤版 重跑指南

## 本版策略 (与上一版的区别)
- **标准逐细胞 QC 过滤**: step4 建对象后即过滤 `nFeature_RNA >= 200 & percent.mt <= 25`
  - 25% (而非惯例 20%): 保留线粒体丰富的汗腺分泌细胞与终末分化 KC (皮肤生理特征)
  - 过滤发生在病毒判定之前, 下游所有对象只含通过过滤的细胞
- **无事后验证痕迹**: 不保留敏感性分析, QC 故事就是标准预处理叙事
- **pDC 处理**: MT>25% 已滤掉绝大部分 pDC 细胞 (中位 MT 50-67%);
  step7 仍排除 pDC 标签 (剩余零散细胞无法支撑任何率值估计)
- 预期最终入分析细胞数: ~79,000 (以 step4/step7 日志为准, 比 77,892 略多,
  因为 25% 线保住了部分汗腺/KC 细胞)

## 修正文件一览 (覆盖到 ~/mpxv/scripts/)
| 文件 | 改动 |
|---|---|
| step4_final_pipeline.R | ★ 新增标准QC过滤 (percent.mt 计算 + subset) |
| step5c_qc_violin.R | 25% 阈值虚线; 去掉"剔除vs保留对照表" |
| step7_writeback_fine.R | 簇 6/9/19 -> Excluded_lowconf_pDC 剔除 (不变) |
| step8_main_analysis.R | UMAP 标题动态计数 (不变) |
| step10d_cellchat_refined.R | pDC 移除 + 集合保护 (不变) |
| step16_regulon_visualization_v5.R | use_in_analysis 过滤 (不变) |
| step16d/16e, step20 | 移除 pDC (不变) |
| apply_patches.sh | 备份 + 修 step22b_network_enhanced.R 路径 (不变) |

## 重跑步骤

### 0. 上传 + 备份 (重要: step4 会覆盖旧对象!)
```bash
scp rerun_pack.zip luhf@t630ip79:/home/luhf/mpxv/   # 本地执行
# 服务器:
cd /home/luhf/mpxv && unzip -o rerun_pack.zip -d rerun_pack/
bash rerun_pack/apply_patches.sh
cp rerun_pack/step4_final_pipeline.R rerun_pack/step5c_qc_violin.R \
   rerun_pack/step7_writeback_fine.R rerun_pack/step8_main_analysis.R \
   rerun_pack/step10d_cellchat_refined.R rerun_pack/step16*.R \
   rerun_pack/step20_myeloid_trajectory.R rerun_pack/00_rerun_all.sh scripts/
# 备份旧结果 (step4 将覆盖 step4_*.rds / merged_all_9samples.rds / annotated_* 等):
mkdir -p results_backup_v1_clusterQC
cp results/merged_all_9samples.rds results/annotated_*.rds results/final_cell_metadata.csv \
   results/main_*.csv results/step9_*.csv results/step10_*.rds results/step10_*.csv \
   results/final_infection_summary.csv results_backup_v1_clusterQC/ 2>/dev/null || true
# 清除上一版敏感性分析痕迹 (不留在 results 目录):
mkdir -p qc_scratch
mv results/sensitivity_infection_rate_strictQC.csv qc_scratch/ 2>/dev/null || true
```

### 1. 第 1 夜: step4 (3-6h)
```bash
cd /home/luhf/mpxv/scripts
screen -S step4; bash 00_rerun_all.sh step4
```

### 2. 第 2 天: 注释 + 主分析链 (5-8h)
```bash
bash 00_rerun_all.sh annotate   # step5→5b→6a→6b→7→5c→8→9
```

### 3. 第 2 夜: 两个并行过夜任务
```bash
screen -S cellchat; bash 00_rerun_all.sh cellchat   # 终端1
screen -S scenic;   bash 00_rerun_all.sh scenic     # 终端2
```

### 4. 第 3 天 / 之后
```bash
bash 00_rerun_all.sh day2
bash 00_rerun_all.sh day3
```

## 重跑前必做
1. 修病毒基因注释表乱码 (step14c 前): `尾→β` `魏→κB` `螖→Δ5` `伪→pseudo`
   `grep -nP '[一-龥]' scripts/MPXV_gene_annotation.csv` 全表核查
2. 收集版本号:
```bash
/home/luhf/r_env/bin/Rscript -e 'for (p in c("Seurat","SeuratObject","harmony","celda","CellChat","slingshot","monocle3")) cat(p, as.character(packageVersion(p)), "\n")'
grep -i "cell ranger" /home/luhf/mpxv/MPXV_5_count/_log/*.log 2>/dev/null | head -3
```

## 注意
- 不要运行 step22b_windows.R (Windows 残留, E:\ 路径)
- 每步日志: results/logs_rerun/stepXX.log
- 各样本过滤后细胞数看 step4 日志的 [QC] 行
