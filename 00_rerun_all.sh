#!/bin/bash
# ============================================================
# 00_rerun_all.sh FINAL —— Linux 只负责: 预处理 + SCENIC + step14a
# CellChat 链 / SCENIC 可视化 / 其余分析全部在 Windows (见 run_windows_*.ps1)
# 用法:
#   bash 00_rerun_all.sh step4      # step4 全流程 (过夜 3-6h)
#   bash 00_rerun_all.sh annotate   # step5链→step7(pDC剔除)→QC→8→9→10a导出→m1m2 (5-8h)
#   bash 00_rerun_all.sh scenic     # step11a 导出 + step11_run.sh (过夜 3-6h)
#   bash 00_rerun_all.sh day2       # 仅 step14a (BAM病毒基因计数, 20-40min)
# 之后打包传 Windows, 按 WINDOWS_transfer_and_run.md 执行三个 ps1。
# 日志: results/logs_rerun/stepXX.log
# ============================================================
set -e
BASE=/home/luhf/mpxv
SCR=$BASE/scripts
RES=$BASE/results
LOG=$RES/logs_rerun
mkdir -p $LOG
R=/home/luhf/r_env/bin/Rscript
PY=/home/luhf/pyscenic/bin/python
MODE=$1

run() {
  local name=$1; shift
  echo "[$(date '+%F %T')] >>> $name 开始"
  "$@" 2>&1 | tee $LOG/${name}.log
  echo "[$(date '+%F %T')] >>> $name 完成, 日志: $LOG/${name}.log"
}

case "$MODE" in
step4)
  run step4 $R $SCR/step4_final_pipeline.R
  echo "step4 完成。核对日志 [QC] 过滤行与 最终感染统计。"
  ;;
annotate)
  run step5        $R $SCR/step5_annotation_v2.R
  run step5b       $R $SCR/step5b_write_labels.R
  run step6a       $R $SCR/step6a_t_subcluster.R
  run step6b       $R $SCR/step6b_myeloid_subcluster.R
  run step7        $R $SCR/step7_writeback_fine.R
  run step5c       $R $SCR/step5c_qc_violin.R
  run step8        $R $SCR/step8_main_analysis.R
  run step9        $R $SCR/step9_infected_vs_bystander.R
  run step10a      $R $SCR/step10a_export.R
  run step10c_m1m2 $R $SCR/step10c_m1m2.R
  echo "annotate 完成。接着跑 scenic; step10 建网移交 Windows。"
  ;;
scenic)
  run step11a     $R $SCR/step11a_export.R
  run step11_run  bash $SCR/step11_run.sh
  echo "scenic 完成 (11e 可视化在 Windows day2 脚本中)。"
  ;;
day2)
  run step14a $PY $SCR/step14a_viral_gene_count.py
  echo "step14a 完成。Linux 全部任务结束, 打包传 Windows。"
  ;;
*)
  echo "用法: bash 00_rerun_all.sh {step4|annotate|scenic|day2}"
  exit 1
  ;;
esac
