#!/bin/bash
# apply_patches.sh v2: 仅备份 (step22b_network_enhanced.R 是 Windows 版, 其 E:/ 路径正确,
# 在 Windows 上运行前把 BASE 改成本次结果目录即可, 如 E:/mpxv_results_v2)
# 用法: bash apply_patches.sh
set -e
SCRIPTS=/home/luhf/mpxv/scripts
BK=/home/luhf/mpxv/scripts_backup_before_pDC_fix
mkdir -p $BK
echo "=== 备份原始脚本 ==="
cp -n $SCRIPTS/*.R $BK/ 2>/dev/null || true
echo "备份完成: $BK"
echo ""
echo "说明: step22b_network_enhanced.R 与 step22b_windows.R 为 Windows 端脚本,"
echo "      不要在 Linux 运行; 在 Windows 上先编辑其 BASE 行指向本地结果目录。"
