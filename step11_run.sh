#!/bin/bash
# ============================================================
# step11b-d: pySCENIC 三步流水线 (screen 挂后台, 全程约 3-6 小时)
# 用法: screen -S scenic 后 bash step11_run.sh
# ============================================================
set -e
PYS=/home/luhf/pyscenic/bin/pyscenic
PY=/home/luhf/pyscenic/bin/python
DB=/home/luhf/mpxv/pyscenic/db
WD=/home/luhf/mpxv/pyscenic
cd $WD

echo "=== 0. CSV -> Loom ==="
$PY << 'EOF'
import loompy, pandas as pd, numpy as np
expr = pd.read_csv("/home/luhf/mpxv/pyscenic/expr_for_grn.csv", index_col=0)
print("matrix:", expr.shape)
loompy.create("/home/luhf/mpxv/pyscenic/expr.loom",
              expr.values.astype(np.float32),
              {"Gene": expr.index.values},
              {"CellID": expr.columns.values})
print("loom created")
EOF

echo "=== 1. GRNBoost2 共表达网络 (1-3小时) ==="
$PYS grn $WD/expr.loom $DB/allTFs_hg38.txt \
  --method grnboost2 --num_workers 32 \
  -o $WD/adjacencies.tsv
echo "GRN done: $(wc -l < $WD/adjacencies.tsv) edges"

echo "=== 2. cisTarget 调控子富集 (约1小时) ==="
$PYS ctx $WD/adjacencies.tsv \
  $DB/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather \
  $DB/hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather \
  --annotations $DB/motifs-v9-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname $WD/expr.loom \
  --num_workers 32 --mask_dropouts \
  -o $WD/regulons.csv
echo "ctx done"

echo "=== 3. AUCell 活性打分 (约1小时) ==="
$PYS aucell $WD/expr.loom $WD/regulons.csv \
  --num_workers 32 -o $WD/auc_mtx.loom

echo "=== 4. loom -> csv (供 R 分析) ==="
$PY << 'EOF'
import loompy, pandas as pd
with loompy.connect("/home/luhf/mpxv/pyscenic/auc_mtx.loom") as ds:
    auc = pd.DataFrame(ds[:, :], index=ds.ra["Gene"], columns=ds.ca["CellID"])
auc.to_csv("/home/luhf/mpxv/pyscenic/auc_mtx.csv")
print("auc csv:", auc.shape)
EOF

echo "=== 全部完成 ==="
