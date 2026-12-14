#!/bin/bash
# step11_recover.sh: 从 cisTarget 断点恢复 pySCENIC 流水线
set -e
PYS=/home/luhf/pyscenic/bin/pyscenic
PY=/home/luhf/pyscenic/bin/python
DB=/home/luhf/mpxv/pyscenic/db
WD=/home/luhf/mpxv/pyscenic

echo "=== 2. cisTarget (8 workers) ==="
$PYS ctx $WD/adjacencies.tsv \
  $DB/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather \
  $DB/hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather \
  --annotations $DB/motifs-v9-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname $WD/expr.loom \
  --num_workers 8 --mask_dropouts \
  -o $WD/regulons.csv

echo "=== 3. AUCell ==="
$PYS aucell $WD/expr.loom $WD/regulons.csv \
  --num_workers 8 -o $WD/auc_mtx.loom

echo "=== 4. csv 转换 ==="
$PY << 'PYEOF'
import loompy, pandas as pd
with loompy.connect("/home/luhf/mpxv/pyscenic/auc_mtx.loom") as ds:
    auc = pd.DataFrame(ds[:, :], index=ds.ra["Gene"], columns=ds.ca["CellID"])
auc.to_csv("/home/luhf/mpxv/pyscenic/auc_mtx.csv")
print("auc csv:", auc.shape)
PYEOF

echo "=== 恢复完成 ==="
