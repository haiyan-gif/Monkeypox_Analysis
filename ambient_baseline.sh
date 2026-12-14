#!/bin/bash
SAMPLES="NC_1 NC_2 NC_3 MPXV_1 MPXV_2 MPXV_3 MPXV_4 MPXV_5 MPXV_6"
OUT=/home/luhf/mpxv/results/ambient_baseline.csv
echo "sample,empty_barcodes,empty_total_UMI,empty_viral_UMI,ambient_fraction,empty_U1,empty_U2,empty_Ugt2" > $OUT

for s in $SAMPLES; do
  echo "=== 处理 $s ==="
  python3 - "$s" "/home/luhf/mpxv/${s}_count/outs/raw_feature_bc_matrix/matrix.mtx.gz" "$OUT" << 'PYEOF'
import gzip, sys

sample, mtx, out = sys.argv[1], sys.argv[2], sys.argv[3]
VIRUS_ROW = 38607      # MPXV_genome
EMPTY_MAX = 100        # 总UMI<100 视为空液滴

# 第一遍：每个条形码的总UMI
colsum = {}
first = True
with gzip.open(mtx, 'rt') as f:
    for line in f:
        if line.startswith('%'): continue
        if first: first = False; continue
        g, c, v = line.split()
        c, v = int(c), int(v)
        colsum[c] = colsum.get(c, 0) + v

# 第二遍：空液滴统计
n_empty = et = ev = u1 = u2 = ug = 0
seen = set()
first = True
with gzip.open(mtx, 'rt') as f:
    for line in f:
        if line.startswith('%'): continue
        if first: first = False; continue
        g, c, v = map(int, line.split())
        if colsum.get(c, 0) < EMPTY_MAX:
            et += v
            if c not in seen:
                seen.add(c); n_empty += 1
            if g == VIRUS_ROW:
                ev += v
                if v == 1: u1 += 1
                elif v == 2: u2 += 1
                else: ug += 1

frac = ev/et if et else 0
with open(out, 'a') as o:
    o.write(f"{sample},{n_empty},{et},{ev},{frac:.3e},{u1},{u2},{ug}\n")
print(f"{sample}: 空液滴{n_empty:,} | 空液滴病毒UMI={ev} | 背景率={frac:.2e} | 空液滴U1/U2/U>2={u1}/{u2}/{ug}")
PYEOF
done
echo "=== 全部完成: $OUT ==="
