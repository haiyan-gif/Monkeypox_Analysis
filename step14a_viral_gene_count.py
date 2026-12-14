#!/usr/bin/env python
# ============================================================
# step14a: 从 BAM 按病毒基因计数 (per-sample 总表 + per-cell 表)
# 原理: 提取 NC_063383.1 上的 reads -> 按 GFF 基因区间归属 ->
#       按 (CB, UB) 去重计 UMI -> 输出 sample x gene 矩阵
# 用法: ~/pyscenic/bin/python step14a_viral_gene_count.py（约20-40分钟，9样本串行）
# ============================================================
import pysam, csv, os
from collections import defaultdict

BASE = "/home/luhf/mpxv"
GFF  = BASE + "/pyscenic/db/MPXV.gff"
OUT  = BASE + "/pyscenic/viral_genes"
os.makedirs(OUT, exist_ok=True)

SAMPLES = ["NC_1","NC_2","NC_3","MPXV_1","MPXV_2","MPXV_3","MPXV_4","MPXV_5","MPXV_6"]
STAGE   = {"NC_1":"Normal","NC_2":"Normal","NC_3":"Normal",
           "MPXV_2":"Vesicle","MPXV_5":"Vesicle",
           "MPXV_1":"Pustule","MPXV_6":"Pustule",
           "MPXV_3":"Crust","MPXV_4":"Crust"}

# ---- 1. 解析 GFF -> 基因区间 ----
genes = []   # (start, end, name)
for line in open(GFF):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "gene": continue
    start, end, attr = int(f[3])-1, int(f[4]), f[8]
    name = None
    for kv in attr.split(";"):
        if kv.startswith("Name="):  name = kv[5:]
        elif kv.startswith("gene=") and not name: name = kv[5:]
    if name is None:
        for kv in attr.split(";"):
            if kv.startswith("ID="): name = kv[3:]
    genes.append((start, end, name))
genes.sort()
print(f"病毒基因数: {len(genes)}")

def find_gene(pos):
    hits = [n for (s,e,n) in genes if s <= pos < e]
    return hits   # 可能落在多个基因(重叠区)

# ---- 2. 逐样本计数 ----
sample_gene_umi = {}            # sample -> {gene: umi_count}
sample_cell_gene = {}           # sample -> {cell: {gene: umi_count}}

for sp in SAMPLES:
    bam = f"{BASE}/{sp}_count/outs/possorted_genome_bam.bam"
    print(f"[{sp}] 扫描 {bam} ...", flush=True)
    sam = pysam.AlignmentFile(bam, "rb")
    gene_umis = defaultdict(set)                 # gene -> set((cb,ub))
    cell_gene_umis = defaultdict(lambda: defaultdict(set))
    n = 0
    for read in sam.fetch("NC_063383.1"):
        if read.is_unmapped: continue
        cb = read.get_tag("CB") if read.has_tag("CB") else None
        ub = read.get_tag("UB") if read.has_tag("UB") else f"r{n}"
        if cb is None: continue
        pos = read.reference_start
        if pos is None: continue
        for g in find_gene(pos):
            gene_umis[g].add((cb, ub))
            cell_gene_umis[cb][g].add(ub)
        n += 1
    sam.close()
    sample_gene_umi[sp] = {g: len(u) for g, u in gene_umis.items()}
    sample_cell_gene[sp] = {cb: {g: len(u) for g, u in gd.items()}
                            for cb, gd in cell_gene_umis.items()}
    print(f"  病毒reads={n}, 检出基因={len(gene_umis)}", flush=True)

# ---- 3. 输出 sample x gene 矩阵 ----
all_genes = sorted({g for d in sample_gene_umi.values() for g in d})
with open(OUT + "/viral_gene_by_sample.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gene","stage"] + SAMPLES)
    for g in all_genes:
        row = [g]
        # stage 列留空占位（同一基因可能多期表达）
        w.writerow([g, ""] + [sample_gene_umi[s].get(g, 0) for s in SAMPLES])

# ---- 4. 输出 per-cell 长表（供深入分析）----
with open(OUT + "/viral_gene_by_cell.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["sample","stage","cell","gene","umi"])
    for sp in SAMPLES:
        for cb, gd in sample_cell_gene[sp].items():
            for g, c in gd.items():
                w.writerow([sp, STAGE[sp], cb, g, c])

print("完成:", OUT + "/viral_gene_by_sample.csv 和 viral_gene_by_cell.csv")
