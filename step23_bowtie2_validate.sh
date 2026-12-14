#!/bin/bash
# step23 v2: Bowtie2 独立验证病毒 reads (awk 取序列, 不再依赖 samtools fastq)
set -e
export PATH=/home/luhf/r_env/bin:$PATH
IDX=/home/luhf/mpxv/db/bowtie2_idx/MPXV
OUT=/home/luhf/mpxv/results/bowtie2_validation
mkdir -p $OUT
echo "sample,viral_extracted,viral_mapped,viral_pct,host_ctrl_reads,host_mapped,host_pct" > $OUT/bowtie2_validation_summary.csv

for s in MPXV_1 MPXV_2 MPXV_3 MPXV_4 MPXV_5 MPXV_6; do
  BAM=/home/luhf/mpxv/${s}_count/outs/possorted_genome_bam.bam
  echo "=== $s ==="

  # a) 病毒 reads -> fastq (awk 从 SAM 取序列)
  VN=$(samtools view -c $BAM NC_063383.1)
  samtools view $BAM NC_063383.1 | awk '{print "@"$1"\n"$10"\n+\n"$11}' > $OUT/${s}_viral.fq
  bowtie2 --local -p 16 -x $IDX -U $OUT/${s}_viral.fq -S $OUT/${s}_viral.sam 2> $OUT/${s}_viral_bt2.log
  VM=$(samtools view -c -F 4 $OUT/${s}_viral.sam)
  VP=$(awk "BEGIN{printf \"%.1f\", 100*$VM/$VN}")

  # b) 人源阴性对照 (chr1 区域)
  HN=$(samtools view -c $BAM chr1:1000000-3000000)
  samtools view $BAM chr1:1000000-3000000 | awk '{print "@"$1"\n"$10"\n+\n"$11}' > $OUT/${s}_host.fq
  bowtie2 --local -p 16 -x $IDX -U $OUT/${s}_host.fq -S $OUT/${s}_host.sam 2> $OUT/${s}_host_bt2.log
  HM=$(samtools view -c -F 4 $OUT/${s}_host.sam)
  HP=$(awk "BEGIN{printf \"%.2f\", 100*$HM/($HN+1)}")

  echo "$s,$VN,$VM,$VP,$HN,$HM,$HP" >> $OUT/bowtie2_validation_summary.csv
  echo "$s: viral $VN -> $VM ($VP%) | host ctrl $HN -> $HM ($HP%)"

  rm -f $OUT/${s}_viral.fq $OUT/${s}_viral.sam $OUT/${s}_host.fq $OUT/${s}_host.sam
done
echo "完成: $OUT/bowtie2_validation_summary.csv"
