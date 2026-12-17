#!/bin/bash
# 06_count_fastq_reads.sh -- total read number per sample from the demultiplexed fastq files.
# Usage: bash 06_count_fastq_reads.sh <platform> <summary_sheet.csv> <fastq_dir>
#   summary sheet = the vendor sheet with Customer_Code and Sequence_Name (e.g. ARK_133905_Summary_Sheet.csv)
# Counts every fastq whose name starts with the sample's Sequence_Name stem (R1 and R2 both counted if present).
# Output: <platform>_fastq_reads.csv  (sample, platform, total_reads) -- sample names are the vendor Customer_Code;
#         02_updog.R renames, so check the rename map before merging in 05_read_depth_table.R.
set -euo pipefail
plat=$1; sheet=$2; dir=$3
echo "sample,platform,total_reads" > "${plat}_fastq_reads.csv"
tail -n +2 "$sheet" | while IFS=, read -r rg code i5 i7 seqname; do
  stem=${seqname%%_R1_001.fastq*}
  n=0
  for f in "$dir"/"$stem"*; do
    [ -e "$f" ] || continue
    case "$f" in *.gz) l=$(zcat "$f" | wc -l);; *) l=$(wc -l < "$f");; esac
    n=$((n + l / 4))
  done
  echo "\"$code\",$plat,$n" >> "${plat}_fastq_reads.csv"
done
echo "wrote ${plat}_fastq_reads.csv"
