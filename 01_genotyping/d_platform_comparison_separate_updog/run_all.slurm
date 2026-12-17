#!/bin/bash
#SBATCH -J platform_merge
#SBATCH --partition comp72          # Pinnacle 72-hour partition; check names with: sinfo -s
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32        # comp partitions only accept whole nodes (32 cores)
#SBATCH --time=72:00:00
#SBATCH --export=NONE               # required when submitting from the Rocky9 login nodes
#SBATCH -o platform-%j.out
#SBATCH -e platform-%j.err
# Submit from the folder holding the VCFs, the FlexSeq UpDog files, the sample lists and these scripts:
#   sbatch run_all.slurm
# UpDog (step 2) is batched and resumable: if the job hits the time limit, submit it again and it
# skips the finished 5,000-marker batches.
source /etc/profile 2>/dev/null || true
module load intel/21.2.0 mkl/21.2.0 gcc/11.2.1 R/4.3.0   # R 4.3.0 on Pinnacle needs the Intel runtime first
cd "$SLURM_SUBMIT_DIR"
set -e

Rscript 00_make_capture_map.R ARK_133903_SNPs_Raw.vcf          # plate codes -> sample names (CaptureSeq)
bash 01_extract_AD.sh ARK_133903_SNPs_Raw.vcf MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf
Rscript 02_updog.R captureseq captureseq.AD.tsv sample_rename_map.csv captureseq_delete_samples.txt 32
Rscript 02b_flexseq_from_existing.R FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv \
        FlexSeq_2026_ARK133905_UpdogQualityStats_v4_NOFILTER.csv flexseq_alleles_AD.tsv sample_rename_map.csv
Rscript 03_compare_platforms.R
Rscript 04_marker_density.R Annotated_Reference_Genome_Hillquist.xlsx 100000
Rscript 05_read_depth_table.R
Rscript 07_merge_platforms.R depth 0.9                         # merged dosage file (see README)
Rscript 08_check_outputs.R > check_outputs_log.txt 2>&1 || true
Rscript 09_density_1Mb.R
# Optional, total read number per sample (needs the fastq folders):
# bash 06_count_fastq_reads.sh flexseq LGC_ARK_133905_Summary_Sheet.csv /path/to/flexseq_fastq
# bash 06_count_fastq_reads.sh captureseq <captureseq_summary_sheet.csv> /path/to/captureseq_fastq
# Rscript 05_read_depth_table.R captureseq_fastq_reads.csv flexseq_fastq_reads.csv
