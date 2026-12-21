#!/bin/bash
## Final GWAS re-run on the 13,381-marker merged set. From the login node, in the folder holding this file:  sbatch run_ch2_permutation_13381.sbatch
## Resumable: if it hits the time limit, submit it again and it skips finished runs and permutation batches.
#SBATCH --job-name=ch2_gwas_13381
#SBATCH --partition=comp72
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00
#SBATCH --export=NONE
#SBATCH --output=ch2_gwas_13381_%j.log
source /etc/profile 2>/dev/null || true
module load intel/21.2.0 mkl/21.2.0 gcc/11.2.1 R/4.3.0
cd "$SLURM_SUBMIT_DIR"
Rscript -e 'work_dir <- getwd(); source("CH2_Permutation_GWAS_13381.R")'
