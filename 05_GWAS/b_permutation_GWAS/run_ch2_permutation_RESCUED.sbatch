#!/bin/bash
## Batch version (only if you do not want the interactive session). Edit the 3 lines marked <<< then:  sbatch run_ch2_permutation_RESCUED.sbatch
#SBATCH --job-name=ch2_perm_rescued
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32          # <<< cores to use (the script reads this automatically)
#SBATCH --mem=48G
#SBATCH --time=06:00:00             # <<< wall-time limit allowed by your partition
##SBATCH --partition=<partition>    # <<< uncomment and fill in if your cluster requires it (and --account=<account>)
#SBATCH --output=ch2_perm_%j.log

module load r 2>/dev/null || module load R 2>/dev/null     # <<< use the exact R module name on your cluster (check with: module avail R)
export CH2_DIR="$HOME/CH2_GWAS"     # <<< folder that holds CH2_Permutation_GWAS_RESCUED.R, Shared_markers_GWASready_RESCUED.csv and Final_GWAS_noLug/CH2_Final_state.rds
cd "$CH2_DIR"
Rscript -e 'source("CH2_Permutation_GWAS_RESCUED.R")'
