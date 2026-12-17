# Genetic Architecture of Blackberry Chilling Requirement and Field Budbreak Timing via Genome-Wide Association Study

Code for Chapter 3 of Rhys Brock's M.S. thesis (University of Arkansas, advisor Margaret Worthington):
a genome-wide association study (GWAS) of chilling requirement (budbreak of forced cuttings after four levels
of field chill) and field budbreak earliness (dates of 10% and 90% budbreak in 2025 and 2026) in tetraploid
blackberry (*Rubus* subgenus *Rubus*) from the University of Arkansas System Division of Agriculture Fruit
Breeding Program.

The scripts run from raw vendor VCFs to the thesis figures: dosage calling, merging two genotyping platforms,
removing mislabeled samples, BLUEs, population structure, GWAS with permutation thresholds, LD decay,
candidate-gene screening and SVP/DAM phylogenies.

## Study in brief

- **Panel:** 446 genotypes with marker data; 380 with field budbreak data used in the GWAS, 299 of them also
  in at least one forcing (chilling-requirement) experiment.
- **Markers:** Capture-Seq (RAPiD Genomics) and Flex-Seq (LGC) dosages from updog, merged on the markers the
  two platforms share: 12,740 markers, 12,734 variable. On Ra03 28.25 to 38.17 Mb, Flex-Seq calls that
  collapsed to dosage 1 were set to missing (results in that window are exploratory).
- **Population structure:** DAPC (adegenet), K = 2 on 6,061 markers, 60 PCs; the cluster 2 membership
  probability is the Q covariate.
- **GWAS:** GWASpoly, ploidy 4, LOCO kinship, Q + K, MAF 0.05, geno.freq 0.98, additive and 1-dom models.
  Thresholds from 1,000 permutations per trait and model (genome-wide alpha = 0.05). Seven runs: field 10% and
  90% budbreak (2025-26 pooled), forcing experiments 1.1, 1.2, 2.1 and 2.2, and all four combined.
- **Main QTL:** Ra01 (chilling requirement), Ra03 and Ra05 (field budbreak). The Ra05 peak lies in a tandem
  array of SVP/DAM-like MADS-box genes.

## Repository layout (in the order the analysis runs)

| Folder | What it does | Key scripts |
|---|---|---|
| `FlexSeq HPC Pipeline`, `FlexSeq_Dogify.R` (repo root) | Flex-Seq: VCF to updog dosages on the AHPCC cluster | (original upload) |
| `01_genotyping/a_captureseq_freebayes_filter` | Filters the FreeBayes-based Capture-Seq updog file with the same rules as Flex-Seq | `filter_captureseq_freebayes.R` |
| `01_genotyping/b_shared_marker_file` | Builds the shared-marker GWAS file: cultivar/selection aliases, same name on both platforms, one entry per plant (higher read depth kept), PF markers added | `cultivar_aliases_master.R`, `build_final_merged_genotype_file_v2.R`, `apply_aliases_rebuild_overlap.R`, `Von_Pick_By_Read_Depth.R`, `CH2_Add_PF_Markers_To_Overlap.R` |
| `01_genotyping/c_concordance_filter_and_marker_rescue` | Platform-concordance filter (>= 90% of duplicate pairs within one dosage step), Ra03 masking, the final 12,740-marker file, marker counts for Table S1 | `CH2_Rescue_and_Reanalyze_GWAS.R`, `CH2_Marker_Rescue_and_Map.R`, `CH2_Genotype_Pipeline_Counts.R`, `CH2_Marker_Counts_Check.R` |
| `01_genotyping/d_platform_comparison_separate_updog` | Re-run requested for the manuscript: each platform through updog separately, platform agreement for the 28 paired genotypes, marker-density figures, read depth, merged dosage file. Has its own README | `00`-`09`, `run_all.slurm` |
| `02_duplicate_genotypes` | Finds samples with near-identical genotypes under different names, checks which name matches its recorded parents in the G matrix, and shows the GWAS with and without them | `CH2_Pair_Dosage_Check.R`, `CH2_Verify_Duplicate_Table.R`, `CH2_Exclusion_Comparison.R` |
| `03_phenotypes_and_BLUEs/a_chill_accumulation` | Temperature and chill accumulation (0 to 7.2 °C from the first hour at or below -2.2 °C) at each cutting collection | `Fig_Temperature_Chill_Collections.R`, `CH2_Chill_Accumulation_Figure.R` |
| `03_phenotypes_and_BLUEs/b_BLUEs` | Forced budbreak BLUEs per experiment (RCBD, genotype + block fixed, >= 3 blocks) and combined (block nested in experiment); field budbreak pooled over years; master phenotype sheet | `Forcing_Budbreak_BLUEs_and_Models.R`, `CH2_Make_BLUEs.R`, `build_master_phenotype.R` |
| `03_phenotypes_and_BLUEs/c_distributions_and_correlations` | Phenotype histograms, trait correlations, comparison with flowering-date BLUEs, Table 2 check | `CH2_Field_Budbreak_Histograms_2025_2026.R`, `CH2_Forced_Budbreak_Histograms.R`, `CH2_Correlation_Field10_90_vs_LowChill.R` |
| `04_population_structure` | DAPC, BIC for K = 1 to 10 (Fig. 7) | `CH2_DAPC_BIC_Panel.R`, `CH2_DAPC_K2_Filtered_Standalone.R` |
| `05_GWAS/a_phenotypes_DAPC_state` | Assembles the GWAS phenotypes and Q, runs the DAPC, saves `CH2_Final_state.rds` | `CH2_Final_GWAS_NoLug_QK.R` |
| `05_GWAS/b_permutation_GWAS` | **Final GWAS**: seven runs, 1,000-permutation thresholds, loci and peak markers, R2 by `fit.QTL` (run on the HPC) | `CH2_Permutation_GWAS_RESCUED.R`, `run_ch2_permutation_RESCUED.sbatch` |
| `05_GWAS/c_figures_and_tables` | Manhattan and QQ plots, stacked Manhattan figures, results tables (Table 3, S3, S4), chromosome peak maps | `CH2_Plots_and_Master_Table.R`, `Fig_Manhattan_stacked_final.R`, `CH2_Build_Tables_S3_S4.R` |
| `05_GWAS/d_LD_decay` | LD decay (r2 of dosages for random marker pairs, spline as in `GWASpoly::LD.plot`) | `CH2_SNP_LD_Summary.R`, `ld_*.py` |
| `05_GWAS/e_checks` | Recompute Table S1 counts, Table 3 scores and R2 from the saved outputs | `CH2_Check_*.R` |
| `06_candidate_genes` | Genes in the 'Hillquist' v1.2 annotation near the peak markers, by dormancy/flowering gene class; locus-zoom plots | `Dormancy_Gene_Scan.R`, `LocusZoom_and_CandidateGenes.R` |
| `07_phylogeny_SVP_DAM` | MADS-box proteins from seven Rosaceae proteomes (179 proteins), NJ tree of all and ML tree of the 45-protein SVP/DAM clade (ape, phangorn, msa); Fig. 12 and Fig. S6 | `CH2_SVP_DAM_Phylogeny_Pipeline.sh`, `CH2_SVP_DAM_Phylogeny_v2.R`, `Fig12_SVP_DAM_ML_tree.R`, `FigS6_*` |

`RESCUED` in a file name is a legacy label for the final 12,740-marker set: those scripts are the primary
analysis, not a side analysis.

## Running the code

- Most scripts were run from R on Windows with `source("...")`. File paths near the top of each script point
  to the author's folders; edit `work_dir` (or the paths block) before running.
- The updog runs and the permutation GWAS ran on the Arkansas High Performance Computing Center (Pinnacle).
  See `01_genotyping/d_platform_comparison_separate_updog/README.md` for the cluster notes (modules,
  `--export=NONE`, whole-node partitions).
- R packages: GWASpoly, updog, adegenet, data.table, dplyr, tidyr, ggplot2, patchwork, ggrepel, emmeans, MASS,
  readxl, openxlsx, writexl, officer, ape, phangorn, msa, Biostrings.
- Python (chill figure, LD fit, Fig. S6): numpy, pandas, scipy, matplotlib, cvxpy, shapely, biopython.

## Data

Genotype and phenotype data are not in this repository. `Chill_Map_Y2_Supplemental.xlsx` (repo root) has the
chill accumulation data for the second winter. The 'Hillquist' genome and annotation and the Rosaceae proteomes
are available from the Genome Database for Rosaceae.

## Not included

Exploratory and superseded scripts (earlier GWAS models, K = 3 runs, binary traits, Year-1/Year-2 pooling,
lug-corrected BLUEs, M.eff Bonferroni thresholds) are not included; the scripts here produce the analysis
reported in the thesis.
