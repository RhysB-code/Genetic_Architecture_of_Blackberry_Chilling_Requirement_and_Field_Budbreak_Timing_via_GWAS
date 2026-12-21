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
- **Markers (manuscript, Dec 2026):** each platform run through updog separately (Capture-Seq ARK_133903, 619
  samples; Flex-Seq, 210 samples), then merged on the SNPs both share at the same position with the same two
  alleles and where >= 90% of the 28 genotypes sequenced on both platforms agree within one dosage: 13,381 SNPs
  (13,341 on Ra01 to Ra07). A genotype sequenced on both platforms takes the platform with the higher read depth.
  No masking on Ra03 is needed in this set (both platforms call dosage 1 at the same rate there).
- **Markers (thesis version):** 12,740 shared markers from the earlier merge, with Flex-Seq calls on Ra03
  28.25 to 38.17 Mb set to missing. Kept for reference (`RESCUED` scripts).
- **Population structure:** DAPC (adegenet), K = 2, 60 PCs; the cluster 2 membership probability is the Q
  covariate. Redone on the 13,381-SNP set (8,182 markers after MAF and missing-data filters); 441 of 446
  genotypes keep the same cluster as the thesis DAPC.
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
| `01_genotyping/c_concordance_filter_and_marker_rescue` | Platform-concordance filter (>= 90% of duplicate pairs within one dosage step), Ra03 masking, the 12,740-marker thesis file, marker counts for Table S1 | `CH2_Rescue_and_Reanalyze_GWAS.R`, `CH2_Marker_Rescue_and_Map.R`, `CH2_Genotype_Pipeline_Counts.R`, `CH2_Marker_Counts_Check.R` |
| `01_genotyping/d_platform_comparison_separate_updog` | Re-run requested for the manuscript: each platform through updog separately, platform agreement for the 28 paired genotypes, marker-density figures, read depth, merged dosage file, and the supplemental dosage-agreement figure. Has its own README | `00`-`09`, `run_all.slurm`, `make_figS_dosage_agreement.py` |
| `02_duplicate_genotypes` | Finds samples with near-identical genotypes under different names, checks which name matches its recorded parents in the G matrix, and shows the GWAS with and without them | `CH2_Pair_Dosage_Check.R`, `CH2_Verify_Duplicate_Table.R`, `CH2_Exclusion_Comparison.R` |
| `03_phenotypes_and_BLUEs/a_chill_accumulation` | Temperature and chill accumulation (0 to 7.2 °C from the first hour at or below -2.2 °C) at each cutting collection, under four chill models | `Fig1_chill_models.py`, `Fig_Temperature_Chill_Collections.R`, `CH2_Chill_Accumulation_Figure.R` |
| `03_phenotypes_and_BLUEs/b_BLUEs` | Forced budbreak BLUEs per experiment (RCBD, genotype + block fixed, >= 3 blocks) and combined (block nested in experiment); field budbreak pooled over years; master phenotype sheet | `Forcing_Budbreak_BLUEs_and_Models.R`, `CH2_Make_BLUEs.R`, `build_master_phenotype.R` |
| `03_phenotypes_and_BLUEs/c_distributions_and_correlations` | Phenotype histograms, trait correlations, comparison with flowering-date BLUEs, Table 2 check | `CH2_Field_Budbreak_Histograms_2025_2026.R`, `CH2_Forced_Budbreak_Histograms.R`, `CH2_Correlation_Field10_90_vs_LowChill.R` |
| `04_population_structure` | DAPC, BIC for K = 1 to 10 (Fig. 7) | `CH2_DAPC_BIC_Panel.R`, `CH2_DAPC_K2_Filtered_Standalone.R` |
| `05_GWAS/a_phenotypes_DAPC_state` | Assembles the GWAS phenotypes and Q, runs the DAPC, saves `CH2_Final_state.rds`; `CH2_Prepare_13381_inputs.R` builds the 13,381-SNP GWAS file from the merged dosage file and redoes the DAPC on it | `CH2_Final_GWAS_NoLug_QK.R`, `CH2_Prepare_13381_inputs.R` |
| `05_GWAS/b_permutation_GWAS` | **Final GWAS**: seven runs, 1,000-permutation thresholds, loci and peak markers, R2 by `fit.QTL` (run on the HPC). `_13381` = manuscript re-run on the separate-updog merged set; `RESCUED` = thesis version | `CH2_Permutation_GWAS_13381.R`, `run_ch2_permutation_13381.sbatch`, `CH2_Permutation_GWAS_RESCUED.R` |
| `05_GWAS/c_figures_and_tables` | Manhattan and QQ plots, stacked Manhattan figures, results tables (Table 3, S3, S4), chromosome peak maps | `CH2_Plots_and_Master_Table.R`, `Fig_Manhattan_stacked_final.R`, `CH2_Build_Tables_S3_S4.R` |
| `05_GWAS/d_LD_decay` | LD decay (r2 of dosages for random marker pairs, spline as in `GWASpoly::LD.plot`) | `CH2_SNP_LD_Summary.R`, `ld_*.py` |
| `05_GWAS/e_checks` | Recompute Table S1 counts, Table 3 scores and R2 from the saved outputs | `CH2_Check_*.R` |
| `06_candidate_genes` | Genes in the 'Hillquist' v1.2 annotation near the peak markers, by dormancy/flowering gene class; locus-zoom plots | `Dormancy_Gene_Scan.R`, `LocusZoom_and_CandidateGenes.R` |
| `07_phylogeny_SVP_DAM` | MADS-box proteins from seven Rosaceae proteomes (179 proteins), NJ tree of all and ML tree of the 45-protein SVP/DAM clade (ape, phangorn, msa); Fig. 12 and Fig. S6 | `CH2_SVP_DAM_Phylogeny_Pipeline.sh`, `CH2_SVP_DAM_Phylogeny_v2.R`, `Fig12_SVP_DAM_ML_tree.R`, `FigS6_*` |

## What each step produces

Figures from the thesis chapter, grouped by the folder whose scripts draw them.

### 01 Genotyping: markers across the genome

![Gene and marker density](docs/figures/fig06_gene_and_marker_density.png)
Gene density in 'Hillquist' and density of the 12,734 variable GWAS markers per Mb (thesis Fig. 6).
Made by `05_GWAS/a_phenotypes_DAPC_state/CH2_Final_GWAS_NoLug_QK.R`.

![Marker rescue](docs/figures/marker_rescue_before_after.png)
Markers per Mb before (9,468, exact-match platform filter) and after (12,740) relaxing the filter to agreement
within one dosage step and masking the collapsed Flex-Seq calls on Ra03.
Made by `01_genotyping/c_concordance_filter_and_marker_rescue/CH2_Marker_Rescue_and_Map.R`.

### 03 Phenotypes and BLUEs

![Chill accumulation](docs/figures/fig01_chill_accumulation.png)
Air temperature and cumulative chill in both winters under four chill models, with the cutting collection
dates (Fig. 1). Made by `03_phenotypes_and_BLUEs/a_chill_accumulation/Fig1_chill_models.py`.

![Field budbreak by fruiting habit](docs/figures/fig02_field_budbreak_FF_PF.png)
Field 10% and 90% budbreak in 2025 and 2026, floricane- (FF) vs primocane-fruiting (PF) genotypes (Fig. 2).
Made by `05_GWAS/a_phenotypes_DAPC_state/CH2_Final_GWAS_NoLug_QK.R`.

![Forced budbreak BLUEs](docs/figures/fig03_forced_budbreak_BLUEs.png)
BLUEs of forced budbreak in each forcing experiment and all four combined (Fig. 3).
Made by `03_phenotypes_and_BLUEs/c_distributions_and_correlations/CH2_Forced_Budbreak_Histograms.R`.

![Field budbreak by year](docs/figures/fig04_field_budbreak_by_year.png)
Field budbreak by genotype in each year; the three very early 2026 genotypes set to day 45 in orange (Fig. 4).
Made by `03_phenotypes_and_BLUEs/c_distributions_and_correlations/CH2_Field_Budbreak_Histograms_2025_2026.R`.

![Trait correlations](docs/figures/fig05_trait_correlations.png)
Pairwise relationships among field and forced budbreak traits (Fig. 5).
Made by `03_phenotypes_and_BLUEs/c_distributions_and_correlations/CH2_Correlation_Field10_90_vs_LowChill.R`.

### 04 Population structure

![DAPC](docs/figures/fig07_DAPC_BIC.png)
PCA, DAPC (K = 2), cluster membership and BIC for K = 1 to 10 (Fig. 7).
Made by `05_GWAS/a_phenotypes_DAPC_state/CH2_Final_GWAS_NoLug_QK.R` (PCA, DAPC) and
`04_population_structure/CH2_DAPC_BIC_Panel.R` (BIC panel).

### 05 GWAS

![Manhattan, field budbreak](docs/figures/fig08_manhattan_field.png)
Field 10% (a) and 90% (b) budbreak: additive (circles) and 1-dom (triangles) models, dashed lines are the
1,000-permutation thresholds (Fig. 8). The forcing experiments (Figs. 9 to 11) are drawn the same way:

![Manhattan, all forcing experiments](docs/figures/fig11_manhattan_forced_all.png)

Made by `05_GWAS/c_figures_and_tables/Fig_Manhattan_stacked_final.R` from the saved permutation results of
`05_GWAS/b_permutation_GWAS/CH2_Permutation_GWAS_RESCUED.R`.

![QQ plots by chromosome](docs/figures/figS1_QQ_by_chromosome.png)
QQ plots for all chromosomes and each chromosome, with genomic inflation per model (Figs. S1 to S4).
Made by `05_GWAS/c_figures_and_tables/CH2_Plots_and_Master_Table.R`.

![LD decay](docs/figures/figS5_LD_decay.png)
LD decay: r2 falls to 0.1 at about 2 Mb, which sets the candidate-gene window (Fig. S5).
Made by `05_GWAS/d_LD_decay/` (`CH2_SNP_LD_Summary.R` draws the pairs; `ld_fit.py` fits the curve).

### 06 Candidate genes

No figure: the scripts write tables of annotated genes near each peak marker, by gene class (dormancy or
MADS-box, flowering time or vernalization, cold response, gibberellin metabolism). The thesis tables
(Table 4, Table S7) were assembled from these scans.

### 07 Phylogeny

![SVP/DAM tree](docs/figures/fig12_SVP_DAM_ML_tree.png)
Maximum-likelihood tree of the 45 SVP/DAM-like proteins; the Ra05 candidates are in orange (Fig. 12).
Made by `07_phylogeny_SVP_DAM/Fig12_SVP_DAM_ML_tree.R` from the tree built by `CH2_SVP_DAM_Phylogeny_v2.R`.

![MADS-box tree](docs/figures/figS6_MADS_NJ_tree.png)
Neighbor-joining tree of all 179 MADS-box proteins with the SVP/DAM clade shaded (Fig. S6).
Made by `07_phylogeny_SVP_DAM/FigS6_MADS_NJ_tree.py`.

`RESCUED` in a file name marks the thesis analysis on the 12,740-marker set. `13381` marks the manuscript
re-run on the separate-updog merged set, which replaces it as the primary analysis once its permutations finish.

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
