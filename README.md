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
| `05_GWAS/c_figures_and_tables` | Manhattan and QQ plots, stacked Manhattan figures, results tables (Table 3, S3, S4), chromosome peak maps | `CH2_Plots_and_Master_Table_13381.R` (manuscript), `CH2_Plots_and_Master_Table.R` (thesis), `Fig_Manhattan_stacked_final.R`, `CH2_Build_Tables_S3_S4.R` |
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

Results below are from the manuscript re-run on the 13,381-SNP set (13,229 polymorphic markers tested; 1,000
permutations per trait and model, finished 29 Dec 2026). They replace the thesis (12,740-marker) results.

![Manhattan, field budbreak](docs/figures/fig08_manhattan_field.png)
Field 10% (a) and 90% (b) budbreak: additive (circles) and 1-dom (triangles) models, dotted lines are the
1,000-permutation thresholds (Fig. 8). The forcing experiments are drawn the same way:

![Manhattan, forcing Exp 1](docs/figures/fig09_manhattan_forced_exp1.png)
Forced budbreak, Exp. 1.1 (40 h) and 1.2 (112 h) (Fig. 9).

![Manhattan, forcing Exp 2](docs/figures/fig10_manhattan_forced_exp2.png)
Forced budbreak, Exp. 2.1 (186 h) and 2.2 (338 h) (Fig. 10).

![Manhattan, all forcing experiments](docs/figures/fig11_manhattan_forced_all.png)
Forced budbreak, all four experiments combined (Fig. 11).

**Permutation thresholds** (-log10 p, genome-wide alpha = 0.05) and genomic inflation (lambda, all chromosomes):

| Run | Genotypes | Threshold additive | Threshold 1-dom (alt) | Threshold 1-dom (ref) | Lambda additive | Lambda 1-dom (alt) | Lambda 1-dom (ref) |
|---|---|---|---|---|---|---|---|
| Field 10% budbreak | 380 | 4.64 | 4.11 | 4.57 | 1.65 | 2.02 | 1.48 |
| Field 90% budbreak | 380 | 4.65 | 3.92 | 4.61 | 1.88 | 2.23 | 1.69 |
| Forced, Exp. 1.1 (40 h) | 204 | 5.09 | 5.45 | 5.43 | 1.44 | 1.45 | 1.34 |
| Forced, Exp. 1.2 (112 h) | 204 | 5.67 | 6.55 | 6.20 | 1.65 | 1.68 | 1.68 |
| Forced, Exp. 2.1 (186 h) | 194 | 5.73 | 6.89 | 6.25 | 1.17 | 0.80 | 1.16 |
| Forced, Exp. 2.2 (338 h) | 184 | 4.87 | 4.72 | 4.80 | 1.46 | 1.38 | 1.48 |
| Forced, all four experiments | 299 | 5.14 | 5.19 | 5.06 | 1.56 | 1.16 | 1.59 |

Lambda is above 1 under LOCO kinship, as expected when the tested chromosome is left out of K. The permutation
thresholds are computed under the same model, so they rise with the inflation; fixed thresholds (Bonferroni,
M.eff) would not.

**QTL** (lead markers of all runs grouped within 10 Mb; the strongest association in each region):

| Chromosome | Region (Mb) | Traits significant | Strongest association | -log10(p) | R2 |
|---|---|---|---|---|---|
| Ra01 | 0.1 to 6.8 | Forcing Exp. 1.1, 1.2, all four; field 90% | 144,240 bp, 1-dom, all four experiments | 11.65 | 0.16 to 0.21 |
| Ra02 | 34.0 | Forcing Exp. 1.1 | 33,970,606 bp, 1-dom | 5.71 | 0.11 |
| Ra03 | 2.2 to 6.6 | Field 10% and 90% | 2,190,906 bp, additive, field 10% | 9.38 | 0.10 |
| Ra03 | 25.2 to 41.6 | Field 10% and 90%; forcing Exp. 2.2, all four | 34,005,659 bp, additive, all four experiments | 5.84 | up to 0.12 |
| Ra04 | 25.1 | Forcing, all four | 25,059,349 bp, 1-dom | 6.69 | 0.09 |
| Ra05 | 1.7 | Forcing Exp. 2.1 | 1,650,531 bp, additive | 7.24 | 0.14 |
| Ra05 | 33.7 to 37.5 | Field 10% and 90%; forcing Exp. 2.2 | 34,742,178 bp, 1-dom, field 90% | 12.99 | 0.14 |
| Ra06 | 41.5 | Forcing Exp. 1.1 | 41,542,582 bp, additive | 5.24 | 0.10 |
| Ra07 | 29.4 to 33.2 | Field 10% and 90% | 31,735,056 bp, additive, field 10% | 6.14 | 0.07 |

The three main loci are Ra01 (forced budbreak, chilling requirement) and Ra03 and Ra05 (field budbreak).
R2 is from the one-marker model (GWASpoly `fit.QTL`, Q fixed).

Made by `05_GWAS/c_figures_and_tables/CH2_Plots_and_Master_Table_13381.R` from the saved permutation results of
`05_GWAS/b_permutation_GWAS/CH2_Permutation_GWAS_13381.R`.

![QQ plots, field](docs/figures/figS1_QQ_field_10_90.png)
QQ plots for field 10% (top) and 90% (bottom) budbreak, all chromosomes and each chromosome, with lambda per
model (Fig. S1). The forcing experiments follow the same layout:
[Exp. 1.1 and 1.2 (Fig. S2)](docs/figures/figS2_QQ_forcing_Exp1.png),
[Exp. 2.1 and 2.2 (Fig. S3)](docs/figures/figS3_QQ_forcing_Exp2.png),
[all four experiments (Fig. S4)](docs/figures/figS4_QQ_forcing_all.png).
Made by `CH2_Plots_and_Master_Table_13381.R` (one QQ panel set per run, stacked two per figure).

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
re-run on the separate-updog merged set, which is now the primary analysis.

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
