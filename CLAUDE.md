# CLAUDE.md

Guidance for Claude (and people) working in this repository.

## What this repository is

R (plus a little Python and bash) code for a GWAS of chilling requirement and field budbreak timing in
tetraploid blackberry, University of Arkansas Fruit Breeding Program (Rhys Brock, M.S. thesis, Ch. 3).
Folders are numbered in the order the analysis runs; `README.md` has the full map. The code is meant to be
reused for similar GWAS in the program (new traits, new genotyping batches).

## Analysis order

1. `01_genotyping`: vendor VCFs -> updog dosages -> one shared-marker file for both platforms.
   - `b_shared_marker_file`: the merged Capture-Seq + Flex-Seq "Overlap" file used for the thesis GWAS.
   - `c_concordance_filter_and_marker_rescue`: platform-agreement filter and the 12,740-marker thesis set.
   - `d_platform_comparison_separate_updog`: each platform through updog separately, platform agreement,
     marker-density figures, read depth, and `07_merge_platforms.R` (merged dosage file). Own README.
2. `02_duplicate_genotypes`: catch samples that are the same plant under two names (near-identical
   dosages), decide which name is correct from G-matrix relationships to recorded parents.
3. `03_phenotypes_and_BLUEs`: chill accumulation, BLUEs, phenotype distributions and correlations.
4. `04_population_structure`: DAPC (K chosen with BIC plus biology).
5. `05_GWAS`: build phenotypes + Q (`a_`), final permutation GWAS on the HPC (`b_`), figures/tables (`c_`),
   LD decay (`d_`), check scripts that recompute reported numbers (`e_`).
6. `06_candidate_genes`: annotated genes near peak markers, by dormancy/flowering gene class.
7. `07_phylogeny_SVP_DAM`: MADS-box protein trees (NJ of all, ML of the SVP/DAM clade).

## Decisions already made (keep unless the PI says otherwise)

- Dosage: updog `multidog`, ploidy 4, `model = "norm"`; keep markers observed in >= 80% of samples and with
  `prop_mis` <= 0.05 (the column is `prop_mis`; there is no `oe_prop`).
- Run each platform through updog separately, then merge on shared markers (same position AND same two
  alleles; flip dosage 4 - x if REF/ALT are swapped).
- A genotype sequenced on both platforms appears once: keep the platform with the higher mean read depth.
- Use the same name for the same plant on both platforms (released selections -> cultivar names).
  Name matching ignores case, `-`, `_` and spaces; write names with `_` (A_2538T, not A-2538T).
- Platform-agreement filter: keep a shared marker if >= 90% of paired genotypes agree within one dosage step.
- Final marker set (manuscript, Dec 2026): 13,381 SNPs from the separate-updog merge (`Merged_postmean_shared_agree90`),
  built by `05_GWAS/a_phenotypes_DAPC_state/CH2_Prepare_13381_inputs.R`. No Ra03 masking in this set.
- Population structure: DAPC, K = 2; the Cluster_2 membership probability is Q (it tracks PF vs FF habit).
  Redo the DAPC whenever the marker set changes (MAF >= 0.05, <= 10% missing, 60 PCs, seed 2026).
- GWAS: GWASpoly, ploidy 4, LOCO kinship, Q + K, MAF 0.05, geno.freq 0.98, additive + 1-dom, 1-dom markers
  need >= 10 genotypes in the smaller class; thresholds from 1,000 permutations per trait x model (alpha 0.05).
  Permutations take days: agree on the final runs before starting them.
- BLUEs: fixed-effect RCBD (genotype + block), marginal means with `emmeans`; a genotype needs >= 3 blocks;
  combined BLUEs use block nested in experiment. Never average BLUEs directly.
- Field dates as day of year; check the year of every date.
- `RESCUED` in a file name = the thesis analysis (12,740 markers); `13381` = the manuscript re-run that replaces it.
- Manuscript figures use blinded selection codes (column 'Names to use in manuscripts' in the lab's codes sheet);
  keep original names in working files until the final version. The codes sheet is never committed.

## Data rules

- Never commit genotype data, phenotype data, VCFs, `.rds` files or sample lists (unreleased selections,
  partner samples). They live in Box (Blackberry GWAS Project 2021 > SNP_sets) and on the user's machine.
- Scripts start with a paths block (`work_dir` etc.) pointing at the author's Windows folders. Ask the user
  where their files are and edit the paths; do not assume a file is missing.
- Before any GWAS, check: one row per genotype, genotype names match the marker file exactly, no missing
  values recorded as 0, no duplicate genotypes, plot the phenotype distributions.

## Running on AHPCC Pinnacle

- Login nodes are Rocky9, compute nodes CentOS7: submit with `sbatch --export=NONE`.
- Load `intel/21.2.0 mkl/21.2.0 gcc/11.2.1` before `R/4.3.0`. Never run R on a login node
  (libiomp5 / libreadline errors).
- `comp` partitions take whole nodes: request 32 cores, or the job waits with `QOSMinCpuNotSatisfied`.
- In Open OnDemand RStudio, shell commands go in the Terminal tab, not the Console; long pastes there get cut
  off, so move scripts with MobaXterm's SFTP panel. A re-dragged file arrives as `name (1).R`.
- updog on ~170,000 markers takes many hours: `02_updog.R` saves 5,000-marker batches and resumes;
  `REVERSE=1` runs from the last batch so two sessions can work from both ends.

## How to help

- Recompute numbers from the files; never report a number that was not computed. Say what was not checked.
- Print counts at every step (samples, markers, genotypes per run) so mistakes show up early.
- Prefer one standalone script per task with a short header: purpose, inputs, outputs, how to run.
