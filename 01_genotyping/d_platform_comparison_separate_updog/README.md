# CaptureSeq + FlexSeq: separate UpDog runs, platform comparison and merged dosages

Pipeline for combining two genotyping platforms (RAPiD CaptureSeq and LGC FlexSeq) for the same tetraploid
blackberry breeding panel. Each platform goes through UpDog **separately**, the genotypes sequenced on both
platforms are used to measure how well the platforms agree, and the two are then merged into one dosage file
for GWASpoly. Written for the University of Arkansas AHPCC Pinnacle cluster (Rhys Brock, 2026).

## Quick start

1. Put these scripts and the sample lists (see below) in one folder with the data files:
   the CaptureSeq raw VCF, the FlexSeq VCF, the existing FlexSeq UpDog files (posterior means + quality stats)
   and the annotated reference genome workbook.
2. From a Pinnacle login node: `sbatch run_all.slurm`
3. Read `check_outputs_log.txt` and `Merged_summary.txt` when it finishes.

R packages: `updog`, `data.table`, `ggplot2`, `patchwork`, `openxlsx`, `readxl`, `viridisLite`.

## Steps

| Step | Script | What it does | Main outputs |
|---|---|---|---|
| 0 | `00_make_capture_map.R` | The CaptureSeq VCF labels samples by plate code (ARK_1339xx_P00x_Wxx). Pairs codes with `captureseq_names_in_vcf_order.txt` by position, checks three known wells, appends to `sample_rename_map.csv` | `captureseq_platecode_key.csv` |
| 1 | `01_extract_AD.sh` | Biallelic SNPs and allele depths from each VCF (bcftools if available, awk otherwise) | `captureseq.AD.tsv`, `flexseq_alleles_AD.tsv` |
| 2 | `02_updog.R` | Renames, drops samples, keeps markers observed in >= 80% of samples, runs UpDog (tetraploid, `norm`) in resumable 5,000-marker batches, keeps `prop_mis` <= 0.05 | `captureseq_postmean.csv.gz`, `_geno`, `_snp_stats`, `_depth_by_sample`, `_filter_counts` |
| 2b | `02b_flexseq_from_existing.R` | Uses the existing FlexSeq UpDog run instead of re-running it (`prop_mis` <= 0.05, <= 20% missing depth), renames to match | `flexseq_postmean.csv.gz` etc. |
| 3 | `03_compare_platforms.R` | Shared SNPs and dosage differences for the genotypes on both platforms | `Shared_SNPs_list.csv`, `Shared_SNPs_paired_genotypes_dosages.csv`, `Platform_dosage_differences.xlsx`, `Fig_platform_concordance` |
| 4 | `04_marker_density.R` | Marker density in 100-kb windows (CaptureSeq, FlexSeq, shared, genes), as in Chizk et al. (2023) | `Fig_marker_density_100kb` |
| 5 | `05_read_depth_table.R` | Read-depth columns for Table S1, one set per platform | `TableS1_sequencing_columns.csv` |
| 6 | `06_count_fastq_reads.sh` | Optional: total read number per sample from the fastq files | `<platform>_fastq_reads.csv` |
| 7 | `07_merge_platforms.R` | **Merged dosage file** (see below) | `Merged_postmean_shared_all.csv`, `Merged_postmean_shared_agree90.csv` |
| 8 | `08_check_outputs.R` | Recomputes the headline numbers from the outputs; checks the Ra01 marker gap | `check_outputs_log.txt` |
| 9 | `09_density_1Mb.R` | Three-panel density figure in 1-Mb bins (CaptureSeq, FlexSeq, shared) | `Fig_platform_density_1Mb` |

## The merge (step 7)

`Rscript 07_merge_platforms.R [pair_rule] [min_pair_agreement] [extra_drop_file]`

- **Markers:** the shared SNPs only (same position and the same two alleles on both platforms). Markers found
  on one platform would be missing for every sample sequenced only on the other, so they are left out.
- **Samples:** every sample from both platforms. A genotype sequenced on both appears once.
- **Genotypes on both platforms** (`pair_rule`):
  - `depth` (default): the platform with the higher mean read depth per SNP for that genotype.
    The other platform fills any call that is missing.
  - `capture` or `flex`: always that platform.
  - `average`: the mean of the two posterior means.
  `Merged_pair_choices.csv` records which platform each genotype came from.
- **Agreement filter** (`min_pair_agreement`, default 0.9): the filtered file keeps a marker only if at least
  90% of the paired genotypes agree within one dosage step (rounded calls). Use 0 to skip.
  `Merged_marker_QC.csv` has the agreement values for every marker.
- **Extra drops:** names in `merge_drop_samples.txt` (if present) are removed from the merged file, for
  duplicates that cannot be resolved.
- Dosage = UpDog posterior mean (copies of the REF allele, 0-4). Where FlexSeq lists REF and ALT the other way
  round, its dosage is flipped (4 - x). Output layout is GWASpoly's: `Marker, Chrom, Position`, then samples.

## Sample lists (not in this public repository)

The sample lists (`captureseq_delete_samples.txt`, `flexseq_exclude_samples.txt`, `sample_rename_map.csv`,
`paired_genotypes.csv`, `captureseq_names_in_vcf_order.txt`) contain unreleased selection names and partner
samples, so they are kept with the data, not here. Formats:
- delete / exclude lists: one sample name per line.
- `sample_rename_map.csv`: `platform, original_name, final_name, note` (renames released selections to cultivar
  names so the same plant has the same name on both platforms; matching ignores case, `-`, `_` and spaces).
- `paired_genotypes.csv`: `final_name, capture_name, flex_name, in_current_FlexSeq_UpDog`.
- The checkpoints in `00_make_capture_map.R` are wells from the ARK_133901 plate layout; change them for a
  different CaptureSeq order.

## Results for the 2026 dataset (Ra01-Ra07)

- Markers passing filters: CaptureSeq 124,608; FlexSeq 86,512; shared 13,601.
- 28 paired genotypes at the shared SNPs: discrete calls 91.6% exact and 99.2% within one dosage;
  97.7% of SNPs have a mean difference below 0.5; agreement per genotype 78.8% (Osage) to 96.2%.
- Mean read depth per SNP (median across samples): CaptureSeq 235x, FlexSeq 415x.
- Ra01 from about 21 to 31 Mb has few markers on either platform (only 15 shared SNPs, all of which agree).
  The gap is already in the raw CaptureSeq data.

## Running on Pinnacle: things that went wrong the first time

- Submit with `--export=NONE` (login nodes run Rocky9, compute nodes CentOS7).
- Load `intel/21.2.0 mkl/21.2.0 gcc/11.2.1` before `R/4.3.0`, and never run R on a login node
  (`libiomp5` / `libreadline` errors).
- `comp` partitions only accept whole nodes: ask for 32 cores, or the job waits with `QOSMinCpuNotSatisfied`.
- In an Open OnDemand RStudio session, run shell commands in the **Terminal** tab, not the Console.
  Long pastes into that terminal get cut off: copy scripts over with MobaXterm's SFTP panel instead.
- A file dragged in twice arrives as `name (1).R`: rename it over the old one with `mv`.
- UpDog on ~170,000 CaptureSeq markers takes many hours. The batches resume, so a killed job loses at most one
  batch. Two sessions can work from both ends: run one copy with `REVERSE=1 Rscript 02_updog.R ...`.

## Not included

- The extra filtering used for the Chapter 2 GWAS (agreement within one dosage step relaxed from exact matches,
  and FlexSeq calls set to missing on Ra03 28-38 Mb where they collapsed to one dosage) was applied to the
  earlier merged file built from the previous CaptureSeq UpDog run, not to this pipeline's output.
- Total read number needs the fastq files (step 6); neither VCF has it.
