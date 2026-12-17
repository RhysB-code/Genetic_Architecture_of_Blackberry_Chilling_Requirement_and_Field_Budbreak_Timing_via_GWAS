## 05_read_depth_table.R -- sequencing columns for Supplementary Table S1 (as in Chizk et al. 2023 Table S1),
## separate columns for CaptureSeq and FlexSeq.
## Usage: Rscript 05_read_depth_table.R [captureseq_fastq_reads.csv] [flexseq_fastq_reads.csv]
## The optional fastq files come from 06_count_fastq_reads.sh (total read number per sample).
## Without them, "total reads" is the sum of allele reads at biallelic SNP sites in the VCF (labelled as such).
suppressMessages(library(data.table))
a <- commandArgs(TRUE)
d <- rbindlist(lapply(c("captureseq", "flexseq"), function(p) fread(paste0(p, "_depth_by_sample.csv"))))
fq <- rbindlist(lapply(a[file.exists(a)], fread), fill = TRUE)            # columns: sample, platform, total_reads
map <- fread("sample_rename_map.csv"); key <- function(x) toupper(gsub("[-_ .]", "", x))
if (nrow(fq)) { h <- match(paste(fq$platform, key(fq$sample)), paste(tolower(map$platform), key(map$original_name)))
  fq[!is.na(h), sample := map$final_name[h[!is.na(h)]]]; fq[, sample := ifelse(sample %in% d$sample, sample, gsub("[- ]", "_", sample))] }
if (nrow(fq)) d <- merge(d, fq, by = c("sample", "platform"), all.x = TRUE) else d[, total_reads := NA_real_]
w <- dcast(d, sample ~ platform, value.var = c("total_reads", "total_allele_reads_at_snps", "mean_depth_per_snp_final_markers"))
setnames(w, "sample", "Genotype")
w <- w[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)]
fwrite(w, "TableS1_sequencing_columns.csv")
cat("Samples:", nrow(w), "\n"); print(summary(w[, -1]))
