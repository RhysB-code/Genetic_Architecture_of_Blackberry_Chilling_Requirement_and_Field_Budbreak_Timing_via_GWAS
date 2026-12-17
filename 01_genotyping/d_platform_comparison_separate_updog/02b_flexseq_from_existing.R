## 02b_flexseq_from_existing.R -- use the EXISTING FlexSeq UpDog run (Margaret: "your current UpDog file for FlexSeq is good").
## No re-run. Applies the same filters as the GWAS file: UpDog misclassification (prop_mis) <= 0.05 and
## <= 20% missing depth (>= 80% observed) -> 87,327 SNPs from the v4 stats (86,521 on Ra01-Ra07).
## Usage: Rscript 02b_flexseq_from_existing.R FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv \
##          FlexSeq_2026_ARK133905_UpdogQualityStats_v4_NOFILTER.csv flexseq_alleles_AD.tsv sample_rename_map.csv
## flexseq_alleles_AD.tsv comes from 01_extract_AD.sh (CHROM POS REF ALT + AD per sample) and gives alleles and read depth.
## Outputs (same format as 02_updog.R): flexseq_postmean.csv.gz, flexseq_geno.csv.gz (rounded posterior mean),
##          flexseq_filter_counts.csv, flexseq_depth_by_sample.csv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); pmf <- a[1]; stf <- a[2]; adf <- a[3]; mapf <- a[4]
key <- function(x) toupper(gsub("[-_ .]", "", x))
st <- fread(stf)
pass <- st[!is.na(prop_mis) & prop_mis <= 0.05 & prop_missing_depth <= 0.2, snp]
counts <- list(snps_in_updog_run = nrow(st), passed_prop_mis_0.05 = st[prop_mis <= 0.05, .N], passed_both_filters = length(pass))

pm <- fread(pmf)
if (all(c("Chrom", "Position") %in% names(pm))) {           # GWAS-ready layout: Marker, Chrom, Position, samples...
  pm[, snp := paste0(Chrom, ":", Position)]
  pm[, intersect(c("Marker", "Chrom", "Position"), names(pm)) := NULL]
  setcolorder(pm, "snp")
} else if (!is.numeric(pm[[1]])) setnames(pm, 1, "snp") else stop("cannot find SNP ids in the postmean file")

pm <- pm[snp %in% pass]
samp <- setdiff(names(pm), "snp")
map <- fread(mapf)[tolower(platform) == "flexseq"]
hit <- match(key(samp), key(map$original_name))
new <- gsub("[- ]", "_", samp); new[!is.na(hit)] <- map$final_name[hit[!is.na(hit)]]
setnames(pm, samp, new); cat("FlexSeq samples:", length(new), "| renamed:", sum(!is.na(hit)), "\n")
nm <- map$original_name[!key(map$original_name) %in% key(samp)]
if (length(nm)) cat("NOTE: not in the FlexSeq file:", paste(nm, collapse = ", "), "\n")

## alleles and depth from the FlexSeq VCF
ad <- fread(adf, sep = "\t", header = TRUE, colClasses = "character")
h <- sub("^#\\s*", "", sub("^\\[\\d+\\]", "", sub(":AD$", "", names(ad)))); h <- sub("^\\[\\d+\\]", "", h); setnames(ad, h)
ad[, snp := paste0(CHROM, ":", POS)]
ad <- ad[!snp %in% snp[duplicated(snp)]]
al <- ad[, .(snp, chrom = CHROM, pos = as.integer(POS), ref = REF, alt = ALT)]
lead <- al[match(pm$snp, al$snp)]
miss <- sum(is.na(lead$snp)); if (miss) cat("WARNING:", miss, "passing SNPs have no allele record in the VCF (dropped)\n")
keep <- !is.na(lead$snp); pm <- pm[keep]; lead <- lead[keep]
o <- order(lead$chrom, lead$pos); pm <- pm[o]; lead <- lead[o]
lead <- data.table(marker = lead$snp, lead[, .(chrom, pos, ref, alt)])
pmm <- as.matrix(pm[, ..new])
fwrite(cbind(lead, as.data.table(round(pmm, 4))), "flexseq_postmean.csv.gz")
fwrite(cbind(lead, as.data.table(round(pmm))), "flexseq_geno.csv.gz")
counts$final_markers <- nrow(lead); counts$final_on_Ra01_Ra07 <- sum(grepl("^Ra0[1-7]$", lead$chrom)); counts$samples <- length(new)

## read depth per sample from AD (all SNP sites in this VCF, and the final markers)
vs <- setdiff(names(ad), c("CHROM", "POS", "REF", "ALT", "snp"))
dep <- rbindlist(lapply(vs, function(s) {
  p <- tstrsplit(ad[[s]], ",", fixed = TRUE, keep = 1:2); d <- suppressWarnings(as.numeric(p[[1]]) + as.numeric(p[[2]]))
  data.table(vcf_sample = s, total_allele_reads_at_snps = sum(d, na.rm = TRUE), mean_depth_per_snp_all_sites = mean(d, na.rm = TRUE),
             mean_depth_per_snp_final_markers = mean(d[ad$snp %in% lead$marker], na.rm = TRUE))
}))
hv <- match(key(dep$vcf_sample), key(map$original_name))
dep[, sample := gsub("[- ]", "_", vcf_sample)][!is.na(hv), sample := map$final_name[hv[!is.na(hv)]]]
dep[, `:=`(platform = "flexseq", final_markers = nrow(lead))]
fwrite(dep[sample %in% new, .(sample, platform, total_allele_reads_at_snps, mean_depth_per_snp_all_sites, mean_depth_per_snp_final_markers, final_markers)], "flexseq_depth_by_sample.csv")
cn <- data.table(step = names(counts), value = unlist(counts)); fwrite(cn, "flexseq_filter_counts.csv"); print(cn)
