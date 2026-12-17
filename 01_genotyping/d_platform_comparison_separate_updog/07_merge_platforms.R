## 07_merge_platforms.R -- merge the separate CaptureSeq and FlexSeq UpDog runs into one dosage file.
##
## Run after 02_updog.R / 02b_flexseq_from_existing.R and 03_compare_platforms.R, in the same folder:
##   Rscript 07_merge_platforms.R [pair_rule] [min_pair_agreement] [extra_drop_file]
##     pair_rule           depth (default) | capture | flex | average
##                         What to do for genotypes sequenced on BOTH platforms:
##                           depth   = keep the platform with the higher mean read depth per SNP for that
##                                     genotype (Margaret's rule: "pick one... whichever has higher read depth")
##                           capture = always CaptureSeq;  flex = always FlexSeq
##                           average = mean of the two posterior-mean dosages (one platform if the other is NA)
##     min_pair_agreement  default 0.9. For the filtered file, keep a marker only if at least this fraction of
##                         the paired genotypes agree within one dosage step (rounded calls). 0 = no filter.
##     extra_drop_file     optional text file, one sample name per line, dropped from the merged file
##                         (e.g. duplicates that cannot be separated). Default: merge_drop_samples.txt if present.
##
## Inputs : captureseq_postmean.csv.gz, flexseq_postmean.csv.gz   (marker, chrom, pos, ref, alt, samples...)
##          Shared_SNPs_list.csv                                    (from 03; flex_alleles = same / swapped)
##          captureseq_depth_by_sample.csv, flexseq_depth_by_sample.csv (needed for pair_rule = depth)
## Outputs: Merged_postmean_shared_all.csv           every shared SNP, GWASpoly layout (Marker, Chrom, Position, samples)
##          Merged_postmean_shared_agreeXX.csv       shared SNPs passing the pair-agreement filter
##          Merged_marker_QC.csv                     per-marker agreement between the paired genotypes
##          Merged_pair_choices.csv                  which platform each paired genotype came from, and why
##          Merged_summary.txt                       counts for the methods section
## Dosage = UpDog posterior mean (copies of the REF allele, 0-4). FlexSeq is flipped (4 - x) where its REF/ALT are swapped.
suppressMessages(library(data.table))
a <- commandArgs(TRUE)
rule  <- if (length(a) >= 1) tolower(a[1]) else "depth"
agree <- if (length(a) >= 2) as.numeric(a[2]) else 0.9
dropf <- if (length(a) >= 3) a[3] else "merge_drop_samples.txt"
stopifnot(rule %in% c("depth", "capture", "flex", "average"), !is.na(agree), agree >= 0, agree <= 1)
log_lines <- character()
say <- function(...) { s <- sprintf(...); cat(s, "\n"); log_lines <<- c(log_lines, s) }

META <- c("marker", "chrom", "pos", "ref", "alt")
rd <- function(f) { if (!file.exists(f)) stop("Missing input: ", f); fread(f) }
cp <- rd("captureseq_postmean.csv.gz"); fp <- rd("flexseq_postmean.csv.gz"); sl <- rd("Shared_SNPs_list.csv")
for (d in list(cp, fp)) if (!all(META %in% names(d))) stop("postmean files must start with: ", paste(META, collapse = ", "))

cs <- setdiff(names(cp), META); fs <- setdiff(names(fp), META)
both <- intersect(cs, fs); cap_only <- setdiff(cs, fs); flex_only <- setdiff(fs, cs)
say("Pair rule: %s | pair-agreement filter: %s", rule, if (agree > 0) sprintf(">= %.0f%% of pairs within one dosage", 100 * agree) else "none")
say("Samples: CaptureSeq %d, FlexSeq %d, on both %d -> merged %d", length(cs), length(fs), length(both),
    length(cap_only) + length(flex_only) + length(both))

## ---- shared markers, in genome order (Ra01-Ra07 first, scaffolds last) ----------------------
sl <- sl[marker %in% cp$marker & marker %in% fp$marker]
sl[, main := grepl("^Ra0[1-7]$", chrom)]; setorder(sl, -main, chrom, pos); sl[, main := NULL]
swapped <- if ("flex_alleles" %in% names(sl)) sl$flex_alleles == "swapped" else rep(FALSE, nrow(sl))
say("Shared markers: %d (%d on Ra01-Ra07, %d with FlexSeq REF/ALT swapped and flipped)",
    nrow(sl), sum(grepl("^Ra0[1-7]$", sl$chrom)), sum(swapped))
mat <- function(d, cols) as.matrix(d[match(sl$marker, d$marker), ..cols])
CPm <- mat(cp, cs); FPm <- mat(fp, fs)
FPm[swapped, ] <- 4 - FPm[swapped, ]

## ---- per-marker agreement between the paired genotypes ----------------------------------------
CB <- CPm[, both, drop = FALSE]; FB <- FPm[, both, drop = FALSE]
dd <- abs(round(CB) - round(FB)); ad <- abs(CB - FB)
n_pairs <- rowSums(!is.na(dd))
qc <- data.table(sl[, .(marker, chrom, pos, ref, alt)], n_pairs,
                 pair_exact   = round(rowSums(dd == 0, na.rm = TRUE) / pmax(n_pairs, 1), 3),
                 pair_within1 = round(rowSums(dd <= 1, na.rm = TRUE) / pmax(n_pairs, 1), 3),
                 mean_abs_diff = round(rowMeans(ad, na.rm = TRUE), 3))
qc[n_pairs == 0, c("pair_exact", "pair_within1", "mean_abs_diff") := NA]

## ---- choose a value for each paired genotype ---------------------------------------------------
dep <- NULL
if (rule == "depth") {
  df <- c("captureseq_depth_by_sample.csv", "flexseq_depth_by_sample.csv")
  if (!all(file.exists(df))) stop("pair_rule = depth needs ", paste(df, collapse = " and "))
  dep <- rbindlist(lapply(df, fread), fill = TRUE)
  dcol <- intersect(c("mean_depth_per_snp_final_markers", "mean_depth_per_snp_all_sites"), names(dep))[1]
  if (is.na(dcol)) stop("No mean-depth column in the depth files")
  say("Depth used to choose: %s", dcol)
  dw <- dcast(dep[sample %in% both], sample ~ platform, value.var = dcol)
}
ch <- data.table(genotype = both)
if (!is.null(dep)) {
  ch[, depth_captureseq := round(dw$captureseq[match(genotype, dw$sample)], 1)]
  ch[, depth_flexseq    := round(dw$flexseq[match(genotype, dw$sample)], 1)]
  ch[, used := fifelse(is.na(depth_flexseq) | (!is.na(depth_captureseq) & depth_captureseq >= depth_flexseq), "CaptureSeq", "FlexSeq")]
  ch[is.na(depth_captureseq) & !is.na(depth_flexseq), used := "FlexSeq"]
} else ch[, used := switch(rule, capture = "CaptureSeq", flex = "FlexSeq", average = "Average of both")]
PB <- matrix(NA_real_, nrow(sl), length(both), dimnames = list(NULL, both))
for (g in both) {
  u <- ch[genotype == g, used]
  PB[, g] <- if (u == "CaptureSeq") CB[, g] else if (u == "FlexSeq") FB[, g] else {
    x <- rowMeans(cbind(CB[, g], FB[, g]), na.rm = TRUE); x[is.nan(x)] <- NA; x }
}
## the other platform fills a missing call for that genotype (both are the same plant)
if (rule != "average") {
  fill_c <- is.na(PB) & !is.na(CB); fill_f <- is.na(PB) & !is.na(FB)
  PB[fill_c] <- CB[fill_c]; PB[fill_f & is.na(PB)] <- FB[fill_f & is.na(PB)]
  ch[, calls_filled_from_other_platform := colSums(fill_c | fill_f)]
}
ch[, mean_abs_diff_between_platforms := round(colMeans(ad, na.rm = TRUE), 3)]
fwrite(ch, "Merged_pair_choices.csv")
say("Paired genotypes: %s", paste(sprintf("%s %d", names(table(ch$used)), as.integer(table(ch$used))), collapse = ", "))

## ---- assemble ------------------------------------------------------------------------------------
M <- cbind(CPm[, cap_only, drop = FALSE], FPm[, flex_only, drop = FALSE], PB)
M <- M[, order(colnames(M)), drop = FALSE]
drop <- if (file.exists(dropf)) trimws(readLines(dropf)) else character(0)
drop <- drop[nzchar(drop)]
if (length(drop)) {
  hit <- drop %in% colnames(M)
  say("Extra drop list (%s): %d of %d names found and dropped%s", dropf, sum(hit), length(drop),
      if (any(!hit)) paste0(" | not found: ", paste(drop[!hit], collapse = ", ")) else "")
  M <- M[, !colnames(M) %in% drop, drop = FALSE]
}
if (anyDuplicated(colnames(M))) stop("Duplicate sample names in the merged file")
say("Merged samples: %d | missing calls: %.2f%%", ncol(M), 100 * mean(is.na(M)))

out <- function(keep, f) {
  o <- data.table(Marker = sl$marker[keep], Chrom = sl$chrom[keep], Position = sl$pos[keep],
                  as.data.table(round(M[keep, , drop = FALSE], 4)))
  fwrite(o, f, na = "NA")
  say("Wrote %s: %d markers (%d on Ra01-Ra07) x %d samples", f, sum(keep), sum(keep & grepl("^Ra0[1-7]$", sl$chrom)), ncol(M))
}
out(rep(TRUE, nrow(sl)), "Merged_postmean_shared_all.csv")
if (agree > 0) {
  pass <- !is.na(qc$pair_within1) & qc$pair_within1 >= agree
  qc[, passes_filter := pass]
  out(pass, sprintf("Merged_postmean_shared_agree%02d.csv", round(100 * agree)))
}
fwrite(qc, "Merged_marker_QC.csv")
writeLines(log_lines, "Merged_summary.txt")
cat("Done. See Merged_summary.txt\n")
