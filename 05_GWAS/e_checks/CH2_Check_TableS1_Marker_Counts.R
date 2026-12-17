## =====================================================================
## CH2_Check_TableS1_Marker_Counts.R
## Recomputes every marker / sample count in Table S1 from the raw files
## and prints REPORTED vs RECOMPUTED, plus extra diagnostics for "too many
## markers" (duplicates, non-SNPs, scaffolds, markers per Mb, markers per
## probe-sized cluster, monomorphic markers, allele flips).
##
## Run in R (source it, or Run All). Needs: data.table, readxl.
##   install.packages(c("data.table", "readxl"))
## Nothing is overwritten; one CSV of the comparison is written to BASE.
## Sections whose input file is missing are skipped and flagged NOT CHECKED.
## =====================================================================
suppressMessages({ library(data.table); library(readxl) })

BASE <- Sys.getenv("CH2_BASE", "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")
GENO <- file.path(BASE, "GENO_Inputs_Seq_Files")

f_vcf     <- file.path(GENO, "MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf")
f_sumsh   <- file.path(GENO, "LGC_ARK_133905_Summary_Sheet.csv")
f_flex    <- file.path(GENO, "FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv")
f_flexqc  <- file.path(GENO, "FlexSeq_2026_ARK133905_UpdogQualityStats_v3_DEDUP.csv")   # updog snpdf of the run behind the overlap file (87,335 at prop_mis <= 0.05); every UpdogQualityStats*.csv in the folder is also summarised in section 4
f_cap     <- file.path(GENO, "captureseq2025_Freebayes_updog_postmean_filtered.csv")
f_ovl     <- file.path(GENO, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
f_ovl_pf  <- file.path(GENO, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
f_master  <- file.path(BASE, "checkinput.xlsx")   # copy of the Nov 22 master sheet (has GWAS_Phenotypes and Marker_Pairs)

## the values currently printed in Table S1
REPORTED <- list(
  cap_markers = 142153, cap_samples = 743,
  vcf_records = 183302, vcf_samples = 230,
  flex_callrate = 143704, flex_dedup = 143695, flex_samples_after = 210,
  flex_updog = 87335,
  shared_pos = 13301, shared_same_alleles = 13237, shared_samples = 953,
  after_concordance = 12309, ovl_samples = 446,   # v30: >= 10 pairs and >= 90% of pairs within one dosage unit (verified from the concordance flags file)
  dapc_before = 9583, dapc_after = 6061)
CONC_CUTOFF <- 0.90; MIN_PAIRS <- 10; PAIR_R_MIN <- 0.83; PAIR_R_MAX <- 0.93   # same as the GWAS script

RES <- list()
add <- function(item, reported, got, note = "") {
  st <- if (is.na(got)) "NOT CHECKED" else if (isTRUE(all.equal(as.numeric(reported), as.numeric(got)))) "OK" else "DIFFERENT"
  RES[[length(RES) + 1]] <<- data.table(Item = item, Reported = reported, Recomputed = got, Status = st, Note = note)
  cat(sprintf("  [%s] %-62s reported %s | recomputed %s %s\n", st, item,
              format(reported, big.mark = ","), format(got, big.mark = ","), if (nzchar(note)) paste0("(", note, ")") else ""))
}
hdr <- function(s) cat("\n", strrep("=", 78), "\n", s, "\n", strrep("=", 78), "\n", sep = "")
have <- function(f) { ok <- file.exists(f); if (!ok) cat("  !! file not found, section skipped:", f, "\n"); ok }
pos_key <- function(m) {                       # "Ra01:10366267_A/G" or "Ra01:10366267" -> chrom, pos, alleles
  x <- regmatches(m, regexec("^([^:]+):([0-9]+)(?:_([ACGTacgt])/([ACGTacgt]))?", m, perl = TRUE))
  data.table(chrom = vapply(x, function(v) if (length(v)) v[2] else NA_character_, ""),
             pos   = suppressWarnings(as.integer(vapply(x, function(v) if (length(v)) v[3] else NA_character_, ""))),
             a1    = vapply(x, function(v) if (length(v) >= 4 && nzchar(v[4])) toupper(v[4]) else NA_character_, ""),
             a2    = vapply(x, function(v) if (length(v) >= 5 && nzchar(v[5])) toupper(v[5]) else NA_character_, ""))
}
real_chr <- function(ch) grepl("^Ra0[1-7]$", ch)
## number of probe-sized clusters: markers on a chromosome closer than GAP bp are one cluster
n_clusters <- function(chrom, pos, GAP = 150) {
  d <- data.table(chrom, pos)[order(chrom, pos)]
  d[, newc := c(TRUE, diff(pos) > GAP | chrom[-1] != chrom[-.N])]
  sum(d$newc)
}
density_report <- function(label, chrom, pos) {
  ok <- real_chr(chrom) & !is.na(pos)
  n <- sum(ok); span <- sum(tapply(pos[ok], chrom[ok], function(p) diff(range(p)))) / 1e6
  cl <- n_clusters(chrom[ok], pos[ok])
  cat(sprintf("  %s: %s markers on Ra01-Ra07 over %.0f Mb of spanned sequence = %.1f markers/Mb; %s clusters of markers <=150 bp apart (%.1f markers per cluster)\n",
              label, format(n, big.mark = ","), span, n / span, format(cl, big.mark = ","), n / cl))
  d <- data.table(chrom = chrom[ok], pos = pos[ok])[order(chrom, pos)]
  gaps <- d[, diff(pos), by = chrom]$V1
  cat(sprintf("     median gap to next marker %d bp; %.0f%% of gaps <= 150 bp; %.0f%% <= 1 kb\n", median(gaps), 100 * mean(gaps <= 150), 100 * mean(gaps <= 1000)))
}
chrom_table <- function(label, chrom) {
  tb <- sort(table(chrom), decreasing = TRUE)
  cat(sprintf("  %s: %d chromosome/scaffold names; on Ra01-Ra07 %s of %s (%.1f%%); scaffolds/other %s\n", label, length(tb),
      format(sum(real_chr(chrom)), big.mark = ","), format(length(chrom), big.mark = ","), 100 * mean(real_chr(chrom)),
      format(sum(!real_chr(chrom)), big.mark = ",")))
}
## read a marker-by-sample dosage table (marker/chrom/pos columns first, then samples)
read_dosage <- function(f, vcf_samples = NULL) {
  D <- fread(f, header = TRUE, check.names = FALSE, showProgress = FALSE)
  nm <- names(D); idc <- 1
  if (ncol(D) >= 3 && !is.numeric(D[[2]]) && is.numeric(D[[3]]) && all(D[[3]] == round(D[[3]]), na.rm = TRUE) &&
      grepl("pos", nm[3], ignore.case = TRUE) && grepl("chr", nm[2], ignore.case = TRUE)) idc <- 1:3
  samp <- setdiff(nm, nm[idc])
  list(D = D, id = D[[1]], samp = samp, idc = idc)
}
dosage_report <- function(label, L) {
  sm <- L$samp; M <- as.matrix(L$D[, ..sm]); storage.mode(M) <- "numeric"
  frq_raw <- rowMeans(M, na.rm = TRUE) / 4          # posterior-mean dosages, not rounded
  M <- pmin(pmax(round(M), 0), 4)
  frq <- rowMeans(M, na.rm = TRUE) / 4; miss <- rowMeans(is.na(M)); sdv <- apply(M, 1, sd, na.rm = TRUE)
  cat(sprintf("  %s: %s marker rows x %d sample columns\n", label, format(nrow(M), big.mark = ","), ncol(M)))
  cat(sprintf("     duplicated sample names: %d | samples with > 20%% missing dosages: %d | samples with > 50%%: %d\n",
              sum(duplicated(L$samp)), sum(colMeans(is.na(M)) > 0.2), sum(colMeans(is.na(M)) > 0.5)))
  cat(sprintf("     markers: all-missing %d | monomorphic (sd = 0) %d | MAF < 0.05 %d | MAF >= 0.05 and <= 10%% missing %d | > 20%% missing %d\n",
              sum(miss == 1), sum(!is.na(sdv) & sdv == 0), sum(pmin(frq, 1 - frq) < 0.05, na.rm = TRUE),
              sum(pmin(frq, 1 - frq) >= 0.05 & miss <= 0.10, na.rm = TRUE), sum(miss > 0.20)))
  invisible(list(M = M, frq = frq, frq_raw = frq_raw, miss = miss))
}

mis_of <- function(q) if ("prop_mis" %in% names(q)) q$prop_mis else q$oe_prop   # updog: prop_mis = posterior proportion of individuals mis-genotyped
sec <- function(expr) tryCatch(expr, error = function(e) cat("  !! this section stopped with an error and the rest of it was skipped:", conditionMessage(e), "\n"))

## =====================================================================
hdr("1. FLEX-SEQ RAW VCF (vendor, depth >= 10, MAF >= 0.2)")
sec({
vcf_keys <- NULL
if (have(f_vcf)) {
  V <- fread(f_vcf, skip = "#CHROM", header = TRUE, sep = "\t", showProgress = FALSE, colClasses = "character")
  setnames(V, 1, "CHROM"); sc <- names(V)[-(1:9)]
  cat(sprintf("  records %s | samples %d | unique CHROM:POS %s | duplicated positions %s\n", format(nrow(V), big.mark = ","), length(sc),
              format(uniqueN(V[, .(CHROM, POS)]), big.mark = ","), format(sum(duplicated(V[, .(CHROM, POS)])), big.mark = ",")))
  add("Flex-Seq: SNPs in the vendor VCF (records)", REPORTED$vcf_records, nrow(V))
  add("Flex-Seq: samples in the vendor VCF", REPORTED$vcf_samples, length(sc))
  V[, snp := nchar(REF) == 1 & nchar(ALT) == 1 & REF %in% c("A", "C", "G", "T") & ALT %in% c("A", "C", "G", "T")]
  cat(sprintf("  biallelic single-base SNPs: %s | multiallelic or indel/other records: %s\n", format(sum(V$snp), big.mark = ","), format(sum(!V$snp), big.mark = ",")))
  chrom_table("VCF", V$CHROM)
  ## per-cell missingness, two definitions
  ##  (a) GT missing  = genotype string starts with "."            (the "%Missing(./.)" column of the summary sheet)
  ##  (b) AD missing  = the whole cell has no digits (./.:.:.:.)   (what run_updog.R turns into NA: ref/size = NA)
  nS <- length(sc); gtmiss <- matrix(FALSE, nrow(V), nS); admiss <- matrix(FALSE, nrow(V), nS)
  for (j in seq_len(nS)) { x <- V[[sc[j]]]; gtmiss[, j] <- startsWith(x, "."); admiss[, j] <- !grepl("[0-9]", x) }
  s_gt <- colMeans(gtmiss); s_ad <- colMeans(admiss); m_gt <- rowMeans(gtmiss); m_ad <- rowMeans(admiss)
  cat(sprintf("  samples with > 20%% missing: GT-missing definition %d | no-reads (AD-missing) definition %d\n", sum(s_gt > 0.2), sum(s_ad > 0.2)))
  cat("  (Table S1 says 20 samples were removed for > 20% missing calls. The summary sheet has two columns: 20 samples exceed 20% in\n",
      "   '%MissingCompletly' and 42 exceed 20% in '%Missing(./.)'. run_updog.R only treats the first kind as missing.)\n", sep = "")
  add("Flex-Seq: samples removed for > 20% missing (no-reads definition)", 20, sum(s_ad > 0.2))
  ## marker call-rate filter: the table says 'calls in >= 20% of samples', run_updog.R keeps rowMeans(!is.na) >= 0.8
  cr_ad <- round(1 - m_ad, 10); cr_gt <- round(1 - m_gt, 10)   # round: 1 - 0.8 is 0.19999999999999996 in floating point
  cat("  Marker call-rate filters on the 230 raw samples (SNPs only; the run_updog.R copy I was shown keeps >= 80% on the no-reads definition, which does not match the 143,695-marker file):\n")
  for (th in c(0.2, 0.8)) cat(sprintf("     call rate >= %.0f%%: no-reads definition %s | GT definition %s\n", 100 * th,
        format(sum(V$snp & cr_ad >= th), big.mark = ","), format(sum(V$snp & cr_gt >= th), big.mark = ",")))
  ## Table S1 rows 4-5: the rule that reproduces them is the GENOTYPE call rate (GT not "./.") >= 20% over all 230 samples
  keep_gt <- V$snp & cr_gt >= 0.2
  add("Flex-Seq: biallelic SNPs with calls in >= 20% of samples (genotype call rate, 230 samples)", REPORTED$flex_callrate, sum(keep_gt),
      "records, duplicated positions still included")
  add("Flex-Seq: after removal of duplicated positions", REPORTED$flex_dedup, uniqueN(V[keep_gt, .(CHROM, POS)]))
  cat(sprintf("  (no-reads definition instead: %s records with call rate >= 20%%; it does not reproduce the table)\n", format(sum(V$snp & cr_ad >= 0.2), big.mark = ",")))
  ## after dropping the bad samples, how many markers pass 80% call rate (what run_updog.R used)
  good <- s_ad <= 0.2
  cr_good <- round(1 - rowMeans(admiss[, good, drop = FALSE]), 10)
  cat(sprintf("  After removing the %d samples with > 20%% no-reads missing (%d samples left): markers (SNP, unique) with call rate >= 80%%: %s | >= 20%%: %s\n",
              sum(!good), sum(good), format(uniqueN(V[V$snp & cr_good >= 0.8, .(CHROM, POS)]), big.mark = ","),
              format(uniqueN(V[V$snp & cr_good >= 0.2, .(CHROM, POS)]), big.mark = ",")))
  add("Flex-Seq: samples after removing > 20% missing", REPORTED$flex_samples_after, sum(good))
  ## INFO-field sanity check of the vendor filters, if present
  if ("INFO" %in% names(V)) {
    af <- suppressWarnings(as.numeric(sub(".*(^|;)AF=([0-9.eE-]+).*", "\\2", ifelse(grepl("(^|;)AF=", V$INFO), V$INFO, NA))))
    dp <- suppressWarnings(as.numeric(sub(".*(^|;)DP=([0-9]+).*", "\\2", ifelse(grepl("(^|;)DP=", V$INFO), V$INFO, NA))))
    if (any(is.finite(af))) cat(sprintf("  INFO AF: min MAF %.3f; records with MAF < 0.2: %d\n", min(pmin(af, 1 - af), na.rm = TRUE), sum(pmin(af, 1 - af) < 0.2, na.rm = TRUE)))
    if (any(is.finite(dp))) cat(sprintf("  INFO DP: median site depth %d; records with DP < 10: %d\n", median(dp, na.rm = TRUE), sum(dp < 10, na.rm = TRUE)))
  }
  if (have(f_sumsh)) {
    ss <- fread(f_sumsh); cat(sprintf("  vendor summary sheet rows: %d (RG sample codes); matches VCF samples: %d\n", nrow(ss), sum(ss[[1]] %in% sc)))
  }
  vcf_keys <- V[snp == TRUE, .(CHROM, POS = as.integer(POS), REF, ALT)]
  ## which rule gives the 143,695 / 143,704 markers?  (unique positions passing each rule)
  cr_gt_good <- round(1 - rowMeans(gtmiss[, good, drop = FALSE]), 10)
  vcf_cr <<- data.table(mkey = paste0(V$CHROM, ":", V$POS), snp = V$snp, bial = !grepl(",", V$ALT, fixed = TRUE),
                        ad230 = cr_ad, gt230 = cr_gt, ad210 = cr_good, gt210 = cr_gt_good)
  cat("\n  Unique positions passing each call-rate rule (rows = minimum call rate; ad = no-reads definition, gt = GT definition;\n  230 = all samples, 210 = after removing the 20 bad samples). Table S1 reports 143,704 and then 143,695:\n")
  for (mode in c("snp", "bial")) {
    cat(sprintf("  -- records counted: %s\n", if (mode == "snp") "single-base biallelic SNPs only" else "any record with one ALT allele (includes indels)"))
    g <- CJ(th = c(0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9), def = c("ad230", "gt230", "ad210", "gt210"))
    g[, n := mapply(function(d, t) uniqueN(vcf_cr$mkey[vcf_cr[[mode]] & vcf_cr[[d]] >= t]), def, th)]
    print(dcast(g, th ~ def, value.var = "n"))
  }
  rm(gtmiss, admiss, V); invisible(gc())
}

})

## =====================================================================
hdr("2. FLEX-SEQ UPDOG DOSAGES (after filtering)")
sec({
flex_keys <- NULL
if (have(f_flex)) {
  L <- read_dosage(f_flex); k <- pos_key(as.character(L$id))
  if (all(is.na(k$chrom)) && length(L$idc) == 3) k <- data.table(chrom = as.character(L$D[[2]]), pos = as.integer(L$D[[3]]), a1 = NA, a2 = NA)
  flex_keys <- k
  chrom_table("Flex-Seq dosage file", k$chrom); density_report("Flex-Seq", k$chrom, k$pos)
  cat(sprintf("  unique positions %s of %s rows\n", format(uniqueN(k[, .(chrom, pos)]), big.mark = ","), format(nrow(k), big.mark = ",")))
  fx <- dosage_report("Flex-Seq dosage file", L)
  if (exists("vcf_cr")) {
    kv <- paste0(k$chrom, ":", k$pos); mm <- match(kv, vcf_cr$mkey)
    cat(sprintf("  dosage-file markers found in the VCF: %s of %s; of those, single-base biallelic SNPs: %s\n", format(sum(!is.na(mm)), big.mark = ","),
                format(length(kv), big.mark = ","), format(sum(vcf_cr$snp[mm[!is.na(mm)]]), big.mark = ",")))
    cat("  call rate (210 samples) of the markers that WERE kept: "); print(round(quantile(vcf_cr$ad210[mm[!is.na(mm)]], c(0, 0.01, 0.05, 0.5)), 3))
    cat("  call rate (all 230 samples, GT definition) of the markers that WERE kept: "); print(round(quantile(vcf_cr$gt230[mm[!is.na(mm)]], c(0, 0.01, 0.05, 0.5)), 3))
    cat(sprintf("  kept markers with GT call rate < 20%% (230 samples): %s | SNP records with GT call rate >= 20%% that were NOT kept: %s\n",
                format(sum(vcf_cr$gt230[mm[!is.na(mm)]] < 0.2), big.mark = ","), format(sum(vcf_cr$snp & vcf_cr$gt230 >= 0.2 & !(vcf_cr$mkey %in% kv)), big.mark = ",")))
    if (any(is.na(mm))) cat("  dosage-file marker(s) not in the VCF:", paste(kv[is.na(mm)], collapse = ", "), "\n")
    ex <- which(vcf_cr$snp & !(vcf_cr$mkey %in% kv))
    cat(sprintf("  biallelic SNPs in the VCF that were NOT kept: %s; their call rate (210 samples): ", format(length(ex), big.mark = ","))); print(round(quantile(vcf_cr$ad210[ex], c(0, 0.5, 0.95, 1)), 3))
  }
  mafv <- pmin(fx$frq, 1 - fx$frq)
  gg <- CJ(maf = c(0, 0.001, 0.01, 0.02, 0.05, 0.1), miss = c(0.05, 0.1, 0.2, 0.3, 0.5, 1))
  gg[, n := mapply(function(a, b) sum(mafv >= a & fx$miss <= b, na.rm = TRUE), maf, miss)]
  cat("\n  Markers left in the Flex-Seq dosage file under simple MAF / missing-dosage filters (look for 87,335):\n"); print(dcast(gg, maf ~ miss, value.var = "n"))
  mafr <- pmin(fx$frq_raw, 1 - fx$frq_raw)
  g2 <- CJ(dosage = c("rounded", "unrounded"), maf = c(0.05), miss = c(0.1, 0.2, 0.3), op = c("<=", "<"))
  g2[, n := mapply(function(d, a, b, o) { mm_ <- if (d == "rounded") mafv else mafr; ok <- if (o == "<=") fx$miss <= b else fx$miss < b; sum(mm_ >= a & ok, na.rm = TRUE) }, dosage, maf, miss, op)]
  cat("\n  Same filter with unrounded dosages and <= vs < (MAF >= 0.05; look for 87,335):\n"); print(g2)
  badid <- which(is.na(k$pos) | k$pos < 1000)
  if (length(badid)) cat("  suspicious marker names in the Flex-Seq dosage file (position < 1000 or unparsable):", paste(head(as.character(L$id)[badid], 10), collapse = ", "), "\n")
  cat("  NOTE: this file is the updog output for ALL markers that entered updog. If its row count equals the 'after removal of duplicated\n  positions' row (143,695), the 87,335 in Table S1 is a LATER filter (updog misclassification <= 0.05) that this file does not show.\n")
  add("Flex-Seq: marker rows in the NOFILTER dosage file (all duplicate-free markers, before any updog filter)", REPORTED$flex_dedup, nrow(L$D))
  add("Flex-Seq: samples after updog", REPORTED$flex_samples_after, length(L$samp))
  if (have(f_flexqc)) {
    qc <- fread(f_flexqc); qm <- mis_of(qc); cat(sprintf("  updog snpdf (%s): %s markers analysed; prop_mis <= 0.05: %s; <= 0.10: %s; > 0.10: %s; NA: %s\n", basename(f_flexqc),
        format(nrow(qc), big.mark = ","), format(sum(qm <= 0.05, na.rm = TRUE), big.mark = ","), format(sum(qm <= 0.10, na.rm = TRUE), big.mark = ","),
        format(sum(qm > 0.10, na.rm = TRUE), big.mark = ","), sum(is.na(qm))))
    add("Flex-Seq: markers entering updog (observed in >= 80% of the 210 samples) - not in Table S1 yet", 138114, nrow(qc))
    add("Flex-Seq: updog markers with misclassification (prop_mis) <= 0.05", REPORTED$flex_updog, sum(qm <= 0.05, na.rm = TRUE))
  } else cat("  (no updog snp-quality file; the misclassification <= 0.05 step cannot be re-counted without it.\n   copy FlexSeq_2026_ARK133905_UpdogQualityStats_v3_DEDUP.csv from the cluster to GENO_Inputs_Seq_Files and rerun.)\n")
}

})

## =====================================================================
hdr("3. CAPTURE-SEQ UPDOG DOSAGES (filtered)")
sec({
cap_keys <- NULL
if (have(f_cap)) {
  L <- read_dosage(f_cap); k <- pos_key(as.character(L$id))
  if (all(is.na(k$chrom)) && length(L$idc) == 3) k <- data.table(chrom = as.character(L$D[[2]]), pos = as.integer(L$D[[3]]), a1 = NA, a2 = NA)
  cap_keys <- k
  chrom_table("Capture-Seq dosage file", k$chrom); density_report("Capture-Seq", k$chrom, k$pos)
  cat(sprintf("  unique positions %s of %s rows\n", format(uniqueN(k[, .(chrom, pos)]), big.mark = ","), format(nrow(k), big.mark = ",")))
  cp <- dosage_report("Capture-Seq dosage file", L)
  idv <- as.character(L$id); dd <- data.table(id = idv, chrom = k$chrom, pos = k$pos)
  dd[, n_at_pos := .N, by = .(chrom, pos)]
  cat(sprintf("  rows at a position that occurs more than once: %s (%s positions); identical marker names repeated: %s\n",
              format(sum(dd$n_at_pos > 1), big.mark = ","), format(uniqueN(dd[n_at_pos > 1, .(chrom, pos)]), big.mark = ","), format(sum(duplicated(idv)), big.mark = ",")))
  if (any(dd$n_at_pos > 1)) {
    cat("  first repeated positions (different allele pairs at the same base?):\n"); print(head(dd[n_at_pos > 1][order(chrom, pos)], 12))
    pairs_at <- dd[n_at_pos > 1, .(same_name = uniqueN(id) == 1), by = .(chrom, pos)]
    cat(sprintf("  repeated positions whose rows have DIFFERENT marker names (e.g. different alt allele): %s; the SAME name: %s\n",
                format(sum(!pairs_at$same_name), big.mark = ","), format(sum(pairs_at$same_name), big.mark = ",")))
    Mx <- cp$M[dd$n_at_pos > 1, , drop = FALSE]; kk2 <- paste(dd$chrom, dd$pos)[dd$n_at_pos > 1]
    idt <- tapply(seq_along(kk2), kk2, function(i) if (length(i) == 2) { a <- Mx[i[1], ]; b <- Mx[i[2], ]; ok <- !is.na(a) & !is.na(b); if (sum(ok) > 5) mean(a[ok] == b[ok]) else NA_real_ } else NA_real_)
    cat("  for positions that occur exactly twice: proportion of samples with identical dosage between the two rows: "); print(round(quantile(unlist(idt), c(0.05, 0.5, 0.95), na.rm = TRUE), 3))
  }
  add("Capture-Seq: markers after VCFtools filtering and updog", REPORTED$cap_markers, nrow(L$D))
  add("Capture-Seq: samples", REPORTED$cap_samples, length(L$samp))
  add("Capture-Seq: unique markers (the 142,153 rows include exact duplicate rows)", 137944, uniqueN(k[, .(chrom, pos)]), "Table S1 should give the unique count")
}

})

## =====================================================================
hdr("4. SHARED MARKERS (position match, allele match)")
sec({
if (!is.null(cap_keys) && !is.null(flex_keys)) {
  ck <- unique(cap_keys[, .(chrom, pos, a1, a2)]); fk <- unique(flex_keys[, .(chrom, pos)])
  flex_filtered <- NULL
  if (file.exists(f_flexqc)) { qc0 <- fread(f_flexqc); flex_filtered <- pos_key(as.character(qc0$snp[!is.na(mis_of(qc0)) & mis_of(qc0) <= 0.05]))[, .(chrom, pos)] }
  sh_all <- merge(ck, fk, by = c("chrom", "pos"))
  cat(sprintf("  Capture-Seq positions (unique) %s | Flex-Seq positions in the NOFILTER file %s | shared with the NOFILTER file: %s\n",
              format(nrow(unique(ck[, .(chrom, pos)])), big.mark = ","), format(nrow(fk), big.mark = ","), format(uniqueN(sh_all[, .(chrom, pos)]), big.mark = ",")))
  ko0 <- if (file.exists(f_ovl)) pos_key(fread(f_ovl, select = 1)[[1]]) else data.table(chrom = character(), pos = integer())
  if (exists("fx")) {
    mafv <- pmin(fx$frq, 1 - fx$frq); kf <- paste(flex_keys$chrom, flex_keys$pos); kc <- paste(ck$chrom, ck$pos)
    gg <- CJ(maf = c(0, 0.001, 0.01, 0.02, 0.05, 0.1), miss = c(0.05, 0.1, 0.2, 0.3, 0.5, 1))
    gg[, n := mapply(function(a, b) sum(kf[which(mafv >= a & fx$miss <= b)] %in% kc), maf, miss)]
    cat("\n  Positions shared with Capture-Seq under simple MAF / missing-dosage filters on the Flex-Seq file (look for 13,301):\n"); print(dcast(gg, maf ~ miss, value.var = "n"))
    ov_flex <- kf %in% paste(ko0$chrom, ko0$pos)
    cat(sprintf("  the 13,237 overlap-file markers in the Flex-Seq dosage file: MAF range %.3f to %.3f; max missing dosage %.3f; %d have MAF < 0.05\n",
        min(mafv[ov_flex], na.rm = TRUE), max(mafv[ov_flex], na.rm = TRUE), max(fx$miss[ov_flex]), sum(mafv[ov_flex] < 0.05, na.rm = TRUE)))
    cat(sprintf("  shared positions NOT in the overlap file: %s; their MAF < 0.05: %s; > 20%% missing: %s\n", format(sum(kf %in% kc & !ov_flex), big.mark = ","),
        format(sum(kf %in% kc & !ov_flex & mafv < 0.05, na.rm = TRUE), big.mark = ","), format(sum(kf %in% kc & !ov_flex & fx$miss > 0.2), big.mark = ",")))
  }
  for (qf in list.files(GENO, "UpdogQualityStats.*[.]csv$", full.names = TRUE)) {      # every version of the updog quality table found
    q <- fread(qf); if (!("snp" %in% names(q)) || is.null(mis_of(q))) { cat("  ", basename(qf), ": no snp / prop_mis columns\n"); next }
    okq <- pos_key(as.character(q$snp[!is.na(mis_of(q)) & mis_of(q) <= 0.05])); kq <- paste(okq$chrom, okq$pos)
    cat(sprintf("  %-62s %s markers | prop_mis <= 0.05: %s | of those shared with Capture-Seq: %s | overlap-file markers among them: %s of %s\n", basename(qf),
        format(nrow(q), big.mark = ","), format(length(kq), big.mark = ","), format(sum(kq %in% paste(ck$chrom, ck$pos)), big.mark = ","),
        format(sum(paste(ko0$chrom, ko0$pos) %in% kq), big.mark = ","), format(nrow(ko0), big.mark = ",")))
  }
  if (file.exists(f_ovl)) {
    O <- fread(f_ovl, select = 1:3); names(O) <- c("Marker", "Chrom", "Position"); ko <- pos_key(O$Marker)
    cat(sprintf("  positions of the 13,237 overlap-file markers that are in the Capture-Seq file: %d | in the Flex-Seq NOFILTER file: %d\n",
                sum(paste(ko$chrom, ko$pos) %in% paste(ck$chrom, ck$pos)), sum(paste(ko$chrom, ko$pos) %in% paste(fk$chrom, fk$pos))))
  }
  if (!is.null(flex_filtered)) {
    sh <- merge(ck, flex_filtered, by = c("chrom", "pos")); add("Shared: positions shared by the two platforms", REPORTED$shared_pos, uniqueN(sh[, .(chrom, pos)]))
  } else {
    sh <- sh_all
    add("Shared: positions shared by the two platforms", REPORTED$shared_pos, NA_real_,
        "needs the updog snp-quality file: shared with the unfiltered Flex file is larger, see above")
  }
  if (!is.null(vcf_keys)) {
    sh <- merge(sh, vcf_keys[, .(chrom = CHROM, pos = POS, REF, ALT)], by = c("chrom", "pos"), all.x = TRUE)
    sh[, cls := fifelse(is.na(a1) | is.na(REF), "unknown",
                 fifelse(a1 == REF & a2 == ALT, "same", fifelse(a1 == ALT & a2 == REF, "swapped", "different")))]
    print(table(sh$cls)); cat("  ('swapped' = same two alleles but reference/alternate reversed between platforms: the dosage would need 4 - d,\n   so they are dropped, not wrong. 'unknown' = alleles not in the marker name or the VCF.)\n")
    add("Shared: same reference and alternate alleles on both platforms", REPORTED$shared_same_alleles,
        if (is.null(flex_filtered)) NA_real_ else uniqueN(sh[cls == "same", .(chrom, pos)]), if (is.null(flex_filtered)) "needs the updog snp-quality file" else "unique positions; the 17 duplicated VCF positions would otherwise be counted twice")
  }
} else cat("  needs sections 2 and 3\n")

})

## =====================================================================
hdr("5. OVERLAP FILE, CONCORDANCE FILTER, DAPC MARKERS")
sec({
if (have(f_ovl)) {
  O <- fread(f_ovl, header = TRUE, check.names = FALSE, showProgress = FALSE, select = 1:3); names(O)[1:3] <- c("Marker", "Chrom", "Position")
  add("Shared: marker rows in the overlap file (without the PF markers)", REPORTED$shared_same_alleles, nrow(O),
      "the plusPF file used for GWAS adds extra marker rows, see below")
  cat(sprintf("  extra rows in the plusPF file that are not in the overlap file: %s\n", if (file.exists(f_ovl_pf)) paste(setdiff(fread(f_ovl_pf, select = 1)[[1]], O$Marker), collapse = ", ") else "(file not found)"))
}
ovf <- if (file.exists(f_ovl_pf)) f_ovl_pf else f_ovl
if (have(ovf)) {
  G <- fread(ovf, header = TRUE, check.names = FALSE, showProgress = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
  cat(sprintf("  %s: %s rows x %d sample columns | duplicated positions %d | non-Ra01-Ra07 rows %d\n", basename(ovf), format(nrow(G), big.mark = ","),
              ncol(G) - 3, sum(duplicated(G[, .(Chrom, Position)])), sum(!real_chr(G$Chrom))))
  ## alleles in the marker name must be two different bases
  kk <- pos_key(G$Marker); cat(sprintf("  markers with a valid A/C/G/T allele pair in the name: %d of %d\n", sum(!is.na(kk$a1) & !is.na(kk$a2) & kk$a1 != kk$a2), nrow(G)))
  density_report("Overlap markers", G$Chrom, G$Position)
  G <- G[Chrom %in% paste0("Ra0", 1:7)]; G <- G[!duplicated(paste(Chrom, Position))]
  mm_file <- NA_character_
  for (cf in unique(c(f_master, list.files(BASE, "^PHENO.*[.]xlsx$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)))) if (file.exists(cf) && is.na(mm_file)) {
    shs <- tryCatch(excel_sheets(cf), error = function(e) character(0))
    cat("  workbook", cf, "| sheets:", paste(shs, collapse = " | "), "\n")
    if (all(c("GWAS_Phenotypes", "Marker_Pairs") %in% shs)) mm_file <- cf
  }
  if (is.na(mm_file)) cat("  !! no PHENO workbook with the sheets GWAS_Phenotypes and Marker_Pairs was found under BASE.\n     Set  f_master <- \"path/to/the/workbook the GWAS script uses\"  at the top and rerun to check the concordance and DAPC rows.\n")
  if (!is.na(mm_file)) {
    tmp <- tempfile(fileext = ".xlsx"); file.copy(mm_file, tmp, overwrite = TRUE)
    rd <- function(s) as.data.table(read_excel(tmp, sheet = s, skip = 2, .name_repair = "minimal"))
    PH <- rd("GWAS_Phenotypes"); PR <- rd("Marker_Pairs"); PH[, Selection := trimws(as.character(Selection))]; PH <- PH[Selection != "APF_630T"]
    col_use <- trimws(as.character(PH[["Seq name (marker column used in GWAS)"]]))
    pa <- trimws(as.character(PR[["Marker column A (used in GWAS)"]])); pb <- trimws(as.character(PR[["Marker column B (same genotype, other sample)"]]))
    pr <- suppressWarnings(as.numeric(PR[["Concordance r"]])); pl <- list()
    for (i in seq_along(pa)) if (!is.na(pa[i]) && pa[i] %in% names(G) && pb[i] %in% names(G) && pa[i] != pb[i] && is.finite(pr[i]) && pr[i] >= PAIR_R_MIN && pr[i] <= PAIR_R_MAX) pl[[length(pl) + 1]] <- data.table(a = pa[i], b = pb[i])
    pairs <- unique(rbindlist(pl)); pairs <- pairs[!duplicated(paste(pmin(a, b), pmax(a, b)))]
    rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }
    ca <- pairs$a; cb <- pairs$b
    PA <- rnd(as.matrix(G[, ..ca])); PB <- rnd(as.matrix(G[, ..cb])); called <- !is.na(PA) & !is.na(PB)
    n_pairs <- rowSums(called); conc <- ifelse(n_pairs > 0, rowSums(PA == PB & called, na.rm = TRUE) / n_pairs, NA_real_)
    keep <- n_pairs >= MIN_PAIRS & !is.na(conc) & conc >= CONC_CUTOFF
    cat(sprintf("  duplicate genotype pairs used: %d | markers with >= %d pairs: %d | median concordance %.3f\n", nrow(pairs), MIN_PAIRS, sum(n_pairs >= MIN_PAIRS), median(conc, na.rm = TRUE)))
    cat("  concordance of the 13,237 markers: "); print(round(quantile(conc, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE), 3))
    add("After the cross-platform concordance filter (used for GWAS)", REPORTED$after_concordance, sum(keep))
    ## genotypes
    keepv <- tolower(as.character(PH[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes")
    for (i in which(keepv & col_use != PH$Selection & col_use %in% names(G))) set(G, j = PH$Selection[i], value = G[[col_use[i]]])
    samples <- intersect(PH$Selection[keepv], names(G))
    add("Genotypes used (one entry each)", REPORTED$ovl_samples, length(samples))
    Mall <- rnd(as.matrix(G[, ..samples])); fa <- rowMeans(Mall, na.rm = TRUE) / 4; ma <- rowMeans(is.na(Mall))
    el <- is.finite(fa) & fa >= 0.05 & fa <= 0.95 & ma <= 0.10 & apply(Mall, 1, function(v) isTRUE(sd(v, na.rm = TRUE) > 0))
    inO <- if (exists("O")) G$Marker %in% O$Marker else rep(TRUE, nrow(G))
    add("Eligible for PCA/DAPC BEFORE the concordance filter (MAF >= 0.05, <= 10% missing)", REPORTED$dapc_before, sum(el & inO),
        sprintf("%d if the PF-locus markers added in the plusPF file are counted", sum(el)))
    add("Eligible for PCA/DAPC AFTER the concordance filter", REPORTED$dapc_after, sum(el & keep))
    cat(sprintf("  of the %s concordant markers: MAF < 0.05 %d | > 10%% missing %d | monomorphic %d\n", format(sum(keep), big.mark = ","),
        sum(keep & is.finite(fa) & pmin(fa, 1 - fa) < 0.05), sum(keep & ma > 0.10), sum(keep & apply(Mall, 1, function(v) isTRUE(sd(v, na.rm = TRUE) == 0)))))
    density_report("Markers kept for GWAS (concordant)", G$Chrom[keep], G$Position[keep])
    cat("  markers per chromosome (concordant set): "); print(table(G$Chrom[keep]))
  }
}

})

## =====================================================================
hdr("SUMMARY: Table S1, reported vs recomputed")
OUT <- rbindlist(RES); print(OUT[, .(Item, Reported, Recomputed, Status)], nrows = 200)
fwrite(OUT, file.path(BASE, "CH2_TableS1_check_results.csv"))
cat("\nWrote", file.path(BASE, "CH2_TableS1_check_results.csv"), "\n")
cat(sprintf("%d OK | %d DIFFERENT | %d NOT CHECKED\n", sum(OUT$Status == "OK"), sum(OUT$Status == "DIFFERENT"), sum(OUT$Status == "NOT CHECKED")))
