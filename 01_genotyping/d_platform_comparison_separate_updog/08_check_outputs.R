# 08_check_outputs.R
# Recomputes the headline numbers straight from the pipeline outputs and compares them with the values
# reported for the 2026 Arkansas dataset (CaptureSeq ARK_133903 + FlexSeq ARK_133905). For a new dataset the
# "expected" values will differ: read the "got" column, and edit the expected numbers below if you want PASS/DIFF.
# Also maps markers per 1 Mb on Ra01 and explains shared-position SNPs that were left out of the shared list.
# Run from the folder that holds the outputs:   Rscript 08_check_outputs.R 2>&1 | tee check_outputs_log.txt
# Each line says PASS, DIFF (differs from the expected value) or MISSING.

suppressMessages(library(data.table))

nfail <- 0
say  <- function(...) cat(sprintf(...), "\n", sep = "")
head_ <- function(x) cat("\n==== ", x, " ", strrep("=", max(3, 60 - nchar(x))), "\n", sep = "")
chk <- function(label, got, want, tol = 0) {
  ok <- !is.null(got) && length(got) == 1 && !is.na(got) && abs(got - want) <= tol
  if (!ok) nfail <<- nfail + 1
  say("%-5s %-52s got %-10s expected %s", if (ok) "PASS" else "DIFF", label,
      format(got, big.mark = ","), format(want, big.mark = ","))
}
pick <- function(...) { for (f in c(...)) if (file.exists(f)) return(f); NULL }

# Columns that are marker info, not samples (any capitalisation)
META <- c("snp","marker","chrom","chr","position","pos","ref","alt")
is_meta <- function(h) tolower(h) %in% META
find_col <- function(h, pats) { for (p in pats) { i <- grep(p, h, ignore.case = TRUE); if (length(i)) return(h[i[1]]) }; NULL }
# Build a chrom:pos key for each row
make_key <- function(d) {
  h <- names(d); cc <- find_col(h, c("^chrom$","^chr$","^chrom")); pc <- find_col(h, c("^pos$","^position$","^pos"))
  if (!is.null(cc) && !is.null(pc)) return(paste0(d[[cc]], ":", as.numeric(d[[pc]])))
  sc <- find_col(h, c("^snp$","^marker$")); if (is.null(sc)) sc <- h[1]
  as.character(d[[sc]])
}
sample_cols <- function(f) { h <- names(fread(f, nrows = 0)); h[!is_meta(h)] }
read_pm <- function(f, cols = NULL) {
  hdr <- names(fread(f, nrows = 0)); meta <- hdr[is_meta(hdr)]
  samp <- hdr[!is_meta(hdr)]; if (!is.null(cols)) samp <- intersect(samp, cols)
  d <- fread(f, select = c(meta, samp))
  list(snp = make_key(d), samples = samp, m = as.matrix(d[, ..samp]))
}
chrom_of <- function(s) sub(":[^:]*$", "", s)
pos_of   <- function(s) as.numeric(sub(".*:", "", s))
main7    <- function(s) grepl("^Ra0[1-7]$", chrom_of(s))

# ---------------------------------------------------------------- files
head_("1. Files to attach")
attach_files <- c("Fig_marker_density_100kb.png", "Fig_platform_concordance.png",
                  "Platform_dosage_differences.xlsx", "Shared_SNPs_paired_genotypes_dosages.csv",
                  "TableS1_sequencing_columns.csv")
for (f in attach_files) {
  if (file.exists(f)) say("PASS  %-45s %8.1f KB  %s", f, file.size(f) / 1024, format(file.mtime(f), "%b %d %H:%M"))
  else { nfail <- nfail + 1; say("MISSING %s", f) }
}
cap_f  <- pick("captureseq_postmean.csv.gz", "captureseq_postmean.csv")
flex_f <- pick("flexseq_postmean.csv.gz", "flexseq_postmean.csv")
if (is.null(cap_f) || is.null(flex_f)) stop("Can't find captureseq_postmean / flexseq_postmean in this folder")
say("Using %s and %s", cap_f, flex_f)

# ---------------------------------------------------------------- samples
head_("2. Samples")
cap_s  <- sample_cols(cap_f)
flex_s <- sample_cols(flex_f)
say("Info (non-sample) columns: CaptureSeq %s | FlexSeq %s",
    paste(names(fread(cap_f, nrows = 0))[is_meta(names(fread(cap_f, nrows = 0)))], collapse = ","),
    paste(names(fread(flex_f, nrows = 0))[is_meta(names(fread(flex_f, nrows = 0)))], collapse = ","))
chk("CaptureSeq samples kept", length(cap_s), 619)

del <- if (file.exists("captureseq_delete_samples.txt")) trimws(readLines("captureseq_delete_samples.txt")) else NULL
del <- del[nzchar(del)]
if (!is.null(del)) {
  chk("Delete list length", length(del), 124)
  chk("Delete-list names still in CaptureSeq", sum(del %in% cap_s), 0)
} else say("MISSING captureseq_delete_samples.txt (skipped)")

orus_new <- c("Celestial", "Twilight", "Thunderhead")
chk("ORUS new names present (of 3)", sum(orus_new %in% cap_s | orus_new %in% flex_s), 3)
old_orus <- grep("4670|4370|4999", c(cap_s, flex_s), value = TRUE)
chk("Old ORUS codes left (4670/4370/4999)", length(old_orus), 0)
if (length(old_orus)) say("      -> %s", paste(old_orus, collapse = ", "))
left_codes <- grep("^ARK_1339", c(cap_s, flex_s), value = TRUE)
chk("Unrenamed plate codes left", length(left_codes), 0)

pairs <- intersect(cap_s, flex_s)
chk("Genotypes on both platforms", length(pairs), 28)
say("      %s", paste(sort(pairs), collapse = ", "))
for (g in c("Immaculate", "A_2491T", "A-2491T")) if (g %in% flex_s) say("NOTE  %s IS in FlexSeq (expected dropped)", g)
for (g in c("A_2948T", "APF_409T", "Baby_Cakes", "A_2789TN", "A_2791TN"))
  say("%-5s %s in pairs", if (g %in% pairs) "PASS" else "CHECK", g)

head_("3. Suspected duplicates (Margaret's delete list)")
for (g in c("A_2854T", "A_2860T", "APF_705T", "A_2904T"))
  say("%-5s %-9s removed from CaptureSeq", if (!g %in% cap_s) "PASS" else "DIFF", g)
for (g in c("A_2876T", "A_2825T", "APF_664T", "APF_636T"))
  say("%-5s %-9s kept in CaptureSeq", if (g %in% cap_s) "PASS" else "CHECK", g)
dup_in_pairs <- intersect(pairs, c("A_2854T","A_2860T","APF_705T","A_2904T","A_2876T","A_2825T","APF_664T","APF_636T"))
chk("Duplicate-list genotypes among the 28 pairs", length(dup_in_pairs), 0)

# ---------------------------------------------------------------- markers
head_("4. Markers passing filters")
cap  <- read_pm(cap_f,  cols = pairs)
flex <- read_pm(flex_f, cols = pairs)
chk("CaptureSeq total", length(cap$snp), 125491)
chk("CaptureSeq on Ra01-Ra07", sum(main7(cap$snp)), 124608)
chk("FlexSeq total ", length(flex$snp), 87327)
chk("FlexSeq on Ra01-Ra07", sum(main7(flex$snp)), 86512)
say("      unique positions: CaptureSeq %s, FlexSeq %s", format(uniqueN(cap$snp), big.mark=","), format(uniqueN(flex$snp), big.mark=","))
shared_pos <- intersect(cap$snp, flex$snp)
say("INFO  Shared by position only (chrom:pos)               %s (Ra01-Ra07: %s)",
    format(length(shared_pos), big.mark=","), format(sum(main7(shared_pos)), big.mark=","))
shared <- shared_pos
if (file.exists("Shared_SNPs_list.csv")) {
  sl <- fread("Shared_SNPs_list.csv")
  say("      Shared_SNPs_list.csv columns: %s", paste(names(sl), collapse = ", "))
  sl_key <- make_key(sl)
  chk("Shared total (Shared_SNPs_list.csv, used in all outputs)", length(sl_key), 13641)
  chk("Shared on Ra01-Ra07 (list)", sum(main7(sl_key)), 13601)
  chk("List SNPs found in both dosage files", sum(sl_key %in% cap$snp & sl_key %in% flex$snp), 13641)
  extra <- setdiff(shared_pos, sl_key)
  say("\nSame position but NOT in the shared list: %d", length(extra))
  if (length(extra)) {
    al <- function(f) { if (!file.exists(f)) return(NULL); a <- fread(f, select = 1:4); setnames(a, c("chrom","pos","ref","alt")); a[, key := paste0(chrom, ":", as.numeric(pos))]; a[key %in% extra] }
    ca <- al("captureseq.AD.tsv"); fa <- al("flexseq_alleles_AD.tsv")
    if (!is.null(ca) && !is.null(fa)) {
      mm <- merge(ca[, .(key, cap_ref = ref, cap_alt = alt)], fa[, .(key, flex_ref = ref, flex_alt = alt)], by = "key", all = TRUE)
      mm[, why := fifelse(cap_ref == flex_alt & cap_alt == flex_ref, "REF/ALT swapped",
                  fifelse(cap_ref == flex_ref & cap_alt != flex_alt, "different ALT allele",
                  fifelse(cap_ref != flex_ref, "different REF", "same alleles (?)")))]
      print(mm[, .N, by = why])
      say("First 10:"); print(head(mm, 10))
      fwrite(mm, "shared_position_not_in_list.csv"); say("      full list written to shared_position_not_in_list.csv")
    }
  }
  shared <- intersect(sl_key, intersect(cap$snp, flex$snp))
  say("\nAgreement below uses the %s SNPs in Shared_SNPs_list.csv (what the outputs use).", format(length(shared), big.mark=","))
}
pairs <- setdiff(pairs, names(fread(cap_f, nrows = 0))[is_meta(names(fread(cap_f, nrows = 0)))])

# ---------------------------------------------------------------- agreement
head_("5. Dosage agreement, 28 pairs x shared SNPs")
CP <- cap$m[match(shared, cap$snp), pairs, drop = FALSE]
FP <- flex$m[match(shared, flex$snp), pairs, drop = FALSE]
D  <- abs(CP - FP)
pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)
ms  <- rowMeans(D, na.rm = TRUE)
chk("Per SNP mean diff  <0.1 (%)", pct(ms < 0.1), 65.3, 0.05)
chk("Per SNP mean diff  <0.5 (%)", pct(ms < 0.5), 97.7, 0.05)
chk("Per SNP mean diff  <1   (%)", pct(ms < 1),   99.5, 0.05)
chk("Per SNP mean diff  >=1  (n SNPs)", sum(ms >= 1, na.rm = TRUE), 70)
chk("Per call |diff| <0.5 (%)", pct(D < 0.5), 91.7, 0.05)
CG <- round(CP); FG <- round(FP)
ok <- !is.na(CG) & !is.na(FG)
chk("Discrete calls compared", sum(ok), 377590)
chk("Discrete exact match (%)", round(100 * mean(CG[ok] == FG[ok]), 1), 91.6, 0.05)
chk("Discrete within one dosage (%)", round(100 * mean(abs(CG[ok] - FG[ok]) <= 1), 1), 99.2, 0.05)
say("\n5x5 table (rows CaptureSeq, cols FlexSeq):")
print(table(CaptureSeq = CG[ok], FlexSeq = FG[ok]))

pg <- sort(round(100 * colMeans(D < 0.5, na.rm = TRUE), 1))
chk("Lowest genotype agreement (%)", unname(pg[1]), 78.8, 0.05)
chk("Highest genotype agreement (%)", unname(pg[length(pg)]), 96.2, 0.05)
say("%-5s lowest genotype is %s (expected Osage)", if (names(pg)[1] == "Osage") "PASS" else "DIFF", names(pg)[1])
say("      bottom 4: %s", paste(sprintf("%s %.1f", names(pg)[1:4], pg[1:4]), collapse = "; "))
say("      top: %s %.1f", names(pg)[length(pg)], pg[length(pg)])

if (file.exists("Shared_SNPs_paired_genotypes_dosages.csv")) {
  sd <- fread("Shared_SNPs_paired_genotypes_dosages.csv", nrows = 5)
  say("\nShared_SNPs_paired_genotypes_dosages.csv: %d columns; first: %s",
      ncol(sd), paste(head(names(sd), 6), collapse = ", "))
  say("      rows: %s (expect 13,641)", format(nrow(fread("Shared_SNPs_paired_genotypes_dosages.csv", select = 1L)), big.mark = ","))
}

# ---------------------------------------------------------------- spreadsheet
head_("6. Platform_dosage_differences.xlsx")
if (requireNamespace("readxl", quietly = TRUE) && file.exists("Platform_dosage_differences.xlsx")) {
  sh <- readxl::excel_sheets("Platform_dosage_differences.xlsx"); say("Sheets: %s", paste(sh, collapse = ", "))
  for (s in c("README", "Per_SNP", "Per_genotype", "Agreement", "Discrete_5x5"))
    say("%-5s sheet %s", if (s %in% sh) "PASS" else "MISSING", s)
  if ("Per_SNP" %in% sh) {
    ps <- readxl::read_excel("Platform_dosage_differences.xlsx", "Per_SNP")
    chk("Per_SNP rows", nrow(ps), 13641)
    say("      first row starts: %s   last row starts: %s", ps[[1]][1], ps[[1]][nrow(ps)])
    say("      NOTE: 03_compare_platforms.R sorts scaffolds before Ra01; re-sort Per_SNP (Ra01-Ra07 first) before sharing.")
  }
} else say("readxl not available or file missing: open the xlsx by hand and check the 5 sheets")

# ---------------------------------------------------------------- depth
head_("7. Read depth (Table S1 columns)")
if (file.exists("TableS1_sequencing_columns.csv")) {
  t1 <- fread("TableS1_sequencing_columns.csv")
  chk("Table S1 rows (619 + 210 - 28)", nrow(t1), 801)
  say("Columns: %s", paste(names(t1), collapse = ", "))
  for (cc in grep("depth|reads", names(t1), ignore.case = TRUE, value = TRUE)) {
    x <- suppressWarnings(as.numeric(t1[[cc]]))
    say("      %-35s n=%4d  median=%8.1f  mean=%8.1f  NA=%d", cc, sum(!is.na(x)),
        median(x, na.rm = TRUE), mean(x, na.rm = TRUE), sum(is.na(x)))
  }
  say("2026 dataset: CaptureSeq median 235x, FlexSeq median 415x; total reads blank until 06_count_fastq_reads.sh is run")
}

# ---------------------------------------------------------------- Ra01 hole
head_("8. Ra01 hole: markers per 1 Mb bin")
bins <- function(s) { s <- s[chrom_of(s) == "Ra01"]; tabulate(floor(pos_of(s) / 1e6) + 1, nbins = 33) }
hb <- rbind(CaptureSeq = bins(cap$snp), FlexSeq = bins(flex$snp), Shared = bins(shared), SamePos = bins(shared_pos))
colnames(hb) <- paste0(0:32)
print(hb)
z <- which(colnames(hb) %in% as.character(20:32))
say("\nRa01 20-32 Mb:  CaptureSeq %d   FlexSeq %d   Shared %d",
    sum(hb["CaptureSeq", z]), sum(hb["FlexSeq", z]), sum(hb["Shared", z]))
say("Ra01  0-20 Mb:  CaptureSeq %d   FlexSeq %d   Shared %d",
    sum(hb["CaptureSeq", -z]), sum(hb["FlexSeq", -z]), sum(hb["Shared", -z]))
if (file.exists("captureseq.AD.tsv")) {
  raw <- fread(cmd = "awk -F'\\t' '$1==\"Ra01\" {print $2}' captureseq.AD.tsv", header = FALSE)$V1
  say("Raw CaptureSeq biallelic SNPs on Ra01 20-32 Mb (before UpDog filters): %d of %d on Ra01",
      sum(raw >= 20e6), length(raw))
  say("  -> if this is also near 0, the gap is in the CaptureSeq data itself, not caused by our filters")
}

head_("SUMMARY")
say(if (nfail == 0) "Everything matches the expected values." else
    sprintf("%d item(s) differ from the expected values or are missing (expected for a new dataset).", nfail))
