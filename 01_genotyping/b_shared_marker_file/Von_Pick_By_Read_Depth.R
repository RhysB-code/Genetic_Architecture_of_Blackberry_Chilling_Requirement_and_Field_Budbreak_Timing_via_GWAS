# =============================================================================
# Von has two entries (CaptureSeq and FlexSeq).  Margaret: keep the one with HIGHER READ DEPTH.
# This reads the per-sample depth (FORMAT/DP) of the Von columns from each platform's VCF and prints which to keep.
# Set the two VCF paths below (the FlexSeq one was MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf; the CaptureSeq VCF is the file you
# used for the CaptureSeq genotype calls). Plain .vcf only (gunzip a .vcf.gz first). Prints to the console. Not run by the author.
# =============================================================================
suppressPackageStartupMessages(library(data.table))
work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
VCFS <- c(FlexSeq    = file.path(work_dir, "MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf"),
          CaptureSeq = file.path(work_dir, "PUT_THE_CAPTURESEQ_VCF_NAME_HERE.vcf"))
SAMPLE_PATTERN <- "^Von$|^Von_|_Von$"                                    # used on the VCF sample names
NAME_MAP <- file.path(work_dir, "raw_vcf_missingness_with_genotype_names.csv")  # Sample -> Genotype_Name (FlexSeq plate IDs); optional
find_file <- function(f) { if (file.exists(f)) return(f); h <- list.files(work_dir, paste0("^", basename(f), "$"), recursive = TRUE, full.names = TRUE); if (length(h)) h[1] else NA_character_ }
nm <- if (file.exists(NAME_MAP)) fread(NAME_MAP) else NULL
res <- list()
for (pl in names(VCFS)) {
  f <- find_file(VCFS[[pl]]); if (is.na(f)) { cat(pl, ": VCF not found (", VCFS[[pl]], ") -- edit VCFS\n"); next }
  con <- file(f, "r"); hdr <- NULL
  repeat { l <- readLines(con, 1); if (!length(l)) break; if (startsWith(l, "#CHROM")) { hdr <- strsplit(l, "\t")[[1]]; break } }
  smp <- hdr[-(1:9)]
  lab <- smp; if (!is.null(nm)) { m <- match(smp, nm$Sample); lab <- ifelse(is.na(m), smp, nm$Genotype_Name[m]) }
  cols <- which(grepl(SAMPLE_PATTERN, lab, ignore.case = TRUE)); cat(pl, ": Von-like samples:", paste(lab[cols], collapse = ", "), "\n")
  if (!length(cols)) { close(con); next }
  tot <- numeric(length(cols)); ngt <- numeric(length(cols)); nn <- 0L; d10 <- numeric(length(cols)); nmiss <- numeric(length(cols))
  repeat {
    ch <- readLines(con, 20000); if (!length(ch)) break
    sp <- strsplit(ch, "\t", fixed = TRUE)
    for (r in sp) {
      fm <- strsplit(r[9], ":", fixed = TRUE)[[1]]; ip <- match("DP", fm); if (is.na(ip)) next
      nn <- nn + 1L
      for (j in seq_along(cols)) {
        v <- strsplit(r[9 + cols[j]], ":", fixed = TRUE)[[1]]
        dp <- suppressWarnings(as.numeric(v[ip]))
        if (is.na(dp)) { nmiss[j] <- nmiss[j] + 1; next }
        tot[j] <- tot[j] + dp; ngt[j] <- ngt[j] + 1; d10[j] <- d10[j] + (dp >= 10)
      }
    }
  }
  close(con)
  res[[pl]] <- data.table(Platform = pl, Sample = smp[cols], Label = lab[cols], Markers_read = nn,
                          MeanDP_where_called = round(tot / pmax(ngt, 1), 2), MeanDP_all_sites = round(tot / nn, 2),
                          Pct_sites_DP_ge_10 = round(100 * d10 / nn, 1), Pct_sites_no_DP = round(100 * nmiss / nn, 1))
}
out <- rbindlist(res, fill = TRUE); cat("\nVon read depth by platform:\n"); print(out)
if (nrow(out) >= 2) { best <- out[which.max(MeanDP_all_sites)]; cat("\nHigher mean read depth (all sites):", best$Platform, "-> set  VON_KEEP <- \"", best$Platform, "\"  in LowChill_Cleaned_BLUEs_v2.R\n", sep = "") }
fwrite(out, file.path(work_dir, "Von_read_depth_by_platform.csv"))
