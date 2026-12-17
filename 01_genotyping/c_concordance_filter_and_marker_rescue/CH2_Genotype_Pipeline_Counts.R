## =====================================================================================================
## CH2_Genotype_Pipeline_Counts.R   -- prints every number needed for the genotyping Methods (reads files, writes NOTHING)
## Rebuilds the counts at each step from the vendor VCF to the GWAS marker file, then describes the final files.
## Run:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Genotype_Pipeline_Counts.R")  and paste everything between COPY FROM HERE and END.
## The VCF section reads a large file (about 1-3 minutes). Set DO_VCF <- FALSE to skip it.
## =====================================================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
f_vcf     <- file.path(work_dir, "MAF0.2_DP10_Corrected_ARK_133905_SNPs.vcf")
f_flex    <- file.path(work_dir, "FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv")
f_capture <- file.path(work_dir, "captureseq2025_Freebayes_updog_postmean_filtered.csv")
f_overlap <- file.path(work_dir, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
f_lgc     <- file.path(work_dir, "LGC_ARK_133905_Summary_Sheet.csv")
f_master  <- file.path(work_dir, "PHENO_MasterSheet_AllRuns.xlsx")
DO_VCF <- TRUE
EXCLUDED <- c("ARK_133905_P001_WA03","ARK_133905_P002_WA03","ARK_133905_P001_WG08","ARK_133905_P001_WB09","ARK_133905_P001_WD12","ARK_133905_P002_WC11","ARK_133905_P001_WF11",
              "ARK_133905_P002_WF03","ARK_133905_P002_WE10","ARK_133905_P003_WA03","ARK_133905_P002_WF07","ARK_133905_P001_WD03","ARK_133905_P003_WC03","ARK_133905_P001_WC01",
              "ARK_133905_P003_WC11","ARK_133905_P001_WB01","ARK_133905_P002_WH12","ARK_133905_P001_WG11","ARK_133905_P001_WC06","ARK_133905_P002_WD02")   # the 20 samples removed before updog
OUT <- character(); say <- function(...) { l <- paste0(...); OUT <<- c(OUT, l); cat(l, "\n", sep = "") }
chr_tab <- function(ch) { t <- table(ch); paste(names(t), t, sep = "=", collapse = ", ") }
exists_or_note <- function(f) { if (file.exists(f)) TRUE else { say("  FILE NOT FOUND: ", f); FALSE } }
cat("\n############ COPY FROM HERE ############\n")

## ---------- A. vendor VCF -> the steps run on the HPC ----------
say("== A. VENDOR VCF (diploid Freebayes calls, filtered by LGC to depth >= 10 and MAF >= 0.2) ==")
if (DO_VCF && exists_or_note(f_vcf)) {
  con <- file(f_vcf, "r"); nh <- 0L; repeat { l <- readLines(con, 1); if (!length(l)) stop("no #CHROM line"); nh <- nh + 1L; if (startsWith(l, "#CHROM")) break }; close(con)
  V <- fread(f_vcf, skip = nh - 1L, header = TRUE, colClasses = "character", sep = "\t", showProgress = FALSE); setnames(V, 1, "CHROM")
  smp <- names(V)[-(1:9)]; say("SNPs in the VCF: ", nrow(V), " | samples: ", length(smp), " | chromosomes/scaffolds: ", uniqueN(V$CHROM))
  gt_called <- function(x) !(substr(x, 1, 1) == ".")                                  # GT field is first; './.' = missing
  step3 <- !grepl(",", V$ALT, fixed = TRUE)                                           # biallelic
  fm <- strsplit(V$FORMAT[1], ":", fixed = TRUE)[[1]]; iAD <- match("AD", fm); iDP <- match("DP", fm)
  say("FORMAT of the first site: ", V$FORMAT[1], " (AD field position ", iAD, ")")
  GT <- sapply(smp, function(s) gt_called(V[[s]])); if (!is.matrix(GT)) GT <- matrix(GT, nrow = nrow(V))
  called_frac <- rowMeans(GT)
  keep3 <- step3 & called_frac >= 0.2                                                  # VCFtools --max-alleles 2 --max-missing 0.2 (keeps sites called in >= 20% of samples)
  say("After biallelic filter: ", sum(step3), " | after biallelic + called in >= 20% of samples (VCFtools --max-missing 0.2): ", sum(keep3), "   [the HPC run reported 143,704]")
  ad_na <- function(s) { x <- V[[s]]; ad <- if (is.na(iAD)) rep(".", length(x)) else sub(paste0("^([^:]*:){", iAD - 1, "}([^:]*).*$"), "\\2", x); ad == "." | ad == "" | !grepl(",", ad, fixed = TRUE) | grepl(".", ad, fixed = TRUE) }
  NA_AD <- sapply(smp, ad_na); if (!is.matrix(NA_AD)) NA_AD <- matrix(NA_AD, nrow = nrow(V)); rownames(NA_AD) <- NULL
  miss_s <- colMeans(NA_AD[keep3, , drop = FALSE])
  say("Samples with more than 20% missing allele-depth calls among the ", sum(keep3), " sites: ", sum(miss_s > 0.2), " (the run excluded ", length(EXCLUDED), " named samples)")
  say("   of the ", length(EXCLUDED), " excluded names, found in the VCF: ", sum(EXCLUDED %in% smp), " | also > 20% missing here: ", sum(EXCLUDED %in% smp & miss_s[match(EXCLUDED, smp)] > 0.2, na.rm = TRUE))
  if (any(EXCLUDED %in% smp)) say("   missing % range among the excluded samples: ", paste(round(range(100 * miss_s[match(EXCLUDED[EXCLUDED %in% smp], smp)]), 1), collapse = " to "), "; the next-worst retained sample: ", round(100 * max(miss_s[!(smp %in% EXCLUDED)]), 1), "%")
  ret <- !(smp %in% EXCLUDED); say("Samples retained after excluding the ", length(EXCLUDED), ": ", sum(ret))
  obs <- rowMeans(!NA_AD[, ret, drop = FALSE]); keep5 <- keep3 & obs >= 0.8
  say("Markers with allele depth in >= 80% of the retained samples (the R 80% observation filter): ", sum(keep5), "   [the earlier 230-sample run reported 134,585]")
  say("   chromosome counts of those markers: ", chr_tab(V$CHROM[keep5]))
  rm(V, GT, NA_AD); invisible(gc())
} else say("(skipped)")

## ---------- B. the final dosage files ----------
describe <- function(f, label) {
  say("\n== ", label, " ==")
  if (!exists_or_note(f)) return(invisible(NULL))
  D <- fread(f, header = TRUE, check.names = FALSE); nm <- names(D); chrc <- grep("^chrom", nm, ignore.case = TRUE, value = TRUE)[1]; if (is.na(chrc)) chrc <- nm[2]
  pc <- grep("^pos", nm, ignore.case = TRUE, value = TRUE)[1]; sm <- setdiff(nm, c(nm[1], chrc, pc)); X <- as.matrix(D[, ..sm]); storage.mode(X) <- "numeric"
  say("markers: ", nrow(D), " | samples: ", length(sm), " | % missing calls: ", round(100 * mean(is.na(X)), 2), " | dosage range: ", paste(round(range(X, na.rm = TRUE), 2), collapse = " to "),
      " | non-integer values: ", round(100 * mean(abs(X - round(X)) > 1e-6, na.rm = TRUE), 1), "%")
  say("markers on Ra01-Ra07: ", sum(D[[chrc]] %in% paste0("Ra0", 1:7)), " | on other scaffolds: ", sum(!(D[[chrc]] %in% paste0("Ra0", 1:7))), " | per chromosome: ", chr_tab(D[[chrc]][D[[chrc]] %in% paste0("Ra0", 1:7)]))
  say("first marker ID: ", D[[1]][1], " | duplicated chrom:position: ", sum(duplicated(paste(D[[chrc]], D[[pc]]))))
  say("sample column names (first 6): ", paste(head(sm, 6), collapse = ", "))
  invisible(list(markers = D[[1]], chrom = D[[chrc]], pos = D[[pc]], samples = sm))
}
FL <- describe(f_flex, "B1. Flex-Seq dosage file (updog posterior means)")
CP <- describe(f_capture, "B2. Capture-Seq dosage file (updog posterior means)")
OV <- describe(f_overlap, "B3. Shared-marker (overlap) file used in the GWAS")
if (!is.null(FL) && !is.null(CP)) {
  kf <- paste(FL$chrom, FL$pos); kc <- paste(CP$chrom, CP$pos)
  say("\n== B4. How the platforms were matched ==")
  say("markers with the same chromosome:position in both files: ", length(intersect(kf, kc)), " | with the identical marker ID (chrom:pos_ref/alt): ", length(intersect(FL$markers, CP$markers)))
  if (!is.null(OV)) { ko <- paste(OV$chrom, OV$pos); say("overlap file markers: ", length(ko), " | of these present in the Flex-Seq file by position: ", sum(ko %in% kf), " | in the Capture-Seq file by position: ", sum(ko %in% kc)) }
}

## ---------- C. LGC sample sheet and master sheet: genotypes and platforms ----------
say("\n== C. SAMPLES AND PLATFORMS ==")
if (exists_or_note(f_lgc)) { L <- fread(f_lgc); say("LGC summary sheet: ", nrow(L), " rows | columns: ", paste(names(L), collapse = " | ")) }
if (exists_or_note(f_master)) {
  mp <- as.data.table(read_excel(f_master, sheet = "Marker_Column_Map", skip = 2, .name_repair = "minimal")); pf <- trimws(as.character(mp[["Platform of that column"]]))
  kp <- tolower(as.character(mp[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes")
  say("Marker_Column_Map rows: ", nrow(mp), " | kept as one entry per genotype: ", sum(kp), " | by platform of the column used: ", chr_tab(pf[kp]))
  say("duplicate clone names dropped: ", sum(!kp), " (", paste(mp$Selection[!kp], collapse = ", "), ")")
  if (!is.null(OV)) { ov_s <- OV$samples; say("overlap file sample columns: ", length(ov_s), " | of these named in the map as Flex-Seq columns: ", sum(ov_s %in% mp[["Seq name (marker column used in GWAS)"]][pf == "FlexSeq"])) }
}
cat("\n############ END ############\n")
