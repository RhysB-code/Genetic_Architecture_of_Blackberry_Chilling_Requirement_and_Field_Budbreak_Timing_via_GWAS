# ============================================================
# BUILD FINAL MERGED GENOTYPE FILE
# Only the markers shared between CaptureSeq (Freebayes-based,
# filtered) and FlexSeq (v2, 20 samples excluded, renamed) --
# the 13,301 overlapping markers (15.2%).
# ============================================================

library(data.table)

cap_file  <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/captureseq2025_updog_postmean_filtered.csv"
flex_file <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/FlexSeq_2026_ARK133905_TetraploidPostmean_GWASready_v2_excl20_RENAMED.csv"
out_dir   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"

cap  <- fread(file = cap_file,  header = TRUE, check.names = FALSE)
flex <- fread(file = flex_file, header = TRUE, check.names = FALSE)

cat("Loaded CaptureSeq:", nrow(cap), "markers x", ncol(cap) - 3, "samples\n")
cat("Loaded FlexSeq:   ", nrow(flex), "markers x", ncol(flex) - 3, "samples\n\n")

cap_key  <- paste0(cap$Chrom, ":", cap$Position)
flex_key <- paste0(flex$Chrom, ":", flex$Position)

# ---- Dedupe any repeated positions within each file first ----
cap_dedup   <- cap[!duplicated(cap_key), ];   cap_key   <- cap_key[!duplicated(cap_key)]
flex_dedup  <- flex[!duplicated(flex_key), ]; flex_key  <- flex_key[!duplicated(flex_key)]

shared_positions <- intersect(cap_key, flex_key)
cat("Shared marker positions:", length(shared_positions), "\n\n")

# ---- Confirm allele consistency at every shared position --
#      exclude any genuine mismatches (not just swaps) before merging ----
cap_shared  <- cap_dedup[cap_key %in% shared_positions, ]
flex_shared <- flex_dedup[flex_key %in% shared_positions, ]
cap_shared_key  <- paste0(cap_shared$Chrom, ":", cap_shared$Position)
flex_shared_key <- paste0(flex_shared$Chrom, ":", flex_shared$Position)

cap_alleles  <- regmatches(cap_shared$Marker,  regexpr("[ACGTNacgtn]+/[ACGTNacgtn]+$", cap_shared$Marker))
flex_alleles <- regmatches(flex_shared$Marker, regexpr("[ACGTNacgtn]+/[ACGTNacgtn]+$", flex_shared$Marker))

allele_check <- merge(
  data.frame(key = cap_shared_key,  alleles_cap  = toupper(cap_alleles),  stringsAsFactors = FALSE),
  data.frame(key = flex_shared_key, alleles_flex = toupper(flex_alleles), stringsAsFactors = FALSE),
  by = "key"
)
good_keys <- allele_check$key[allele_check$alleles_cap == allele_check$alleles_flex]
cat("Markers with matching alleles (usable):", length(good_keys), "of", length(shared_positions), "\n\n")

# ---- Subset both files to the good, shared markers, in the SAME order ----
cap_final  <- cap_shared[cap_shared_key %in% good_keys, ]
cap_final  <- cap_final[match(good_keys, paste0(cap_final$Chrom, ":", cap_final$Position)), ]

flex_final <- flex_shared[flex_shared_key %in% good_keys, ]
flex_final <- flex_final[match(good_keys, paste0(flex_final$Chrom, ":", flex_final$Position)), ]

stopifnot(identical(paste0(cap_final$Chrom, ":", cap_final$Position),
                     paste0(flex_final$Chrom, ":", flex_final$Position)))
cat("[OK] Marker order confirmed identical between both subsets.\n\n")

# ---- Combine sample columns side by side, tagging any duplicate
#      genotype names (present in both datasets) to avoid collisions ----
cap_sample_cols  <- setdiff(colnames(cap_final),  c("Marker", "Chrom", "Position"))
flex_sample_cols <- setdiff(colnames(flex_final), c("Marker", "Chrom", "Position"))

dupe_names <- intersect(cap_sample_cols, flex_sample_cols)
if (length(dupe_names) > 0) {
  cat("NOTE:", length(dupe_names), "genotype(s) appear in BOTH datasets:\n")
  print(dupe_names)
  cat("FlexSeq's version will be suffixed '_FLEX' to avoid a column collision.\n\n")
  flex_sample_cols_renamed <- ifelse(flex_sample_cols %in% dupe_names,
                                       paste0(flex_sample_cols, "_FLEX"),
                                       flex_sample_cols)
  setnames(flex_final, old = flex_sample_cols, new = flex_sample_cols_renamed)
  flex_sample_cols <- flex_sample_cols_renamed
}

merged <- cbind(
  cap_final[, c("Marker", "Chrom", "Position")],
  cap_final[, ..cap_sample_cols],
  flex_final[, ..flex_sample_cols]
)

cat("========================================\n")
cat("FINAL MERGED FILE\n")
cat("========================================\n")
cat("Markers:", nrow(merged), "\n")
cat("Samples:", ncol(merged) - 3, "(", length(cap_sample_cols), "CaptureSeq +",
    length(flex_sample_cols), "FlexSeq )\n\n")

out_file <- file.path(out_dir, "Merged_CaptureSeq_FlexSeq_SharedMarkers_v2_GWASready.csv")
fwrite(merged, out_file, row.names = FALSE)
cat("[SAVED]", out_file, "\n")
