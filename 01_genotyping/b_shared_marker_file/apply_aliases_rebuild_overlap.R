# ============================================================
# APPLY CULTIVAR ALIASES: resolve variety-name vs. selection-code
# mismatches Margaret flagged, then rebuild the merged Overlap
# file so genuine cross-platform duplicates are correctly
# detected (currently only 14 were caught, likely an undercount).
#
# Canonical form used: the selection code (e.g. "A-2362T"), since
# that's the more stable, consistent identifier across platforms.
# ============================================================

library(data.table)
library(dplyr)

work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"

# ---- Alias table: variety name -> selection code (from Margaret's
#      pedigree records). Add to this list if more come up. ----
aliases <- c(
  "Comanche" = "A-527", "Cherokee" = "A-531", "Cheyenne" = "A-544",
  "Shawnee" = "A-730", "Choctaw" = "A-876", "Navaho" = "A-1172T",
  "Kiowa" = "A-1380", "Arapaho" = "A-1536T", "Chickasaw" = "A-1647",
  "Apache" = "A-1798T", "Ouachita" = "A-1905T", "Natchez" = "A-2241T",
  "Stella" = "A-2312", "Osage" = "A-2362T", "Caddo" = "A-2428T",
  "Ponca" = "A-2538T", "Immaculate" = "A-2718T", "Superlicious" = "A-2500TN",
  "Prime-Jan" = "APF-8", "Prime-Jim" = "APF-12", "Black Magic" = "APF-77",
  "Madeline" = "APF-122", "Sharon's Delight" = "APF-132",
  "Prime-Ark Freedom" = "APF-153T", "Prime-Ark Traveler" = "APF-190T",
  "Stark Black Gem" = "APF-205T", "Baby Cakes" = "APF-236TN",
  "Ozeki Black" = "APF-238T", "Prime-Ark Horizon" = "APF-268"
)
# Normalize alias keys the same way sample names get normalized
# elsewhere (strip spaces/dashes/underscores, uppercase) so matching
# is robust to formatting differences ("Prime-Ark Freedom" vs
# "PrimeArkFreedom" vs "Prime_Ark_Freedom")
norm_id <- function(x) toupper(gsub("[-_ ']", "", trimws(x)))
alias_lookup <- setNames(aliases, norm_id(names(aliases)))

canonicalize <- function(names_vec) {
  keys <- norm_id(names_vec)
  matched <- alias_lookup[keys]
  ifelse(!is.na(matched), matched, names_vec)
}

cat("========================================\n")
cat("STEP 1: APPLY ALIASES TO FLEXSEQ FILE\n")
cat("========================================\n")
flex_file <- file.path(work_dir, "FlexSeq_2026_ARK133905_GWASready_v3_DEDUP_RENAMED_withPF.csv")
flex <- fread(file = flex_file, header = TRUE, check.names = FALSE)
flex_cols <- setdiff(colnames(flex), c("Marker","Chrom","Position"))
flex_cols_new <- canonicalize(flex_cols)
n_changed_flex <- sum(flex_cols != flex_cols_new)
cat("FlexSeq columns changed by aliasing:", n_changed_flex, "\n")
if (n_changed_flex > 0) print(data.frame(Original = flex_cols[flex_cols != flex_cols_new],
                                            Canonical = flex_cols_new[flex_cols != flex_cols_new]))
setnames(flex, old = flex_cols, new = flex_cols_new)

# ---- SAFETY CHECK: did aliasing create a collision WITHIN FlexSeq
#      itself (e.g. columns "Osage" and "A-2362T" both existed as
#      separate samples in the same file, which aliasing would now
#      try to merge into one name)? This would be a genuine data
#      problem worth stopping to investigate, not silently proceeding. ----
flex_dupes_created <- flex_cols_new[duplicated(flex_cols_new)]
if (length(flex_dupes_created) > 0) {
  cat("\n*** WARNING: aliasing created", length(flex_dupes_created),
      "within-FlexSeq name collision(s):\n")
  print(unique(flex_dupes_created))
  cat("This means FlexSeq itself may have submitted the same genotype twice\n")
  cat("under two different names. STOPPING here -- investigate before continuing.\n")
  stop("Within-platform collision detected in FlexSeq file.")
}

cat("\n========================================\n")
cat("STEP 2: APPLY ALIASES TO CAPTURESEQ FILE\n")
cat("========================================\n")
cap_file <- file.path(work_dir, "captureseq2025_updog_postmean_filtered.csv")
cap <- fread(file = cap_file, header = TRUE, check.names = FALSE)
cap_cols <- setdiff(colnames(cap), c("Marker","Chrom","Position"))
cap_cols_new <- canonicalize(cap_cols)
n_changed_cap <- sum(cap_cols != cap_cols_new)
cat("CaptureSeq columns changed by aliasing:", n_changed_cap, "\n")
if (n_changed_cap > 0) print(data.frame(Original = cap_cols[cap_cols != cap_cols_new],
                                           Canonical = cap_cols_new[cap_cols != cap_cols_new]))
setnames(cap, old = cap_cols, new = cap_cols_new)

# ---- Same safety check, for CaptureSeq ----
cap_dupes_created <- cap_cols_new[duplicated(cap_cols_new)]
if (length(cap_dupes_created) > 0) {
  cat("\n*** WARNING: aliasing created", length(cap_dupes_created),
      "within-CaptureSeq name collision(s):\n")
  print(unique(cap_dupes_created))
  cat("STOPPING here -- investigate before continuing.\n")
  stop("Within-platform collision detected in CaptureSeq file.")
}

cat("\n========================================\n")
cat("STEP 3: APPLY ALIASES TO PF SAMPLE SHEET\n")
cat("========================================\n")
sample_pf_file <- file.path(work_dir, "All_Sample_Names_CaptureSeq_FlexSeq_MW.csv")
sample_pf <- fread(file = sample_pf_file, header = TRUE, check.names = FALSE)
orig_names <- sample_pf$Genotype_Name
sample_pf$Genotype_Name <- canonicalize(sample_pf$Genotype_Name)
n_changed_pf <- sum(orig_names != sample_pf$Genotype_Name)
cat("PF sheet Genotype_Name values changed by aliasing:", n_changed_pf, "\n")
if (n_changed_pf > 0) print(data.frame(Original = orig_names[orig_names != sample_pf$Genotype_Name],
                                          Canonical = sample_pf$Genotype_Name[orig_names != sample_pf$Genotype_Name]))

cat("\n========================================\n")
cat("STEP 4: REBUILD MERGED FILE WITH ALIASED NAMES\n")
cat("========================================\n")
real_chroms <- paste0("Ra0", 1:7)

cap_key  <- paste0(cap$Chrom, ":", cap$Position)
flex_key <- paste0(flex$Chrom, ":", flex$Position)
cap_dedup  <- cap[!duplicated(cap_key), ];  cap_key  <- cap_key[!duplicated(cap_key)]
flex_dedup <- flex[!duplicated(flex_key), ]; flex_key <- flex_key[!duplicated(flex_key)]

shared_positions <- intersect(cap_key, flex_key)
cat("Shared marker positions:", length(shared_positions), "\n")

cap_shared  <- cap_dedup[cap_key %in% shared_positions, ]
flex_shared <- flex_dedup[flex_key %in% shared_positions, ]
cap_shared_key  <- paste0(cap_shared$Chrom, ":", cap_shared$Position)
flex_shared_key <- paste0(flex_shared$Chrom, ":", flex_shared$Position)

cap_alleles  <- regmatches(cap_shared$Marker,  regexpr("[ACGTNacgtn]+/[ACGTNacgtn]+$", cap_shared$Marker))
flex_alleles <- regmatches(flex_shared$Marker, regexpr("[ACGTNacgtn]+/[ACGTNacgtn]+$", flex_shared$Marker))
allele_check <- merge(
  data.frame(key = cap_shared_key,  alleles_cap  = toupper(cap_alleles),  stringsAsFactors = FALSE),
  data.frame(key = flex_shared_key, alleles_flex = toupper(flex_alleles), stringsAsFactors = FALSE),
  by = "key")
good_keys <- allele_check$key[allele_check$alleles_cap == allele_check$alleles_flex]
cat("Markers with matching alleles:", length(good_keys), "of", length(shared_positions), "\n\n")

cap_final  <- cap_shared[cap_shared_key %in% good_keys, ]
cap_final  <- cap_final[match(good_keys, paste0(cap_final$Chrom, ":", cap_final$Position)), ]
flex_final <- flex_shared[flex_shared_key %in% good_keys, ]
flex_final <- flex_final[match(good_keys, paste0(flex_final$Chrom, ":", flex_final$Position)), ]

cap_sample_cols  <- setdiff(colnames(cap_final),  c("Marker","Chrom","Position"))
flex_sample_cols <- setdiff(colnames(flex_final), c("Marker","Chrom","Position"))

# ---- FIX: use NORMALIZED matching (strips dashes/underscores/
#      spaces, uppercases) instead of exact string comparison.
#      Discovered that CaptureSeq uses underscores (A_2362T) while
#      our alias table used dashes (A-2362T) -- an exact-string
#      intersect() would silently miss these, and could be missing
#      OTHER genotypes too where the two platforms format the same
#      code differently, independent of the cultivar-name issue. ----
cap_norm  <- norm_id(cap_sample_cols)
flex_norm <- norm_id(flex_sample_cols)
dupe_norm_keys <- intersect(cap_norm, flex_norm)
cat("[KEY RESULT] True cross-platform duplicate genotypes now detected:",
    length(dupe_norm_keys), "\n")
cat("(Previously 14 with exact-string matching; this uses normalized matching,\n")
cat(" which also catches formatting differences like dash vs. underscore)\n\n")

# ---- Rename: for each normalized-matched genotype, keep CaptureSeq's
#      original formatting as the canonical name, tag FlexSeq's
#      copy with _FLEX ----
flex_sample_cols_renamed <- flex_sample_cols
for (key in dupe_norm_keys) {
  cap_name  <- cap_sample_cols[cap_norm == key][1]
  flex_idx  <- which(flex_norm == key)
  if (length(flex_idx) > 0) {
    flex_sample_cols_renamed[flex_idx] <- paste0(cap_name, "_FLEX")
  }
}
setnames(flex_final, old = flex_sample_cols, new = flex_sample_cols_renamed)
flex_sample_cols <- flex_sample_cols_renamed
dupe_names <- dupe_norm_keys  # for reporting below

merged <- cbind(cap_final[, c("Marker","Chrom","Position")],
                 cap_final[, ..cap_sample_cols], flex_final[, ..flex_sample_cols])

merged_out <- file.path(work_dir, "Merged_CaptureSeq_FlexSeq_SharedMarkers_v4_ALIASED_GWASready.csv")
fwrite(merged, merged_out, row.names = FALSE)
cat("[SAVED]", merged_out, "\n")
cat("Final merged file:", nrow(merged), "markers x", ncol(merged)-3, "samples\n\n")

# ---- Save the aliased PF sample sheet too, needed for the rerun ----
sample_pf_out <- file.path(work_dir, "All_Sample_Names_CaptureSeq_FlexSeq_MW_ALIASED.csv")
fwrite(sample_pf, sample_pf_out, row.names = FALSE)
cat("[SAVED]", sample_pf_out, "\n")

cat("\n[DONE] Use these two files in place of the old ones when rerunning Run 2 (Overlap-only):\n")
cat(" -", merged_out, "\n")
cat(" -", sample_pf_out, "\n")
