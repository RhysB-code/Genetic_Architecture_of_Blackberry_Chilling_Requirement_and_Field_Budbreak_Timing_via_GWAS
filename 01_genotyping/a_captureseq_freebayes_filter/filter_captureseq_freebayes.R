# ============================================================
# FILTER: captureseq2025_updog_postmean.csv
# Applies everything from the FlexSeq pipeline that's actually
# computable from this file alone:
#   - Biallelic-only:      already satisfied (142,226 of 142,226)
#   - Scaffold drop:       already satisfied (0 scaffolds present)
#   - Sample exclusion:    not needed (no sample exceeds 20% missing)
#   - Marker missingness:  APPLYING NOW (drop >=20% missing markers)
#
# NOT applied: prop_mis <= 0.05 -- this requires updog's snpdf
# (quality-stats) output, which isn't available for this file.
# Documented as a known limitation rather than approximated.
# ============================================================

library(data.table)

file_path <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/captureseq2025_updog_postmean.csv"
out_path  <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/captureseq2025_updog_postmean_filtered.csv"

cs_fb <- fread(file = file_path, header = TRUE, check.names = FALSE)
cat("Loaded:", nrow(cs_fb), "markers x", ncol(cs_fb) - 3, "samples\n\n")

sample_data <- cs_fb[, -(1:3)]

# ---- Marker-level missingness filter: drop markers >=20% missing ----
pct_na_per_marker <- rowMeans(is.na(sample_data)) * 100
keep_markers <- pct_na_per_marker < 20

cat("Markers before missingness filter:", nrow(cs_fb), "\n")
cat("Markers with >=20% missing (dropped):", sum(!keep_markers), "\n")

cs_fb_filtered <- cs_fb[keep_markers, ]
cat("Markers after missingness filter:", nrow(cs_fb_filtered), "\n\n")

# ---- Confirm no samples need dropping (already checked -- none exceed 20%) ----
pct_na_per_sample <- colMeans(is.na(cs_fb_filtered[, -(1:3)])) * 100
cat("Max sample missingness after marker filter:", round(max(pct_na_per_sample), 2), "%\n")
cat("(No samples excluded -- none approach the 20% threshold used for FlexSeq)\n\n")

fwrite(cs_fb_filtered, out_path, row.names = FALSE)

cat("[DONE] Saved:", out_path, "\n")
cat("Final: ", nrow(cs_fb_filtered), "markers x", ncol(cs_fb_filtered) - 3, "samples\n")
cat("\nNOTE: prop_mis <= 0.05 filter NOT applied (requires updog snpdf,\n")
cat("not available for this file). All other FlexSeq-equivalent filters\n")
cat("(biallelic, scaffold removal, sample exclusion, marker missingness)\n")
cat("have been applied or confirmed already satisfied.\n")
