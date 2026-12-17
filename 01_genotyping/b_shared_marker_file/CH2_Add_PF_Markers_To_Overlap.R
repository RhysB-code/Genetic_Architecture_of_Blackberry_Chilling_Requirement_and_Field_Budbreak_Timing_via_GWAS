## CH2_Add_PF_Markers_To_Overlap.R
## Adds Ra03:33338602 and Ra03:33338650 (primocane-fruiting markers) to the shared-marker file and reports their missingness on each platform.
## Writes a NEW file (Overlap_..._plusPF.csv); the original Overlap file is not touched. Nothing is run on the HPC.
suppressPackageStartupMessages(library(data.table))
d <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/"
f_ov <- paste0(d, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
f_fx <- paste0(d, "FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv")
f_cp <- paste0(d, "captureseq2025_Freebayes_updog_postmean_filtered.csv")
f_out <- paste0(d, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
POS <- c(33338602, 33338650)
OV <- fread(f_ov, header = TRUE, check.names = FALSE); names(OV)[1:3] <- c("Marker", "Chrom", "Position")
FX <- fread(f_fx, header = TRUE, check.names = FALSE); names(FX)[1:3] <- c("Marker", "Chrom", "Position")
CP <- fread(f_cp, header = TRUE, check.names = FALSE); names(CP)[1:3] <- c("Marker", "Chrom", "Position")
## Flex-Seq columns are vendor codes; rename them to the genotype names used in the Overlap file (Customer_Code, "-" and spaces written as "_") BEFORE picking the marker rows
lg <- fread(paste0(d, "LGC_ARK_133905_Summary_Sheet.csv")); gn <- gsub("[- ]", "_", trimws(lg$Customer_Code))[match(names(FX), lg$RG_Sample_Code)]
names(FX)[!is.na(gn)] <- gn[!is.na(gn)]
fx <- FX[Chrom == "Ra03" & Position %in% POS]; cp <- CP[Chrom == "Ra03" & Position %in% POS]
stopifnot(nrow(fx) == 2, nrow(cp) == 2); fx <- fx[match(cp$Position, Position)]
sm <- names(OV)[-(1:3)]
## source of each Overlap column: names ending in _FLEX are the Flex-Seq copy of a genotype; otherwise Capture-Seq if present there, else Flex-Seq
base <- sub("_FLEX$", "", sm); src <- ifelse(grepl("_FLEX$", sm), "FX", ifelse(sm %in% names(CP), "CP", "FX")); col <- ifelse(src == "FX", base, sm)
okc <- ifelse(src == "FX", col %in% names(FX), col %in% names(CP))
cat("Overlap samples:", length(sm), "| Capture-Seq:", sum(src == "CP"), "| Flex-Seq:", sum(src == "FX"), "| source column not found (left NA):", sum(!okc), "\n")
if (any(!okc)) cat("   not found:", paste(sm[!okc], collapse = ", "), "\n")
getv <- function(dt, i, cols) { x <- rep(NA_real_, length(cols)); k <- cols %in% names(dt); if (any(k)) x[k] <- as.numeric(unlist(dt[i, cols[k], with = FALSE])); x }
for (i in 1:2) cat(sprintf("%s: missing in Capture-Seq columns %.1f%% (n=%d) | in Flex-Seq columns %.1f%% (n=%d)\n", cp$Marker[i],
  100 * mean(is.na(getv(cp, i, col[src == "CP"]))), sum(src == "CP"), 100 * mean(is.na(getv(fx, i, col[src == "FX" & okc]))), sum(src == "FX" & okc)))
new <- data.table(Marker = cp$Marker, Chrom = cp$Chrom, Position = cp$Position)
for (j in seq_along(sm)) new[[sm[j]]] <- if (!okc[j]) NA_real_ else if (src[j] == "CP") as.numeric(cp[[col[j]]]) else as.numeric(fx[[col[j]]])
out <- rbind(OV, new, use.names = TRUE); out <- out[order(Chrom, Position)]
fwrite(out, f_out, na = "NA"); cat("Wrote", nrow(out), "markers (", nrow(OV), "+ 2 ) to", f_out, "\n")
cat("Agreement of the platforms at these markers (genotypes with both a Capture-Seq and a _FLEX column, rounded):\n")
fl <- which(grepl("_FLEX$", sm) & okc); pr <- fl[base[fl] %in% names(CP)]
if (length(pr)) for (i in 1:2) { a <- round(as.numeric(unlist(cp[i, base[pr], with = FALSE]))); b <- round(as.numeric(unlist(fx[i, base[pr], with = FALSE]))); k <- !is.na(a) & !is.na(b); cat(cp$Marker[i], ":", sum(k), "paired samples, exact match", round(100 * mean(a[k] == b[k]), 1), "%\n") } else cat("  no genotype has both columns\n")
