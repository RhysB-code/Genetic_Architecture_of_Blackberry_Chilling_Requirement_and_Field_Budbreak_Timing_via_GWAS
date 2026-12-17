## CH2_SNP_LD_Summary.R
## Fills the three highlighted blanks in Chapter 2:
##   (1) % of the 9,468 GWAS markers in genic regions (and in CDS if a GFF3 is supplied)
##   (2) mean alternate-allele frequency and frequency of dosage classes 0-4
##   (3) LD decay: distance at which r2 falls to 0.1 (+ Fig_S6_LD_decay.png)
## Input: the genotype file that GWASpoly actually used (columns Marker, Chrom, Position, then one column per
##        genotype with dosage 0-4). NOTE: this is NOT Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv
##        (13,237 markers x 953 samples). To export the 9,468 x 446 file, add ONE line to CH2_Final_GWAS_NoLug_QK.R
##        directly after the line that creates `geno_out` (the line ending 'markers in the GWAS:', nrow(Gd), "\n")):
##            fwrite(Gd, file.path(work_dir, "GWASpoly_genotypes_9468.csv"))
##        then run that script once (or run just its lines up to there), and run this script from work_dir.
## Needs: data.table, ggplot2, readxl.   Usage: Rscript CH2_SNP_LD_Summary.R   (edit the paths below)

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(readxl)})
## Set these three, or leave NA to be asked with a file-picker window (Windows/Mac RStudio).
## Leave these NA: the script looks in the current folder, then opens a file-picker window.
## (Or set full paths, e.g. "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/GWASpoly_genotypes_9468.csv")
GENO_CSV    <- NA_character_   # the 9,468-marker x 446-genotype file written by CH2_Final_GWAS_NoLug_QK.R (see note above)
ANNOT_XLSX  <- NA_character_   # Annotated_Reference_Genome.xlsx (Hillquist annotation, Table S8)
MARKER_LIST <- NA_character_   # optional: marker names to keep (first column); NA = use every marker in GENO_CSV
GENO_KEEP   <- NA_character_   # optional: genotype column names to keep; NA = use every genotype column
GFF3        <- NA_character_   # optional: Hillquist GFF3 -> adds the % in CDS
pick <- function(path, default_name, what) {
  if (!is.na(path)) return(path)
  if (file.exists(default_name)) return(default_name)
  message("Select ", what, " ..."); file.choose()
}
## --- genotype file: use GWASpoly_genotypes_9468.csv; if it does not exist yet, create it with CH2_Export_GWAS_Genotypes.R ---
if (is.na(GENO_CSV)) {
  if (!file.exists("GWASpoly_genotypes_9468.csv")) {
    if (!file.exists("CH2_Export_GWAS_Genotypes.R")) stop("Put CH2_Export_GWAS_Genotypes.R in this folder (",  getwd(), ") and run this script again; it creates GWASpoly_genotypes_9468.csv.")
    if (!exists("work_dir")) work_dir <- if (dir.exists("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")) "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS" else getwd()
    message("Creating GWASpoly_genotypes_9468.csv with CH2_Export_GWAS_Genotypes.R (work_dir = ", work_dir, ") ...")
    source("CH2_Export_GWAS_Genotypes.R", local = FALSE)
    if (file.exists(file.path(work_dir, "GWASpoly_genotypes_9468.csv"))) GENO_CSV <- file.path(work_dir, "GWASpoly_genotypes_9468.csv")
  } else GENO_CSV <- "GWASpoly_genotypes_9468.csv"
}
if (is.na(GENO_CSV)) stop("GWASpoly_genotypes_9468.csv was not created; send me the error message above.")
ANNOT_XLSX <- pick(ANNOT_XLSX, "Annotated_Reference_Genome.xlsx",     "Annotated_Reference_Genome.xlsx")
OUTDIR    <- "Thesis_Figures"; dir.create(OUTDIR, showWarnings = FALSE)
R2_TARGET <- 0.1
MAX_DIST  <- 5e6        # pairs farther apart than this (bp) are not used
N_PAIRS_PER_CHR <- 2e5  # random pairs per chromosome (all pairs if fewer)
set.seed(2026)

## ---- read markers ----
g <- fread(GENO_CSV, data.table = TRUE)
setnames(g, 1:3, c("Marker", "Chrom", "Position"))
if (!is.na(MARKER_LIST)) { ml <- fread(MARKER_LIST, header = FALSE)[[1]]; g <- g[Marker %in% ml] }
if (!is.na(GENO_KEEP))   { gk <- fread(GENO_KEEP, header = FALSE)[[1]]; g <- g[, c("Marker", "Chrom", "Position", intersect(names(g), gk)), with = FALSE] }
G <- as.matrix(g[, -(1:3)]); storage.mode(G) <- "numeric"
if (nrow(g) > 10000 || ncol(g) - 3 > 600) stop("This file has ", nrow(g), " markers x ", ncol(g) - 3, " genotypes, so it is the shared-marker file before filtering (e.g. Overlap_CaptureSeq_FlexSeq_..._plusPF.csv), not the 9,468 x 446 GWAS file. Delete GENO_CSV from the script and run again so GWASpoly_genotypes_9468.csv is created.")
if (nrow(g) != 9468) cat("NOTE:", nrow(g), "markers in use (GWAS used 9,468) - supply MARKER_LIST to match the thesis.\n")
cat("Markers:", nrow(g), " Genotypes:", ncol(G), "\n")

## ---- check: are the two legacy PF markers in this marker set? ----
pfm <- g[grepl("^Ra03:33338602_|^Ra03:33338650_", Marker), .(Marker, Chrom, Position, pct_missing = round(100 * rowMeans(is.na(.SD)), 1)), .SDcols = names(g)[-(1:3)]]
cat("Legacy PF markers (Ra03:33338602, Ra03:33338650) in this marker set:", if (nrow(pfm)) "\n" else "NONE\n"); if (nrow(pfm)) print(pfm)

## ---- (2) allele and dosage frequencies ----
altfreq <- rowMeans(G, na.rm = TRUE) / 4
dos <- table(factor(as.vector(G), levels = 0:4)); dosfreq <- dos / sum(dos)
cat(sprintf("Mean alternate-allele frequency: %.3f (median %.3f)\n", mean(altfreq), median(altfreq)))
cat("Dosage-class frequencies (0-4):", paste(sprintf("%.3f", dosfreq), collapse = ", "), "\n")
cat(sprintf("Mean missing: %.2f%%\n", 100 * mean(is.na(G))))

## ---- (1) genic / intergenic (gene = mRNA start-end in the annotation) ----
a <- as.data.table(read_excel(ANNOT_XLSX, skip = 3, col_names = FALSE))[, 1:4]
setnames(a, c("ID", "Chrom", "Start", "End")); a <- a[!is.na(Start)]
a[, `:=`(Start = as.numeric(Start), End = as.numeric(End))]
setkey(a, Chrom, Start, End)
mk <- g[, .(Marker, Chrom, s = as.numeric(Position), e = as.numeric(Position))]
ov <- foverlaps(mk, a, by.x = c("Chrom", "s", "e"), by.y = c("Chrom", "Start", "End"), type = "within", nomatch = NA)
genic <- unique(ov[!is.na(ID), Marker])
cat(sprintf("Genic (within a predicted gene span): %d of %d (%.1f%%); intergenic %.1f%%\n",
            length(genic), nrow(g), 100 * length(genic) / nrow(g), 100 * (1 - length(genic) / nrow(g))))
if (!is.na(GFF3)) {
  gff <- fread(cmd = paste("grep -v '^#'", shQuote(GFF3)), sep = "\t", header = FALSE, fill = TRUE)
  cds <- gff[V3 == "CDS", .(Chrom = V1, Start = V4, End = V5)]; setkey(cds, Chrom, Start, End)
  oc <- foverlaps(mk, cds, by.x = c("Chrom", "s", "e"), by.y = c("Chrom", "Start", "End"), type = "within", nomatch = NA)
  ncds <- length(unique(oc[!is.na(Start), Marker]))
  cat(sprintf("In CDS: %d of %d (%.1f%%)\n", ncds, nrow(g), 100 * ncds / nrow(g)))
} else cat("(CDS %: supply GFF3 path in GFF3 to report it; annotation workbook has gene spans only)\n")

## ---- (3) LD decay: r2 between marker pairs on the same chromosome ----
## Missing dosages are mean-imputed per marker (as for DAPC); r2 = squared Pearson correlation.
Gi <- G; for (i in seq_len(nrow(Gi))) { m <- is.na(Gi[i, ]); if (any(m)) Gi[i, m] <- mean(Gi[i, ], na.rm = TRUE) }
keep <- apply(Gi, 1, sd) > 0
res <- list()
for (ch in unique(g$Chrom)) {
  idx <- which(g$Chrom == ch & keep); idx <- idx[order(g$Position[idx])]
  if (length(idx) < 3) next
  pos <- g$Position[idx]
  ## candidate pairs: each marker with the next k within MAX_DIST
  pr <- rbindlist(lapply(seq_along(idx), function(i) {
    j <- which(pos > pos[i] & pos - pos[i] <= MAX_DIST); if (!length(j)) return(NULL); data.table(i = i, j = j)
  }))
  if (nrow(pr) > N_PAIRS_PER_CHR) pr <- pr[sample(.N, N_PAIRS_PER_CHR)]
  r <- vapply(seq_len(nrow(pr)), function(k) cor(Gi[idx[pr$i[k]], ], Gi[idx[pr$j[k]], ])^2, numeric(1))
  res[[ch]] <- data.table(Chrom = ch, dist = pos[pr$j] - pos[pr$i], r2 = r)
}
ld <- rbindlist(res)
ld[, bin := cut(dist / 1e3, breaks = c(0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000), include.lowest = TRUE)]
sm <- ld[, .(mean_r2 = mean(r2), n = .N, mid = median(dist) / 1e3), by = bin][order(mid)]
print(sm)
## decay distance: first distance at which a loess curve of r2 on log(distance) reaches 0.1
lo <- loess(r2 ~ log10(dist), data = ld[sample(.N, min(.N, 2e5))], span = 0.3)
xs <- seq(log10(500), log10(MAX_DIST), length.out = 500); ys <- predict(lo, data.frame(dist = 10^xs))
xs2 <- xs; hit <- which(ys <= R2_TARGET)[1]
d01 <- if (is.na(hit)) NA else 10^xs[hit]
cat(sprintf("LD decay to r2 = %.1f at ~%s Mb (genome-wide)\n", R2_TARGET, ifelse(is.na(d01), "NA (never fell to 0.1)", sprintf("%.2f", d01 / 1e6))))
for (ch in unique(ld$Chrom)) {
  s <- ld[Chrom == ch]; if (nrow(s) < 500) next
  l <- loess(r2 ~ log10(dist), data = s[sample(.N, min(.N, 5e4))], span = 0.3)
  y <- predict(l, data.frame(dist = 10^xs)); h <- which(y <= R2_TARGET)[1]
  cat(sprintf("  %s: %s\n", ch, ifelse(is.na(h), "r2 stays > 0.1", sprintf("%.2f Mb", 10^xs[h] / 1e6))))
}
p <- ggplot(ld[sample(.N, min(.N, 5e4))], aes(dist / 1e6, r2)) +
  geom_point(alpha = .08, size = .4, colour = "grey40") +
  geom_line(data = data.table(d = 10^xs / 1e6, r2 = ys), aes(d, r2), colour = "#C0392B", linewidth = 1) +
  geom_hline(yintercept = R2_TARGET, linetype = 2) +
  scale_x_log10() + labs(x = "Distance between markers (Mb, log scale)", y = expression(r^2)) + theme_classic(12)
ggsave(file.path(OUTDIR, "Fig_S6_LD_decay.png"), p, width = 6.5, height = 4.2, dpi = 300)
fwrite(data.table(marker_count = nrow(g), genic = length(genic), mean_altfreq = mean(altfreq),
                  dos0 = dosfreq[1], dos1 = dosfreq[2], dos2 = dosfreq[3], dos3 = dosfreq[4], dos4 = dosfreq[5],
                  LD_r2_0.1_Mb = d01 / 1e6), file.path(OUTDIR, "SNP_LD_summary.csv"))
cat("Done. Fill the highlighted blanks in the thesis from the lines above.\n")
