# CH2_Marker_Rescue_and_Map.R
# Rescue of shared Capture-Seq/Flex-Seq markers removed by the exact-match concordance filter,
# and a before/after marker-density map (like Fig. 6). Base R + data.table + readxl only.
suppressMessages({library(data.table); library(readxl)})

## ---- 1. PATHS (edit if needed) ------------------------------------------------------------
base   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
ov_csv <- file.path(base, "GENO_Inputs_Seq_Files/Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
master <- file.path(base, "PHENO_MasterSheet_CURRENT.xlsx")          # sheet "Marker_Pairs"
counts <- file.path(base, "Thesis_Figures/Gene_and_marker_counts_per_Mb.csv")   # genes + current 9,468 per Mb
outdir <- file.path(base, "Thesis_Figures")
if (exists("PATH_OVERRIDE")) eval(PATH_OVERRIDE)   # (used only for testing)

## ---- 2. SETTINGS ----------------------------------------------------------------------------
MIN_PAIRS   <- 10      # pairs with calls at a marker
EXACT_MIN   <- 0.90    # current rule: exact-match concordance
WITHIN1_MIN <- 0.90    # NEW rule: share of pairs within 1 dosage unit
WIN_CHR <- "Ra03"; WIN_FROM <- 28.25e6; WIN_TO <- 38.17e6   # platform-collapsed window
COLLAPSE_FRAC <- 0.95  # genotype is "collapsed" if >= 95% of its window calls are dosage 1

## ---- 3. DATA ----------------------------------------------------------------------------------
ov <- fread(ov_csv)
M  <- as.matrix(ov[, -(1:3)]); rownames(M) <- ov$Marker; M <- round(M)     # dosages 0-4
mp <- as.data.frame(read_excel(master, sheet = "Marker_Pairs", col_names = FALSE, .name_repair = "minimal"))
mp <- mp[4:nrow(mp), ]; mp <- mp[!is.na(mp[[1]]), ]
colA <- as.character(mp[[2]]); colB <- as.character(mp[[3]]); r <- as.numeric(as.character(mp[[4]]))
use <- colA %in% colnames(M) & colB %in% colnames(M) & is.finite(r) & r >= 0.83 & r <= 0.93
cat("duplicate pairs used:", sum(use), "(thesis: 22)\n")
A <- M[, colA[use]]; B <- M[, colB[use]]
both <- !is.na(A) & !is.na(B); np <- rowSums(both)
exact   <- rowSums(both & A == B) / np
within1 <- rowSums(both & abs(A - B) <= 1) / np

d <- data.table(Marker = ov$Marker, Chrom = ov$Chrom, Pos = ov$Position, np, exact, within1)
d[, current := np >= MIN_PAIRS & exact >= EXACT_MIN]            # should give 9,468
d[, win     := Chrom == WIN_CHR & Pos > WIN_FROM & Pos < WIN_TO]
d[, rescue1 := !current & np >= MIN_PAIRS & within1 >= WITHIN1_MIN]   # off-by-one noise
d[, rescue2 := win & !current & !rescue1]                              # Ra03 window, platform-collapsed
d[, final   := current | rescue1 | rescue2]
cat("current rule keeps:", sum(d$current), "(thesis: 9,468)\n")
cat("rescued (within-1 rule):", sum(d$rescue1), "| rescued (Ra03 window, masked):", sum(d$rescue2),
    "| total:", sum(d$final), "\n")

## ---- 4. Mask collapsed Flex-Seq genotypes in the window (they call ~dosage 1 everywhere) ----
Mf <- M
win_mk <- d[win == TRUE, Marker]
f1 <- colMeans(M[win_mk, ] == 1, na.rm = TRUE)
collapsed <- names(f1)[f1 >= COLLAPSE_FRAC]
cat("collapsed (Flex-like) genotype columns:", length(collapsed), "of", ncol(M), "\n")
Mf[win_mk, collapsed] <- NA
Mout <- data.table(ov[d$final, 1:3], Mf[d$final, ])
fwrite(Mout, file.path(outdir, "Shared_markers_GWASready_RESCUED.csv"))
fwrite(d, file.path(outdir, "Shared_markers_concordance_and_rescue_flags.csv"))

## ---- 5. Per-Mb counts and the figure ---------------------------------------------------------
x <- fread(counts)                                   # Chrom, start, genes, markers (current 9,468)
d[, start := floor(Pos / 1e6) * 1e6]
n3 <- d[final == TRUE, .(markers_rescued = .N), by = .(Chrom, start)]
x  <- merge(x, n3, by = c("Chrom", "start"), all.x = TRUE); x[is.na(markers_rescued), markers_rescued := 0]
stopifnot(sum(x$markers) == 9468)
fwrite(x, file.path(outdir, "Gene_and_marker_counts_per_Mb_rescued.csv"))

gcut <- c(-Inf, 0, 30, 60, 90, 120, 150, 180, 210, Inf)
gcol <- c("#FFFFFF","#FDE725","#9FDA3A","#4AC16D","#1FA187","#277F8E","#365C8D","#46327E","#440154")   # viridis, light to dark (colour-blind safe)
glab <- c("0","1-30","31-60","61-90","91-120","121-150","151-180","181-210",">= 211")
mcut <- c(-Inf, 0, 20, 40, 60, 80, 100, 120, 140, Inf)
mcol <- c("#EEEEEE", gcol[-1]); mlab <- c("0","1-20","21-40","41-60","61-80","81-100","101-120","121-140",">= 141")
chroms <- sort(unique(x$Chrom))

draw <- function(col, cut, pal, lab, ttl, ltitle) {
  plot(NA, xlim = c(0, 46), ylim = c(0.4, length(chroms) + 0.6), axes = FALSE, xlab = "", ylab = "", yaxs = "i")
  for (i in seq_along(chroms)) {
    s <- x[Chrom == chroms[i]]
    k <- as.integer(cut(s[[col]], cut, labels = FALSE, right = TRUE))
    y <- length(chroms) - i + 1
    rect(s$start / 1e6, y - 0.38, s$start / 1e6 + 1, y + 0.38, col = pal[k], border = NA)
  }
  axis(3, at = seq(0, 45, 5), labels = paste0(seq(0, 45, 5), "Mb"), tick = FALSE, cex.axis = 0.8)
  axis(2, at = length(chroms):1, labels = chroms, las = 1, tick = FALSE, cex.axis = 0.8)
  mtext(ttl, side = 3, line = 2.2, adj = 0, font = 2, cex = 0.9)
  legend("right", inset = c(-0.19, 0), legend = lab, fill = pal, border = NA, bty = "n", title = ltitle, cex = 0.7, xpd = NA)
}
png(file.path(outdir, "Fig6_marker_map_before_after_rescue.png"), width = 2000, height = 2300, res = 200)
par(mfrow = c(3, 1), mar = c(1, 4, 4, 11), oma = c(0, 0, 0, 1))
draw("genes",           gcut, gcol, glab, "a  Gene density (37,377 predicted genes per Mb)", "Genes per Mb")
draw("markers",         mcut, mcol, mlab, "b  Current: 9,468 GWAS markers (SNPs per Mb)", "Markers per Mb")
draw("markers_rescued", mcut, mcol, mlab, paste0("c  After rescue: ", format(sum(d$final), big.mark = ","), " shared markers (SNPs per Mb)"), "Markers per Mb")
dev.off()

## ---- 6. Gaps of >= 1 Mb before vs after ------------------------------------------------------
gaps <- function(sel) rbindlist(lapply(sort(unique(d$Chrom)), function(ch) {
  p <- sort(d[Chrom == ch & sel, Pos]); len <- x[Chrom == ch, max(start) + 1e6]; q <- c(0, p, len)
  g <- data.table(Chrom = ch, from = head(q, -1), to = tail(q, -1)); g[, gap := to - from][gap >= 1e6] }))
gb <- gaps(d$current); ga <- gaps(d$final)
cat("gaps >= 1 Mb: current", nrow(gb), "(", round(sum(gb$gap) / 1e6, 1), "Mb ) -> after rescue", nrow(ga),
    "(", round(sum(ga$gap) / 1e6, 1), "Mb )\n")
fwrite(ga, file.path(outdir, "Marker_gaps_ge1Mb_after_rescue_R.csv"))
cat("Done. Outputs in", outdir, "\n")
