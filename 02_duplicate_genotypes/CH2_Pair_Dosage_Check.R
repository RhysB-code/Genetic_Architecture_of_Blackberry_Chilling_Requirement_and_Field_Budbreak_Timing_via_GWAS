## =====================================================================
## CH2 -- DO THE 5 "CLONE PAIRS" REALLY HAVE THE SAME DOSAGES?   (simple; prints to the terminal only: NO plots, NO files written)
## For each pair it compares the dosage calls (0-4) at every marker where BOTH samples have a call, and puts the answer next to two yardsticks:
##   (a) unrelated genotypes (random pairs from the same file)           -> what "different plants" look like
##   (b) known same-plant replicates in the same file (A_2454T_2 vs A_2454T, the *_FLEX re-runs, etc.)  -> what "same plant" looks like
## Also shows each pair's closest OTHER relative (a true clone should be far above its next-best match) and the per-chromosome agreement
## (a genuine same-plant pair agrees everywhere; a sample swap or mixed tissue would show a chromosome that disagrees).
## Needs only data.table.
## =====================================================================
suppressPackageStartupMessages(library(data.table))
work_dir    <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
marker_file <- file.path(work_dir, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
PAIRS <- list(c("A_2854T", "A_2876T"), c("A_2825T", "A_2860T"), c("APF_705T", "APF_664T"), c("A_2823T", "A_2811T"), c("A_2904T", "APF_636T"))
REPLICATES <- list(c("A_2454T_2", "A_2454T"))          # known same-plant repeats inside CaptureSeq; *_FLEX re-runs are added automatically
N_RANDOM <- 4000; SEED <- 1
## ================================================
find_file <- function(p) { if (file.exists(p)) return(p); h <- list.files(work_dir, paste0("^", gsub("([.])", "\\\\\\1", basename(p)), "$"), recursive = TRUE, full.names = TRUE); if (length(h)) h[1] else stop("not found: ", p) }
G <- fread(find_file(marker_file), header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
G <- G[Chrom %in% paste0("Ra0", 1:7)]; smp <- setdiff(names(G), c("Marker", "Chrom", "Position"))
M <- as.matrix(G[, ..smp]); storage.mode(M) <- "numeric"; M <- pmin(pmax(round(M), 0), 4); chr <- G$Chrom
cat(sprintf("%d markers x %d sample columns\n", nrow(M), ncol(M)))
cmp <- function(a, b) { x <- M[, a]; y <- M[, b]; ok <- !is.na(x) & !is.na(y); d <- abs(x[ok] - y[ok])
  c(n = sum(ok), exact = mean(d == 0), off1 = mean(d == 1), off2plus = mean(d >= 2), d4 = sum(d == 4)) }
fmt <- function(v) data.table(n_markers = v[["n"]], exact_match = round(v[["exact"]], 4), off_by_1 = round(v[["off1"]], 4), off_by_2plus = round(v[["off2plus"]], 4), opposite_homozygotes_0v4 = v[["d4"]])

## ---- yardstick (a): unrelated pairs ----
set.seed(SEED); ij <- t(replicate(N_RANDOM, sample(ncol(M), 2))); rnd <- apply(ij, 1, function(p) cmp(p[1], p[2])["exact"])
cat(sprintf("\n(a) %d RANDOM pairs of columns (mostly unrelated): median exact match %.3f | 95th pct %.3f | 99th pct %.3f | max %.3f\n", N_RANDOM, median(rnd), quantile(rnd, .95), quantile(rnd, .99), max(rnd)))

## ---- yardstick (b): known same-plant replicates ----
flex <- grep("_FLEX$", smp, value = TRUE, ignore.case = TRUE); reps <- c(REPLICATES, lapply(flex, function(f) c(sub("_FLEX$", "", f, ignore.case = TRUE), f)))
reps <- Filter(function(p) all(p %in% smp), reps)
R <- rbindlist(lapply(reps, function(p) cbind(data.table(A = p[1], B = p[2], kind = if (grepl("FLEX", p[2], ignore.case = TRUE)) "CaptureSeq vs FlexSeq re-run" else "same platform repeat"), fmt(cmp(p[1], p[2])))))
cat("\n(b) KNOWN SAME-PLANT REPLICATES (what the same plant looks like in this file):\n"); print(R[order(-exact_match)], nrows = 100)
cat(sprintf("    same-platform repeats: %s | cross-platform: median %.3f (range %.3f-%.3f)\n", paste(round(R[kind == "same platform repeat", exact_match], 3), collapse = ", "),
            median(R[kind != "same platform repeat", exact_match]), min(R[kind != "same platform repeat", exact_match]), max(R[kind != "same platform repeat", exact_match])))

## ---- the 5 pairs ----
P <- rbindlist(lapply(PAIRS, function(p) cbind(data.table(A = p[1], B = p[2]), fmt(cmp(p[1], p[2])))))
cat("\n=== THE 5 PAIRS (dosage agreement over all markers called in both) ===\n"); print(P, nrows = 100)

cat("\n=== CLOSEST OTHER COLUMN FOR EACH MEMBER (excluding its partner): a true clone should be far above this ===\n")
for (p in PAIRS) for (k in 1:2) { me <- p[k]; partner <- p[3 - k]; others <- setdiff(smp, c(me, partner)); ex <- vapply(others, function(o) cmp(me, o)[["exact"]], 0); top <- sort(ex, decreasing = TRUE)[1:2]
  cat(sprintf("  %-10s partner %-10s %.4f | next best: %s %.4f, %s %.4f\n", me, partner, cmp(me, partner)[["exact"]], names(top)[1], top[1], names(top)[2], top[2])) }

cat("\n=== EXACT-MATCH BY CHROMOSOME (every chromosome should be about equally high for a true same-plant pair) ===\n")
by_chr <- rbindlist(lapply(PAIRS, function(p) { x <- M[, p[1]]; y <- M[, p[2]]; ok <- !is.na(x) & !is.na(y)
  data.table(pair = paste(p, collapse = " / "), t(sapply(paste0("Ra0", 1:7), function(cc) round(mean(x[ok & chr == cc] == y[ok & chr == cc]), 3)))) })); print(by_chr)

cat("\nHow to read this: unrelated columns agree ~0.55; the same plant genotyped twice agrees ~0.95+ on one platform (~0.85-0.90 across platforms). Pairs far above their next-best match and flat across chromosomes\n",
    "are the same DNA. The dosages cannot say which NAME is right -- only that the two names carry one plant's DNA. Compare phenotypes in the SAME year only (see the field values in the master).\n", sep = "")
