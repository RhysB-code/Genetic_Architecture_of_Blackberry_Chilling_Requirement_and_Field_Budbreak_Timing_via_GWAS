## =====================================================================
## CH2 -- DAPC AT K = 2, ALTERNATIVE RUN: PLATFORM-DISCORDANT MARKERS REMOVED  (standalone)
##
## Why: in the original K=3 run, cluster 3 (n = 88) was exactly the FlexSeq-only genotypes. Those genotypes are the newest selections, so
## platform and cohort are confounded, and a covariate can't pull them back together. The fix is at the data level:
##   1. Find the cross-platform duplicate pairs (same genotype sequenced on CaptureSeq AND FlexSeq) from the master sheet's Marker_Column_Map.
##   2. For every marker, measure how often the two platforms give the SAME dosage call across those pairs (exact-match concordance).
##   3. Drop markers with concordance < CONC_CUTOFF (default 0.90) or with too few pairs to test, then redo PCA -> k-means -> DAPC at K = 2 (K = 2 is the best-supported K on the filtered markers: the BIC drops sharply from K = 1 to 2, then only slowly).
## Everything else (genotypes, MAF/missingness filters, 60 PCs, seed, figure, tables) is the same as CH2_DAPC_K3_Visualization.R,
## so the two runs can be compared side by side. It does NOT touch your original DAPC_K3 folder.
##
## Writes to a NEW folder, DAPC_K2_filtered, on your Desktop (set out_dir below to change the location):
##   DAPC_K2_filtered_clusters.png          same 3 panels as before (DAPC LD1 vs PC2 [only one discriminant axis at K = 2] | PCA by cluster | PCA by habit)
##   DAPC_K2_filtered_summary.png           ONE figure to attach: top row = the three cluster panels; bottom row = PC1 vs PC2 by sequencing platform before / after the marker filter, and BIC by K
##   DAPC_K2_filtered_coordinates.xlsx      Genotype_coordinates, Cluster_summary, Cluster_centroids (same sheets as the K = 3 workbook) + BIC_K1to10;
##                                          the extra tables (Platform_by_cluster, Before_vs_after, Cutoff_sensitivity, Pairs_used) are saved as .csv files only
##   DAPC_K2_filtered_Marker_concordance.csv  every marker: number of pairs, concordance, kept or dropped
##   (csv copies of the tables, and DAPC_K2_filtered_console_output.txt = everything printed in the console)
## Needs: data.table, readxl, writexl, adegenet (base-R k-means + MASS are used if adegenet is missing)
## =====================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
HAVE_ADEGENET <- requireNamespace("adegenet", quietly = TRUE)
if (HAVE_ADEGENET) suppressPackageStartupMessages(library(adegenet))
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")

## ================= SETTINGS =================
work_dir    <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
master_xlsx <- file.path(work_dir, "PHENO_MasterSheet_AllRuns.xlsx")
marker_file <- file.path(work_dir, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
K           <- 2           # fixed at 2 in this file (the K = 3 version is CH2_DAPC_K3_Filtered_Standalone.R); writes to its own folder, DAPC_K2_filtered
out_dir     <- sprintf("C:/Users/RhysB/OneDrive/Desktop/DAPC_K%d_filtered", K)   # NEW folder on your Desktop (created automatically)
pre         <- sprintf("DAPC_K%d_filtered_", K)                                  # file-name prefix
N_PCA       <- 60
MIN_MAF     <- 0.05
MAX_MISS    <- 0.10
SEED        <- 2026
DROP_CLONES <- FALSE       # same meaning as in the original script (FALSE = keep all names so clone pairs are visible)
CONC_CUTOFF <- 0.90        # keep a marker only if its exact-match concordance across the cross-platform pairs is >= this (try 0.80 / 0.95 too)
MIN_PAIRS   <- 10          # a marker must have calls in at least this many pairs to be tested
KEEP_UNTESTABLE <- FALSE   # FALSE = drop markers with fewer than MIN_PAIRS testable pairs; TRUE = keep them
PAIR_R_MIN  <- 0.83        # a pair counts as cross-platform duplicate only if the master sheet's reported r is in [0.83, 0.93]:
PAIR_R_MAX  <- 0.93        #   below 0.83 = not confirmed the same genotype; above 0.93 = a same-platform repeat, not a cross-platform check
SENS_CUTOFFS <- c(NA, 0.80, 0.90, 0.95)   # NA = no filter; each is run and compared in the Cutoff_sensitivity table
## ============================================
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, paste0(pre, "console_output.txt")), split = TRUE)
find_file <- function(p) { if (file.exists(p)) return(p); h <- list.files(work_dir, paste0("^", gsub("([.])", "\\\\\\1", basename(p)), "$"), recursive = TRUE, full.names = TRUE); if (length(h)) h[1] else stop("not found: ", p) }
rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }

## ---- 1. selections, habit, platform, marker columns (same rules as the original script) ----
mx   <- find_file(master_xlsx)
rawS <- as.data.table(read_excel(mx, sheet = "Raw_AllSelections", skip = 2, .name_repair = "minimal")); rawS[, Selection := trimws(as.character(Selection))]
rawS <- rawS[Selection != "APF_630T" & !is.na(Selection) & Selection != "Selection"]
mapS <- as.data.table(read_excel(mx, sheet = "Marker_Column_Map", skip = 2, .name_repair = "minimal")); mapS[, Selection := trimws(as.character(mapS$Selection))]
col_use <- trimws(as.character(mapS[["Seq name (marker column used in GWAS)"]]))
keepv   <- tolower(as.character(mapS[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes")
G <- fread(find_file(marker_file), header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
G <- G[Chrom %in% paste0("Ra0", 1:7)]; G <- G[!duplicated(paste(Chrom, Position))]

## ---- 2. per-marker CaptureSeq-vs-FlexSeq concordance (computed on the RAW columns, before any column swapping) ----
txt <- as.character(mapS[["Other marker columns for the same genotype (missing %, concordance r)"]])
pl  <- list()
for (i in seq_len(nrow(mapS))) {
  if (is.na(txt[i])) next
  hits <- regmatches(txt[i], gregexpr("[^;() ]+ \\(missing [0-9.]+%, r=[0-9.]+", txt[i]))[[1]]
  base <- if (mapS$Selection[i] %in% names(G)) mapS$Selection[i] else col_use[i]
  for (s in hits) { nm_ <- sub(" \\(.*$", "", s); r_ <- as.numeric(sub(".*r=", "", s))
    if (base %in% names(G) && nm_ %in% names(G) && nm_ != base && r_ >= PAIR_R_MIN && r_ <= PAIR_R_MAX)
      pl[[length(pl) + 1]] <- data.table(Selection = mapS$Selection[i], column_a = base, column_b = nm_, r_reported = r_) }
}
pairs <- unique(rbindlist(pl)); pairs <- pairs[!duplicated(paste(pmin(column_a, column_b), pmax(column_a, column_b)))]
if (nrow(pairs) < 5) stop("Fewer than 5 cross-platform duplicate pairs found in Marker_Column_Map -- cannot compute per-marker concordance.")
ca <- pairs$column_a; cb <- pairs$column_b
PA <- rnd(as.matrix(G[, ..ca])); PB <- rnd(as.matrix(G[, ..cb]))
called  <- !is.na(PA) & !is.na(PB)
n_pairs <- rowSums(called); n_agree <- rowSums(PA == PB & called, na.rm = TRUE)
conc    <- ifelse(n_pairs > 0, n_agree / n_pairs, NA_real_)
pairs[, exact_match_all_markers := round(colSums(PA == PB & called, na.rm = TRUE) / colSums(called), 3)]
cat("Cross-platform duplicate pairs used to score markers:", nrow(pairs), "| mean exact match per pair:", round(mean(pairs$exact_match_all_markers), 3), "\n")
pass_conc <- function(cut) if (is.na(cut)) rep(TRUE, nrow(G)) else (n_pairs >= MIN_PAIRS & !is.na(conc) & conc >= cut) | (KEEP_UNTESTABLE & n_pairs < MIN_PAIRS)
cat("Markers in file:", nrow(G), "| testable (>= ", MIN_PAIRS, " pairs with calls):", sum(n_pairs >= MIN_PAIRS), "| concordance quantiles (testable):\n", sep = "")
print(round(quantile(conc[n_pairs >= MIN_PAIRS], c(0.05, 0.1, 0.19, 0.25, 0.5, 0.75)), 3))

## ---- 3. genotype set (column swap done AFTER the pair concordance above) ----
sel <- rawS$Selection
if (DROP_CLONES) sel <- setdiff(sel, mapS$Selection[!keepv])
for (i in which(col_use != mapS$Selection & col_use %in% names(G) & mapS$Selection %in% sel)) set(G, j = mapS$Selection[i], value = G[[col_use[i]]])
samples <- intersect(sel, names(G))
habit <- trimws(as.character(rawS$Habit[match(samples, rawS$Selection)])); habit[!(habit %in% c("PF", "FF"))] <- NA_character_
plat  <- trimws(as.character(mapS[["Platform of that column"]][match(samples, mapS$Selection)])); plat[is.na(plat) | plat == ""] <- "CaptureSeq"
flexonly <- plat == "FlexSeq"
cat("Genotypes:", length(samples), "| PF", sum(habit == "PF", na.rm = TRUE), "| FF", sum(habit == "FF", na.rm = TRUE), "| unknown", sum(is.na(habit)),
    "| FlexSeq-only", sum(flexonly), "| CaptureSeq (alone or with Flex repeat)", sum(!flexonly), "\n")
M <- rnd(as.matrix(G[, ..samples]))
partner <- setNames(rep(NA_character_, length(samples)), samples)
dc <- tryCatch(as.data.table(read_excel(mx, sheet = "Duplicate_Check", skip = 2, .name_repair = "minimal")), error = function(e) NULL)
if (!is.null(dc) && all(c("Column_A", "Column_B", "Type") %in% names(dc))) {
  dc <- dc[grepl("IDENTICAL CLONE", Type, ignore.case = TRUE)]
  for (i in seq_len(nrow(dc))) { a <- trimws(dc$Column_A[i]); b <- trimws(dc$Column_B[i])
    if (a %in% samples) partner[a] <- ifelse(b %in% samples, b, paste0(b, " (not in this set)")); if (b %in% samples) partner[b] <- ifelse(a %in% samples, a, paste0(a, " (not in this set)")) }
}

## ---- 4. helpers: PCA on a marker set, then k-means -> DAPC ----
frq  <- rowMeans(M, na.rm = TRUE) / 4; miss <- rowMeans(is.na(M))
base_ok <- is.finite(frq) & frq >= MIN_MAF & frq <= 1 - MIN_MAF & miss <= MAX_MISS
prep <- function(use) {
  X <- t(M[use, , drop = FALSE]) / 4; rownames(X) <- samples
  cm <- colMeans(X, na.rm = TRUE); nas <- which(is.na(X), arr.ind = TRUE); if (nrow(nas)) X[nas] <- cm[nas[, 2]]
  X <- X[, apply(X, 2, sd) > 0, drop = FALSE]
  pc <- prcomp(X, center = TRUE, scale. = FALSE); n_pca <- min(N_PCA, ncol(pc$x), nrow(X) - 1)
  list(pc = pc, PCs = pc$x[, seq_len(n_pca), drop = FALSE], n_pca = n_pca, var = 100 * pc$sdev^2 / sum(pc$sdev^2), n_markers = ncol(X))
}
cluster_dapc <- function(P0) {
  set.seed(SEED)
  if (HAVE_ADEGENET) {
    fc  <- find.clusters(P0$PCs, n.clust = K, n.pca = P0$n_pca, scale = FALSE)
    ord <- names(sort(table(fc$grp), decreasing = TRUE)); grp <- factor(match(as.character(fc$grp), ord), levels = seq_len(K))
    dp  <- dapc(P0$PCs, grp = grp, n.pca = P0$n_pca, n.da = K - 1, center = TRUE, scale = FALSE)
    LD  <- as.matrix(dp$ind.coord)[, seq_len(K - 1), drop = FALSE]; P <- as.matrix(dp$posterior)[, as.character(seq_len(K)), drop = FALSE]
  } else {
    km  <- kmeans(P0$PCs, centers = K, nstart = 25, iter.max = 1e5)
    ord <- order(table(km$cluster), decreasing = TRUE); grp <- factor(match(km$cluster, ord), levels = seq_len(K))
    fit <- MASS::lda(P0$PCs, grouping = grp); LD <- predict(fit)$x[, seq_len(K - 1), drop = FALSE]; P <- predict(fit)$posterior[, as.character(seq_len(K)), drop = FALSE]
  }
  colnames(LD) <- paste0("LD", seq_len(K - 1)); colnames(P) <- paste0("P_cluster", seq_len(K))
  list(cl = as.integer(as.character(grp)), LD = LD, P = P)
}
cat("Method:", if (HAVE_ADEGENET) "adegenet find.clusters + dapc" else "base R k-means + MASS::lda (adegenet not installed)", "\n")

## ---- 5. BEFORE (all PCA-eligible markers, as in the original run) and AFTER (concordant markers only) ----
use_all <- which(base_ok);                            P_all <- prep(use_all); D_all <- cluster_dapc(P_all)
keep_m  <- pass_conc(CONC_CUTOFF)
use_flt <- which(base_ok & keep_m);                   P_flt <- prep(use_flt); D_flt <- cluster_dapc(P_flt)
cat(sprintf("\nMarkers eligible for PCA (MAF/missingness): %d | after concordance filter (>= %.2f, >= %d pairs): %d  (%.1f%% removed)\n",
            length(use_all), CONC_CUTOFF, MIN_PAIRS, length(use_flt), 100 * (1 - length(use_flt) / length(use_all))))
gap <- function(P0) { p1 <- P0$pc$x[, 1]; c(mean_PC1_FlexSeq_only = mean(p1[flexonly]), mean_PC1_others = mean(p1[!flexonly]), gap = mean(p1[flexonly]) - mean(p1[!flexonly]), gap_in_SDs = (mean(p1[flexonly]) - mean(p1[!flexonly])) / sd(p1[!flexonly])) }
cat("PC1 platform gap BEFORE filter:\n"); print(round(gap(P_all), 2)); cat("PC1 platform gap AFTER filter:\n"); print(round(gap(P_flt), 2))

## ---- 6. cutoff sensitivity (k-means K = 3 on the PCs, so every row is comparable) ----
sens <- rbindlist(lapply(SENS_CUTOFFS, function(ct) {
  u <- which(base_ok & pass_conc(ct)); P0 <- prep(u); set.seed(SEED); km <- kmeans(P0$PCs, centers = K, nstart = 10, iter.max = 1e5); g <- gap(P0)
  tf <- table(km$cluster[flexonly]); topc <- as.integer(names(which.max(tf)))
  data.table(Concordance_cutoff = ifelse(is.na(ct), "none (all markers)", sprintf("%.2f", ct)), n_markers = P0$n_markers, PC1_percent_variance = round(P0$var[1], 1),
             PC1_gap_FlexSeq_vs_others = round(g["gap"], 2), PC1_gap_in_SDs = round(g["gap_in_SDs"], 1),
             cluster_sizes = paste(sort(as.integer(table(km$cluster)), decreasing = TRUE), collapse = " / "),
             pct_FlexSeq_only_in_their_main_cluster = round(100 * max(tf) / sum(flexonly), 0), pct_of_that_cluster_that_is_FlexSeq_only = round(100 * max(tf) / sum(km$cluster == topc), 0))
}))
cat("\n=== CUTOFF SENSITIVITY (k-means, K =", K, ") ===\n"); print(as.data.frame(sens), row.names = FALSE)

## ---- 7. BIC for K = 1..10: all markers (before) vs concordant markers (after) -- does the K = 3 'elbow' survive without the platform group? ----
bic_for <- function(P0) {
  b <- NULL
  if (HAVE_ADEGENET) b <- tryCatch({ set.seed(SEED); fcb <- find.clusters(P0$PCs, n.pca = P0$n_pca, scale = FALSE, max.n.clust = 10, choose.n.clust = FALSE, criterion = "diffNgroup"); as.numeric(fcb$Kstat)[1:10] }, error = function(e) NULL)
  if (is.null(b) || anyNA(b)) { n <- nrow(P0$PCs); set.seed(SEED)   # same formula as adegenet: n*log(WSS/n) + K*log(n)
    b <- sapply(1:10, function(k) { w <- if (k == 1) sum(scale(P0$PCs, scale = FALSE)^2) else kmeans(P0$PCs, centers = k, nstart = 10, iter.max = 1e5)$tot.withinss; n * log(w / n) + k * log(n) }) }
  round(b, 1)
}
bic <- data.table(K = 1:10, BIC_all_markers = bic_for(P_all), BIC_filtered_markers = bic_for(P_flt))
bic[, drop_all_markers := c(NA, round(diff(BIC_all_markers), 1))][, drop_filtered_markers := c(NA, round(diff(BIC_filtered_markers), 1))]
cat("\n=== BIC, K = 1..10 (lower = better; look for where the drop levels off) ===\n"); print(as.data.frame(bic), row.names = FALSE)
cat("\nBIC K1-10, all markers:     ", paste(bic$BIC_all_markers, collapse = ", "), "\n")
cat("BIC K1-10, filtered markers:", paste(bic$BIC_filtered_markers, collapse = ", "), "\n")
cat("Largest single drop on the filtered markers is K =", which.min(bic$drop_filtered_markers), "(", min(bic$drop_filtered_markers, na.rm = TRUE), "); next-largest drop:", sort(bic$drop_filtered_markers)[2], "\n")

## ---- 8. tables for the filtered run ----
LD <- D_flt$LD; ldn <- colnames(LD); P <- D_flt$P; cl <- D_flt$cl; pc <- P_flt$pc; pc_var <- P_flt$var
coord <- data.table(Genotype = samples, Cluster = cl, Habit = ifelse(is.na(habit), "unknown", habit), Platform = plat, Unfiltered_run_cluster = D_all$cl, Identical_DNA_partner = unname(partner),
                    PC1 = round(pc$x[, 1], 3), PC2 = round(pc$x[, 2], 3), PC3 = round(pc$x[, 3], 3), as.data.table(round(LD, 3)), as.data.table(round(P, 4)))
coord[, Max_membership := round(do.call(pmax, .SD), 3), .SDcols = grep("^P_cluster", names(coord))]
setorder(coord, Cluster, -Max_membership)
summ <- coord[, c(list(n = .N, n_PF = sum(Habit == "PF"), n_FF = sum(Habit == "FF"), n_unknown = sum(Habit == "unknown"), n_FlexSeq_only = sum(Platform == "FlexSeq"),
                       mean_PC1 = round(mean(PC1), 3), mean_PC2 = round(mean(PC2), 3)), setNames(lapply(.SD, function(v) round(mean(v), 3)), paste0("mean_", ldn)),
                       list(n_membership_ge_0.9 = sum(Max_membership >= 0.9), n_membership_lt_0.9 = sum(Max_membership < 0.9), mean_max_membership = round(mean(Max_membership), 3))), by = Cluster, .SDcols = ldn][order(Cluster)]
cent <- coord[, c(list(PC1 = round(mean(PC1), 3), PC2 = round(mean(PC2), 3), PC3 = round(mean(PC3), 3)), setNames(lapply(.SD, function(v) round(mean(v), 3)), ldn)), by = Cluster, .SDcols = ldn][order(Cluster)]
plat_tab <- as.data.table(as.data.frame.matrix(table(Cluster = coord$Cluster, Platform = coord$Platform)), keep.rownames = "Cluster")
ba <- as.data.table(as.data.frame.matrix(table(Filtered_run_cluster = coord$Cluster, Unfiltered_run_cluster = coord$Unfiltered_run_cluster)), keep.rownames = "Filtered_run_cluster")
cat("\n=== CLUSTER SUMMARY, FILTERED MARKERS (K = ", K, "; cluster 1 = largest) ===\n", sep = ""); print(summ)
cat("\n=== CLUSTER CENTROIDS ===\n"); print(cent)
cat("\nPF / FF within clusters:\n"); print(table(Cluster = coord$Cluster, Habit = coord$Habit))
cat("\nSequencing platform within clusters (FlexSeq = FlexSeq-only genotypes; if the artifact is gone they spread across clusters):\n"); print(table(Cluster = coord$Cluster, Platform = coord$Platform))
cat("\nFiltered-run cluster (rows) vs unfiltered-run cluster (columns):\n"); print(table(Filtered = coord$Cluster, Unfiltered = coord$Unfiltered_run_cluster))
if (any(!is.na(partner))) {
  pr <- coord[!is.na(Identical_DNA_partner), .(Genotype, Cluster, Identical_DNA_partner)]
  pr[, Partner_cluster := coord$Cluster[match(sub(" \\(not in this set\\)", "", Identical_DNA_partner), coord$Genotype)]]
  cat("\nIdentical-DNA names and their clusters (a pair should be in the same cluster):\n"); print(as.data.frame(pr[order(Identical_DNA_partner)]), row.names = FALSE)
}
mk <- data.table(Marker = G$Marker, Chrom = G$Chrom, Position = G$Position, n_pairs_with_calls = n_pairs, concordance = round(conc, 3),
                 passes_filter = keep_m, eligible_for_PCA_MAF_missing = base_ok, used_in_filtered_run = seq_len(nrow(G)) %in% use_flt)
tabs <- list(Genotype_coordinates = coord, Cluster_summary = summ, Cluster_centroids = cent, Platform_by_cluster = plat_tab, Before_vs_after = ba,
             Cutoff_sensitivity = sens, BIC_K1to10 = bic, Pairs_used = pairs)
xl_tabs <- tabs[c("Genotype_coordinates", "Cluster_summary", "Cluster_centroids", "BIC_K1to10")]
xl_tabs$Genotype_coordinates <- copy(xl_tabs$Genotype_coordinates)[, Unfiltered_run_cluster := NULL]   # workbook to attach = same columns as the K = 3 workbook + Platform (Unfiltered_run_cluster stays in the .csv)
xl_tabs$BIC_K1to10 <- xl_tabs$BIC_K1to10[, .(K, BIC_all_markers, BIC_filtered_markers, change_all_markers = drop_all_markers, change_filtered_markers = drop_filtered_markers)]
writexl::write_xlsx(lapply(xl_tabs, as.data.frame), file.path(out_dir, paste0(pre, "coordinates.xlsx")))   # the workbook to attach: same 3 sheets as the K = 3 workbook + BIC (the other tables are saved as .csv copies)
for (nm in names(tabs)) fwrite(tabs[[nm]], file.path(out_dir, paste0(pre, nm, ".csv")))
fwrite(mk, file.path(out_dir, paste0(pre, "Marker_concordance.csv")))

## ---- 9. figures ----
CLUS_COL <- c("#0072B2", "#D55E00", "#009E73")[seq_len(K)]
cc <- coord[match(samples, Genotype)]; col_cl <- CLUS_COL[cc$Cluster]; clone <- !is.na(cc$Identical_DNA_partner)
draw <- function(own = TRUE) {
  if (own) { op <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1), las = 1); on.exit(par(op)) }
  yA <- if (K >= 3) cc$LD2 else cc$PC2; yC <- if (K >= 3) cent$LD2 else cent$PC2   # with K = 2 there is only one discriminant axis, so PC2 is used for the vertical spread
  plot(cc$LD1, yA, col = adjustcolor(col_cl, 0.7), pch = 16, cex = 1, xlab = "Discriminant axis 1 (LD1)", ylab = if (K >= 3) "Discriminant axis 2 (LD2)" else "PC2 (spread only; DAPC has one axis at K = 2)",
       main = sprintf("DAPC discriminant space (K = %d), markers with concordance >= %.2f", K, CONC_CUTOFF), bty = "l", cex.main = 0.95)
  if (any(clone)) points(cc$LD1[clone], yA[clone], pch = 1, cex = 1.7, col = "black", lwd = 1)
  text(cent$LD1, yC, labels = cent$Cluster, cex = 1.6, font = 2)
  legend("topright", bty = "n", pch = c(rep(16, K), if (any(clone)) 1), col = c(CLUS_COL, if (any(clone)) "black"), cex = 0.85,
         legend = c(sprintf("Cluster %d (n = %d)", seq_len(K), summ$n), if (any(clone)) "member of an identical-DNA pair"))
  xl <- sprintf("PC1 (%.1f%%)", pc_var[1]); yl <- sprintf("PC2 (%.1f%%)", pc_var[2])
  plot(cc$PC1, cc$PC2, col = adjustcolor(col_cl, 0.7), pch = 16, xlab = xl, ylab = yl, main = "PCA colored by DAPC cluster", bty = "l")
  text(cent$PC1, cent$PC2, labels = cent$Cluster, cex = 1.6, font = 2)
  hc <- ifelse(cc$Habit == "PF", "#D55E00", ifelse(cc$Habit == "FF", "#0072B2", "grey35")); hp <- ifelse(cc$Habit == "unknown", 17, 16)
  plot(cc$PC1, cc$PC2, col = adjustcolor(hc, 0.7), pch = hp, cex = ifelse(cc$Habit == "unknown", 1.8, 1), xlab = xl, ylab = yl, main = "PCA colored by habit", bty = "l")
  legend("topright", bty = "n", pch = c(16, 16, 17), col = c("#D55E00", "#0072B2", "grey35"), legend = c("PF", "FF", "unknown habit"), cex = 0.85)
}
draw(); png(file.path(out_dir, paste0(pre, "clusters.png")), width = 4200, height = 1500, res = 250); draw(); dev.off()
PLAT_COL <- c(CaptureSeq = "grey55", "CaptureSeq+FlexSeq" = "#E69F00", FlexSeq = "#CC79A7")
draw2 <- function(own = TRUE) {
  if (own) { op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), las = 1); on.exit(par(op)) }
  for (w in c("all", "flt")) { P0 <- if (w == "all") P_all else P_flt; pcol <- PLAT_COL[plat]
    plot(P0$pc$x[, 1], P0$pc$x[, 2], col = adjustcolor(pcol, 0.75), pch = 16, xlab = sprintf("PC1 (%.1f%%)", P0$var[1]), ylab = sprintf("PC2 (%.1f%%)", P0$var[2]), bty = "l",
         main = if (w == "all") sprintf("BEFORE: all %d markers", P0$n_markers) else sprintf("AFTER: %d markers with concordance >= %.2f", P0$n_markers, CONC_CUTOFF), cex.main = 0.95)
    if (w == "all") legend("topright", bty = "n", pch = 16, col = PLAT_COL, legend = names(PLAT_COL), cex = 0.85) }
}
draw3 <- function(own = TRUE) {
  if (own) { op <- par(mar = c(4.5, 4.5, 3, 1), las = 1); on.exit(par(op)) }
  yl <- range(c(bic$BIC_all_markers, bic$BIC_filtered_markers))
  plot(bic$K, bic$BIC_all_markers, type = "b", pch = 16, col = "grey50", ylim = yl, xlab = "Number of clusters (K)", ylab = "BIC (lower = better)", main = "BIC by K: all markers vs concordant markers", bty = "l")
  lines(bic$K, bic$BIC_filtered_markers, type = "b", pch = 16, col = "#0072B2"); points(K, bic$BIC_filtered_markers[bic$K == K], pch = 1, cex = 2.4, lwd = 2, col = "red")
  legend("topright", bty = "n", pch = 16, lty = 1, col = c("grey50", "#0072B2"), legend = c("all markers (before)", sprintf("concordance >= %.2f (after)", CONC_CUTOFF)), cex = 0.9)
}
## one summary figure for the email: top row = the K = 2 clusters (as above); bottom row = platform before / after the marker filter, and BIC by K
draw_summary <- function() { op <- par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1), las = 1); on.exit(par(op)); draw(FALSE); draw2(FALSE); draw3(FALSE) }
draw_summary(); png(file.path(out_dir, paste0(pre, "summary.png")), width = 4200, height = 2900, res = 250); draw_summary(); dev.off()
cat("\nSaved to:", out_dir, "\n  ", pre, "clusters.png | ", pre, "summary.png (the one to attach) | ", pre, "coordinates.xlsx (+ .csv copies) | ", pre, "Marker_concordance.csv | ", pre, "console_output.txt\n", sep = ""); sink()
