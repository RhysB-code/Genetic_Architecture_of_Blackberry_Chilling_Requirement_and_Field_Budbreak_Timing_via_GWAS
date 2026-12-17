## =====================================================================================================================
## CH2_Rescue_and_Reanalyze_GWAS.R   -- ONE script (M.eff Bonferroni version, NO permutations, NO plots):
##   1) builds the 12,740-marker rescued set; 2) fits the GWAS on BOTH the original 9,468 and the rescued 12,740 markers with the same model and the
##   M.eff Bonferroni threshold (alpha 0.05); 3) compares the -log10(p) scores and the PEAK MARKERS (positions, scores, R2).
##   source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Rescue_and_Reanalyze_GWAS.R")
## NEEDS in <work_dir>:  GENO_Inputs_Seq_Files/Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv, CH2_GWAS_markers_9468.txt, Final_GWAS_noLug/CH2_Final_state.rds,
##   a workbook with the Marker_Pairs sheet (checkinput.xlsx), packages data.table, readxl, writexl, GWASpoly.
## WRITES:  Thesis_Figures/Shared_markers_GWASready_RESCUED.csv (+ flag table);  Final_GWAS_MEFF_ORIGINAL/ and Final_GWAS_MEFF_RESCUED/ (per-run results; finished runs are skipped if you re-run)
##          Final_GWAS_MEFF_RESCUED/CH2_Rescued_vs_Original_Comparison.xlsx
## OPTIONS (set before source):  SKIP_RUN <- TRUE (only compare) | ONLY_RUNS <- c("BB10_pooled") (test one run) | N_CORES <- 4 | work_dir <- "..."
## Q (Cluster_2) is kept FIXED from the state file. Your permutation results are not touched.
## When it finishes, paste the block between  COPY FROM HERE  and  END OF COPY  back to Claude.
## =====================================================================================================================
suppressMessages({ library(data.table); library(readxl) }); if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
if (!exists("work_dir")) work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
if (!exists("SKIP_RUN")) SKIP_RUN <- FALSE
find_in <- function(name, base = work_dir) { h <- list.files(base, paste0("^", gsub("([.])", "\\\\\\1", name), "$"), recursive = TRUE, full.names = TRUE); if (!length(h)) stop("Not found under ", base, ": ", name); h[1] }
OLD_DIR <- file.path(work_dir, "Final_GWAS_MEFF_ORIGINAL"); NEW_DIR <- file.path(work_dir, "Final_GWAS_MEFF_RESCUED")
if (exists("TEST_NEW_DIR")) NEW_DIR <- TEST_NEW_DIR
dir.create(NEW_DIR, recursive = TRUE, showWarnings = FALSE); dir.create(OLD_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- PART 1. Build the rescued marker set (no plots) -----------------------------------------
## paths
base   <- work_dir
ov_csv <- file.path(base, "GENO_Inputs_Seq_Files/Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
master <- file.path(base, "PHENO_MasterSheet_CURRENT.xlsx")          # sheet "Marker_Pairs"
outdir <- file.path(base, "Thesis_Figures"); dir.create(outdir, showWarnings = FALSE)
if (exists("PATH_OVERRIDE")) eval(PATH_OVERRIDE)   # (testing hook)

## ---- 2. SETTINGS ----------------------------------------------------------------------------
MIN_PAIRS   <- 10      # pairs with calls at a marker
EXACT_MIN   <- 0.90    # current rule: exact-match concordance
WITHIN1_MIN <- 0.90    # NEW rule: share of pairs within 1 dosage unit
WIN_CHR <- "Ra03"; WIN_FROM <- 28.25e6; WIN_TO <- 38.17e6   # platform-collapsed window
COLLAPSE_FRAC <- 0.95  # genotype is "collapsed" if >= 95% of its window calls are dosage 1

## ---- 3. DATA ----------------------------------------------------------------------------------
ov <- fread(ov_csv)
M  <- as.matrix(ov[, -(1:3)]); rownames(M) <- ov$Marker; M <- round(M)     # dosages 0-4
## the Marker_Pairs sheet (22 duplicate pairs) is in checkinput.xlsx in your folder; any workbook in work_dir that has a sheet of that name is accepted
cand <- unique(c(master, file.path(base, "checkinput.xlsx"), list.files(base, "\\.xlsx$", full.names = TRUE)))
cand <- cand[file.exists(cand) & !grepl("~\\$", basename(cand))]
pairs_xlsx <- NULL; for (cf_ in cand) { sh_ <- tryCatch(excel_sheets(cf_), error = function(e) character(0)); if ("Marker_Pairs" %in% sh_) { pairs_xlsx <- cf_; break } }
if (is.null(pairs_xlsx)) stop("No workbook with a 'Marker_Pairs' sheet found in ", base)
cat("Marker_Pairs read from:", pairs_xlsx, "\n")
mp <- as.data.frame(read_excel(pairs_xlsx, sheet = "Marker_Pairs", col_names = FALSE, .name_repair = "minimal"))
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
rm(M, Mf, A, B, both, ov, Mout); invisible(gc())


## ---------------- PART 2. GWAS on BOTH marker sets with the M.eff Bonferroni threshold (NO permutations, no figures) ----------------
## Same model as your permutation script: GWASpoly ploidy 4, Q = Cluster_2 (fixed, from the state file), LOCO kinship, MAF 0.05, geno.freq 0.98, additive + 1-dom.
## The ORIGINAL 9,468 markers are re-fitted here too so both sets use the same threshold method (scores are the same as your earlier runs).
if (!SKIP_RUN) {
  suppressMessages(library(GWASpoly)); library(parallel)
  N_CORES <- if (exists("N_CORES")) N_CORES else max(1L, parallel::detectCores() - 1L)
  MODELS <- c("additive", "1-dom"); MIN_MAF <- 0.05; MAX_GENO_FREQ <- 0.98; LEVEL <- 0.05; LOCUS_WINDOW <- 10e6; PEAK_WINDOW <- 1e6; REAL_CHROMS <- paste0("Ra0", 1:7)
  rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }
  ST <- readRDS(find_in("CH2_Final_state.rds")); ph_q <- as.data.table(ST$ph_q); samples <- ST$samples; RUNS <- ST$RUNS$Run
  if (exists("ONLY_RUNS")) RUNS <- intersect(RUNS, ONLY_RUNS)
  cluster_loci <- function(d, window) {   # greedy: best marker -> everything within `window` on the same chromosome belongs to it
    d <- copy(d); out <- list()
    while (nrow(d)) { i <- which.max(d$score); L <- d[i]; inw <- d[Chrom == L$Chrom & abs(Position - L$Position) <= window]
      out[[length(out) + 1]] <- data.table(Chrom = L$Chrom, Start_bp = min(inw$Position), End_bp = max(inw$Position), N_sig_markers = uniqueN(inw$Marker), Lead_marker = L$Marker, Lead_position = L$Position,
                                           Model = L$model, Lead_score = L$score, Thresh = L$thr, Lead_marker_dosage_note = "")
      d <- d[!(Chrom == L$Chrom & abs(Position - L$Position) <= window)] }
    if (length(out)) rbindlist(out)[, Lead_marker_dosage_note := NULL][order(Chrom, Lead_position)] else NULL }

  build_geno <- function(csv, keep_file = NULL) {
    G <- fread(csv, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
    G <- G[Chrom %in% REAL_CHROMS]; G <- G[!duplicated(paste(Chrom, Position))]
    if (length(ms <- setdiff(samples, names(G)))) stop("Genotypes missing from the marker file: ", paste(ms, collapse = ", "))
    if (!is.null(keep_file)) G <- G[Marker %in% trimws(readLines(keep_file))]
    Gd <- cbind(G[, .(Marker, Chrom, Position)], as.data.table(rnd(as.matrix(G[, ..samples])))); f <- tempfile(fileext = ".csv"); fwrite(Gd, f); list(file = f, n = nrow(Gd)) }

  fit_set <- function(gfile, outdir, label) {
    cdir <- file.path(outdir, "cache"); dir.create(cdir, recursive = TRUE, showWarnings = FALSE); out <- list()
    for (rid in RUNS) { cf <- file.path(cdir, paste0("perm_", rid, ".rds"))
      if (file.exists(cf)) { cat(label, rid, ": loaded from earlier run\n"); next }
      ok <- is.finite(ph_q[[rid]]); pdt <- data.table(Genotype = ph_q$Genotype[ok]); pdt[, (rid) := ph_q[[rid]][ok]]; pdt[, Cluster_2 := ph_q$Cluster_2[ok]]; pf <- tempfile(fileext = ".csv"); fwrite(pdt, pf, na = "NA")
      dat <- suppressMessages(read.GWASpoly(ploidy = 4, pheno.file = pf, geno.file = gfile, format = "numeric", n.traits = 1, delim = ",")); dat <- suppressMessages(set.K(dat, LOCO = TRUE))
      prm <- set.params(MAF = MIN_MAF, geno.freq = MAX_GENO_FREQ, fixed = "Cluster_2", fixed.type = "numeric")
      fit <- suppressMessages(GWASpoly(data = dat, models = MODELS, traits = rid, params = prm, n.core = N_CORES, quiet = TRUE))
      fit <- suppressMessages(set.threshold(fit, method = "M.eff", level = LEVEL))
      mnames <- colnames(fit@scores[[rid]]); th <- fit@threshold
      thr <- if (is.matrix(th)) th[rid, mnames] else if (is.list(th)) unlist(th[[rid]])[mnames] else th[mnames]; thr <- setNames(as.numeric(thr), mnames)
      mp <- as.data.frame(fit@map); names(mp)[1:3] <- c("Marker", "Chrom", "Position"); mp$Chrom <- as.character(mp$Chrom); mp$Position <- as.numeric(mp$Position); raw <- as.data.frame(fit@scores[[rid]])
      df <- rbindlist(lapply(mnames, function(m) data.table(Marker = mp$Marker, Chrom = mp$Chrom, Position = mp$Position, score = raw[[m]], model = m, thr = thr[[m]])))[is.finite(score)]
      sig <- df[score >= thr]; loci <- if (nrow(sig)) cluster_loci(sig, LOCUS_WINDOW) else NULL; peaks <- if (nrow(sig)) cluster_loci(sig, PEAK_WINDOW) else NULL
      r2f <- function(L) { if (is.null(L)) return(L); L$R2 <- NA_real_; L$R2_pval <- NA_real_
        for (i in seq_len(nrow(L))) { q <- data.frame(Marker = L$Lead_marker[i], Model = L$Model[i], stringsAsFactors = FALSE)
          fq <- tryCatch(fit.QTL(fit, trait = rid, qtl = q, fixed = data.frame(Effect = "Cluster_2", Type = "numeric", stringsAsFactors = FALSE)), error = function(e) NULL)
          if (!is.null(fq)) { L$R2[i] <- fq$R2[1]; L$R2_pval[i] <- fq$pval[1] } }
        L }
      res <- list(rid = rid, n = sum(ok), thr = thr, df = df, loci = r2f(loci), peaks = r2f(peaks), n_markers = nrow(mp)); saveRDS(res, cf)
      cat(sprintf("%s %-11s n = %d | markers %d | M.eff thresholds: %s | significant markers: %d\n", label, rid, sum(ok), nrow(mp), paste(sprintf("%s %.2f", names(thr), thr), collapse = ", "), nrow(sig))) } }

  g_old <- build_geno(find_in("Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv"), find_in("CH2_GWAS_markers_9468.txt"))
  g_new <- build_geno(file.path(outdir, "Shared_markers_GWASready_RESCUED.csv"))
  cat("Original markers:", g_old$n, "| rescued markers:", g_new$n, "\n")
  fit_set(g_old$file, OLD_DIR, "ORIGINAL"); fit_set(g_new$file, NEW_DIR, "RESCUED")
  unlink(c(g_old$file, g_new$file)); rm(list = intersect(c("ST", "ph_q"), ls()))
}

## ---------------- PART 3. Compare ORIGINAL vs RESCUED ----------------
lam <- function(s) { s <- s[is.finite(s)]; if (length(s) < 20) NA_real_ else median(qchisq(10^(-s), 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
load_set <- function(dir) { f <- list.files(file.path(dir, "cache"), "^perm_.*\\.rds$", full.names = TRUE); out <- lapply(f, readRDS); names(out) <- gsub("^perm_|\\.rds$", "", basename(f)); out[!sapply(out, function(z) is.null(z$df))] }
O <- load_set(OLD_DIR); N <- load_set(NEW_DIR); runs <- intersect(names(O), names(N)); if (!length(runs)) stop("No finished runs to compare in ", NEW_DIR)
RUNORD <- c("BB10_pooled", "BB90_pooled", "Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both"); runs <- RUNORD[RUNORD %in% runs]

summ <- function(z, set) rbindlist(lapply(names(z$thr), function(m) { d <- z$df[model == m]
  data.table(Set = set, Run = z$rid, n_genotypes = z$n, Model = m, Markers_tested = nrow(d), Lambda = round(lam(d$score), 3), Threshold = round(unname(z$thr[[m]]), 2),
             Top_score = round(max(d$score), 2), Top_marker = d$Marker[which.max(d$score)], N_above = sum(d$score >= z$thr[[m]])) }))
S <- rbindlist(lapply(runs, function(r) rbind(summ(O[[r]], "Original 9,468"), summ(N[[r]], "Rescued 12,740"))))
vv <- c("Markers_tested", "Lambda", "Threshold", "Top_score", "N_above")
W <- merge(S[Set == "Original 9,468", c("Run", "Model", vv), with = FALSE], S[Set == "Rescued 12,740", c("Run", "Model", vv), with = FALSE], by = c("Run", "Model"), suffixes = c("_Original 9,468", "_Rescued 12,740"), sort = FALSE)

## loci (10 Mb): original vs rescued, matched when the lead markers are within 10 Mb on the same chromosome
LL <- rbindlist(lapply(runs, function(r) { a <- O[[r]]$loci; b <- N[[r]]$loci
  if (is.null(a)) a <- data.table(Chrom = character(), Lead_marker = character(), Lead_position = numeric(), Model = character(), Lead_score = numeric(), R2 = numeric())
  if (is.null(b)) b <- copy(a)[0]
  rbindlist(list(
   if (nrow(a)) rbindlist(lapply(seq_len(nrow(a)), function(i) { m <- b[Chrom == a$Chrom[i] & abs(Lead_position - a$Lead_position[i]) <= 10e6]
     data.table(Run = r, Status = if (nrow(m)) "in both" else "LOST after rescue", Chrom = a$Chrom[i], Orig_lead = a$Lead_marker[i], Orig_score = round(a$Lead_score[i], 2), Orig_R2 = round(a$R2[i], 3),
                New_lead = if (nrow(m)) m$Lead_marker[which.max(m$Lead_score)] else NA_character_, New_score = if (nrow(m)) round(max(m$Lead_score), 2) else NA_real_, New_R2 = if (nrow(m)) round(m$R2[which.max(m$Lead_score)], 3) else NA_real_) })),
   if (nrow(b)) rbindlist(lapply(seq_len(nrow(b)), function(i) { m <- a[Chrom == b$Chrom[i] & abs(Lead_position - b$Lead_position[i]) <= 10e6]
     if (nrow(m)) NULL else data.table(Run = r, Status = "NEW after rescue", Chrom = b$Chrom[i], New_lead = b$Lead_marker[i], New_score = round(b$Lead_score[i], 2), New_R2 = round(b$R2[i], 3)) }))
  ), fill = TRUE) }), fill = TRUE)

## markers in both sets: do the scores agree? ; markers only in the rescued set
SC <- rbindlist(lapply(runs, function(r) { a <- O[[r]]$df[model == "additive", .(Marker, so = score)]; b <- N[[r]]$df[model == "additive", .(Marker, sn = score)]; m <- merge(a, b, by = "Marker")
  data.table(Run = r, Markers_in_both = nrow(m), Pearson_r = round(cor(m$so, m$sn), 4), Mean_abs_change = round(mean(abs(m$sn - m$so)), 3), Max_score_gain = round(max(m$sn - m$so), 2), Max_score_loss = round(min(m$sn - m$so), 2),
             New_markers_tested = nrow(b) - nrow(m), New_markers_above_thr = sum(N[[r]]$df[model == "additive" & !(Marker %in% a$Marker)]$score >= N[[r]]$thr[["additive"]])) }))

## Ra03 28-38 Mb window
WIN <- rbindlist(lapply(runs, function(r) rbindlist(lapply(c("additive", "1-dom-alt", "1-dom-ref"), function(m) { f <- function(z, set) { d <- z$df[model == m & Chrom == "Ra03" & Position > 28.25e6 & Position < 38.17e6]
  data.table(Set = set, Run = r, Model = m, Markers_in_window = nrow(d), Max_score = if (nrow(d)) round(max(d$score), 2) else NA_real_, Best_marker = if (nrow(d)) d$Marker[which.max(d$score)] else NA_character_, N_above = if (nrow(d)) sum(d$score >= z$thr[[m]]) else 0L) }
  rbind(f(O[[r]], "Original"), f(N[[r]], "Rescued")) }))))


## PEAK MARKERS: does each peak move?  (1-Mb peaks and 10-Mb lead loci; matched to the nearest original peak on the same chromosome within 1 Mb / 10 Mb)
peak_cmp <- function(slot, win) rbindlist(lapply(runs, function(r) { a <- O[[r]][[slot]]; b <- N[[r]][[slot]]; if (is.null(a) && is.null(b)) return(NULL)
  rows <- list()
  if (!is.null(a)) for (i in seq_len(nrow(a))) { m <- if (is.null(b)) data.table() else b[Chrom == a$Chrom[i] & abs(Lead_position - a$Lead_position[i]) <= win]
    if (nrow(m)) { j <- which.min(abs(m$Lead_position - a$Lead_position[i])); rows[[length(rows) + 1]] <- data.table(Run = r, Chrom = a$Chrom[i], Orig_peak = a$Lead_marker[i], Orig_pos_bp = a$Lead_position[i], Orig_score = round(a$Lead_score[i], 2),
        New_peak = m$Lead_marker[j], New_pos_bp = m$Lead_position[j], New_score = round(m$Lead_score[j], 2), Shift_bp = m$Lead_position[j] - a$Lead_position[i], Same_marker = m$Lead_marker[j] == a$Lead_marker[i], Status = "peak in both") }
    else rows[[length(rows) + 1]] <- data.table(Run = r, Chrom = a$Chrom[i], Orig_peak = a$Lead_marker[i], Orig_pos_bp = a$Lead_position[i], Orig_score = round(a$Lead_score[i], 2), Status = "LOST after rescue") }
  if (!is.null(b)) for (i in seq_len(nrow(b))) { m <- if (is.null(a)) data.table() else a[Chrom == b$Chrom[i] & abs(Lead_position - b$Lead_position[i]) <= win]
    if (!nrow(m)) rows[[length(rows) + 1]] <- data.table(Run = r, Chrom = b$Chrom[i], New_peak = b$Lead_marker[i], New_pos_bp = b$Lead_position[i], New_score = round(b$Lead_score[i], 2), Status = "NEW after rescue") }
  rbindlist(rows, fill = TRUE) }), fill = TRUE)
PK10 <- peak_cmp("loci", 10e6); PK1 <- peak_cmp("peaks", 1e6)
writexl::write_xlsx(list(Peak_shift_10Mb_loci = as.data.frame(PK10), Peak_shift_1Mb_peaks = as.data.frame(PK1), Summary_by_run_model = as.data.frame(W), Long_summary = as.data.frame(S), Loci_10Mb = as.data.frame(LL), Score_agreement = as.data.frame(SC), Ra03_28_38Mb = as.data.frame(WIN)),
                    file.path(NEW_DIR, "CH2_Rescued_vs_Original_Comparison.xlsx"))
cat("\n#################### COPY FROM HERE ####################\n")
cat("Runs compared:", paste(runs, collapse = ", "), "\n\n"); print(W[, .(Run, Model, Mk_orig = `Markers_tested_Original 9,468`, Mk_resc = `Markers_tested_Rescued 12,740`, Lam_orig = `Lambda_Original 9,468`, Lam_resc = `Lambda_Rescued 12,740`,
  Thr_orig = `Threshold_Original 9,468`, Thr_resc = `Threshold_Rescued 12,740`, Top_orig = `Top_score_Original 9,468`, Top_resc = `Top_score_Rescued 12,740`, Above_orig = `N_above_Original 9,468`, Above_resc = `N_above_Rescued 12,740`)])
cat("\nPEAK MARKERS, 10-Mb loci (Shift_bp = new minus original position):\n"); print(PK10, row.names = FALSE); cat("\nPEAK MARKERS, 1-Mb peaks:\n"); print(PK1, row.names = FALSE)
cat("\nLoci (10 Mb) that changed:\n"); print(LL[Status != "in both"]); cat("\nLoci present in both (score / R2 change):\n"); print(LL[Status == "in both"])
cat("\nScore agreement on shared markers (additive):\n"); print(SC); cat("\nRa03 28-38 Mb window:\n"); print(WIN[N_above > 0 | Max_score >= 4])
cat("#################### END OF COPY ####################\n")
cat("Workbook:", file.path(NEW_DIR, "CH2_Rescued_vs_Original_Comparison.xlsx"), "\n")
