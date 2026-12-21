## CH2_Permutation_GWAS_13381.R -- FINAL RE-RUN (Dec 2026) on the separate-UpDog merged set: 13,381 shared SNPs (13,341 on Ra01-Ra07),
##   Q from the DAPC K = 2 redone on these markers (CH2_Prepare_13381_inputs.R). Identical method to CH2_Permutation_GWAS_RESCUED.R; no Ra03 masking.
##   NEEDS in work_dir: CH2_Final_state_13381.rds and Shared_markers_GWASready_13381.csv.  OUTPUT: <work_dir>/Final_GWAS_13381_permute
## =====================================================================================================================
## CH2_Permutation_GWAS_RESCUED.R   (Rhys Brock, MS thesis Ch. 2)      PRIMARY ANALYSIS: the 12,740-marker rescued shared-marker set
##     Windows:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Permutation_GWAS_RESCUED.R")
##     HPC:      sbatch run_ch2_permutation_RESCUED.sbatch     (or:  work_dir <- "/path/to/CH2_GWAS"; source(file.path(work_dir, "CH2_Permutation_GWAS_RESCUED.R")))
## WHAT IT DOES (same method as the earlier permutation script, only the marker set changes):
##   1. Fits the SAME 7 GWAS runs (field 10%, field 90%, Exp 1.1, 1.2, 2.1, 2.2, all four forcing studies), GWASpoly ploidy 4, Q + K (Q = Cluster_2 of
##      the K = 2 DAPC, read unchanged from CH2_Final_state.rds), LOCO kinship, MAF 0.05, geno.freq 0.98, ADDITIVE and 1-DOM models.
##   2. Significance threshold = GWASpoly random PERMUTATION test, 1000 iterations, genome-wide alpha = 0.05 (one threshold per run x model).
##   3. Loci (one lead per 10 Mb) and 1-Mb peaks; R2 of each lead marker = fit.QTL() on that single marker (Q fixed).
##   4. NO figures here. Manhattan/QQ plots and the master table are made afterwards by CH2_Plots_and_Master_Table.R from the cache this script writes.
## MARKERS: Shared_markers_GWASready_RESCUED.csv (made by CH2_Rescue_and_Reanalyze_GWAS.R; 12,740 markers; Ra03 28-38 Mb Flex-Seq calls that collapsed to dosage 1 are NA).
##          Every marker in that file is used (no second marker list). GWASpoly replaces NA by the marker's most common class, so the Ra03 window is exploratory.
## NEEDS (anywhere below work_dir):  CH2_Final_state.rds  and  Shared_markers_GWASready_RESCUED.csv
## RUN TIME: 1000 permutations x 7 runs, parallel, SAVED AFTER EVERY BATCH; stop and re-run any time (finished runs/batches are skipped). Quick test: N_PERM <- 20 before source().
## OUTPUT (<work_dir>/Final_GWAS_RESCUED_permute):  CH2_Permutation_Results_13381.xlsx and cache/perm_<run>.rds  (the cache is what the plot/table script reads)
## When it finishes, paste the block between  COPY FROM HERE  and  END OF COPY  back to Claude, and send the folder  Final_GWAS_RESCUED_permute/cache  (7 small .rds files).
## =====================================================================================================================
## one-time installs (needed on the HPC; skipped when already installed)
ulib <- Sys.getenv("R_LIBS_USER"); if (nzchar(ulib)) { dir.create(ulib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(ulib, .libPaths())) }
inst <- function(p) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
for (p in c("data.table", "remotes", "scam", "rrBLUP", "writexl")) inst(p)
if (!requireNamespace("GWASpoly", quietly = TRUE)) remotes::install_github("jendelman/GWASpoly", upgrade = "never")
suppressMessages({ library(data.table); library(GWASpoly); library(parallel) })

## ================= SETTINGS =================
## work_dir = the folder that holds the three input files (anywhere below it is fine). Set it yourself before source(), or leave it: the script tries, in order,
## $CH2_DIR, the Windows folder, the current R folder, ~/CH2_GWAS, ~/CH2 GWAS, $SCRATCH, and the home folder, and uses the first one where it finds CH2_Final_state.rds.
if (!exists("work_dir")) { cand <- c(Sys.getenv("CH2_DIR"), "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS", getwd(), "~/CH2_GWAS", "~/CH2 GWAS", Sys.getenv("SCRATCH"), "~")
  cand <- cand[nzchar(cand) & dir.exists(path.expand(cand))]; work_dir <- NULL
  for (cd in cand) if (length(list.files(path.expand(cd), "^CH2_Final_state_13381\\.rds$", recursive = TRUE))) { work_dir <- path.expand(cd); break }
  if (is.null(work_dir)) stop("Could not find CH2_Final_state_13381.rds. Set  work_dir <- \"/path/to/folder\"  (the folder that contains Final_GWAS_noLug/ and GENO_Inputs_Seq_Files/) and run again.") }
if (!exists("N_PERM"))   N_PERM   <- 1000                    # permutations per run (Margaret: 1000)
if (!exists("N_CORES"))  N_CORES  <- { sc <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", NA))); if (is.finite(sc)) sc else max(1L, parallel::detectCores() - 1L) }   # on a SLURM node: the cores you were allocated
find_in <- function(name, base = work_dir) { h <- list.files(base, paste0("^", gsub("([.])", "\\\\\\1", name), "$"), recursive = TRUE, full.names = TRUE); if (!length(h)) stop("Not found under ", base, ": ", name); h[1] }
STATE_RDS   <- find_in("CH2_Final_state_13381.rds")
marker_file <- find_in("Shared_markers_GWASready_13381.csv")
cat("work_dir:", work_dir, "| cores:", N_CORES, "| permutations:", N_PERM, "\n")
OUT_DIR     <- file.path(work_dir, "Final_GWAS_13381_permute"); CACHE_DIR <- file.path(OUT_DIR, "cache"); for (d_ in c(OUT_DIR, CACHE_DIR)) dir.create(d_, recursive = TRUE, showWarnings = FALSE)
MODELS      <- c("additive", "1-dom")                       # as in Alexander's chapter
MIN_MAF <- 0.05; MAX_GENO_FREQ <- 0.98; LEVEL <- 0.05; SEED <- 2026
LOCUS_WINDOW <- 10e6                                        # one lead marker per 10 Mb region (Margaret): markers within this distance of a lead belong to its locus
PEAK_WINDOW  <- 1e6                                         # finer peaks, listed in the "All peaks" sheet (shared minor peaks)
BATCH <- N_CORES * 4L
REAL_CHROMS <- paste0("Ra0", 1:7)
## chill hours = Modified Weinberger (0-7.2 C) counted from the first hour at or below -2.2 C
RUN_LAB <- c(BB10_pooled = "Field 10% budbreak", BB90_pooled = "Field 90% budbreak", Exp1.1 = "Forced budbreak Exp 1.1 (40 h)", Exp1.2 = "Forced budbreak Exp 1.2 (112 h)",
             Exp2.1 = "Forced budbreak Exp 2.1 (186 h)", Exp2.2 = "Forced budbreak Exp 2.2 (338 h)", LC_Both = "Forced budbreak, all four experiments")
## ============================================

rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }
if (!file.exists(STATE_RDS)) stop("Not found: ", STATE_RDS)
ST <- readRDS(STATE_RDS); ph_q <- as.data.table(ST$ph_q); samples <- ST$samples; RUNS <- ST$RUNS$Run; if (exists("ONLY_RUNS")) RUNS <- intersect(RUNS, ONLY_RUNS)   # ONLY_RUNS <- c("Exp2.2") before source() = test one run
cat(sprintf("Loaded %s: %d genotypes, %d runs (%s)\n", basename(STATE_RDS), length(samples), length(RUNS), paste(RUNS, collapse = ", ")))

## ---- markers (12,740-marker rescued set; all used) ----
G <- fread(marker_file, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
G <- G[Chrom %in% REAL_CHROMS]; G <- G[!duplicated(paste(Chrom, Position))]
if (length(miss_s <- setdiff(samples, names(G)))) stop("Genotypes missing from the marker file: ", paste(miss_s, collapse = ", "))
Gd <- G; cat("Marker file:", marker_file, "-", nrow(Gd), "markers (expected 13,341 on Ra01-Ra07)\n"); stopifnot(nrow(Gd) > 13000, nrow(Gd) < 13500)
Mg <- rnd(as.matrix(Gd[, ..samples])); Gd <- cbind(Gd[, .(Marker, Chrom, Position)], as.data.table(Mg))
geno_out <- file.path(CACHE_DIR, paste0("geno_for_gwaspoly_", Sys.getpid(), ".csv")); fwrite(Gd, geno_out); cat("Markers in the GWAS:", nrow(Gd), "| genotypes:", length(samples), "\n")

## ---- one run: fit, permutation threshold, loci, R2 ----
cluster_loci <- function(d, window) {   # greedy: best marker -> everything within `window` on the same chromosome belongs to it
  d <- copy(d); out <- list()
  while (nrow(d)) { i <- which.max(d$score); L <- d[i]; inw <- d[Chrom == L$Chrom & abs(Position - L$Position) <= window]
    out[[length(out) + 1]] <- data.table(Chrom = L$Chrom, Start_bp = min(inw$Position), End_bp = max(inw$Position), N_sig_markers = uniqueN(inw$Marker), Lead_marker = L$Marker, Lead_position = L$Position,
                                         Model = L$model, Lead_score = L$score, Thresh = L$thr, Lead_marker_dosage_note = "")
    d <- d[!(Chrom == L$Chrom & abs(Position - L$Position) <= window)] }
  if (length(out)) rbindlist(out)[, Lead_marker_dosage_note := NULL][order(Chrom, Lead_position)] else NULL }

run_one <- function(rid) {
  cf <- file.path(CACHE_DIR, paste0("perm_", rid, ".rds")); pf <- tempfile(fileext = ".csv")
  ok <- is.finite(ph_q[[rid]]); pdt <- data.table(Genotype = ph_q$Genotype[ok]); pdt[, (rid) := ph_q[[rid]][ok]]; pdt[, Cluster_2 := ph_q$Cluster_2[ok]]; fwrite(pdt, pf, na = "NA")
  dat <- suppressMessages(read.GWASpoly(ploidy = 4, pheno.file = pf, geno.file = geno_out, format = "numeric", n.traits = 1, delim = ",")); dat <- suppressMessages(set.K(dat, LOCO = TRUE))
  prm <- set.params(MAF = MIN_MAF, geno.freq = MAX_GENO_FREQ, fixed = "Cluster_2", fixed.type = "numeric")
  fit <- suppressMessages(GWASpoly(data = dat, models = MODELS, traits = rid, params = prm, n.core = N_CORES, quiet = TRUE))
  models_out <- colnames(fit@scores[[rid]]); mnames <- models_out
  ## --- permutation test (same as GWASpoly set.threshold(method = "permute"): the genotype IDs are shuffled against phenotype + Q, the whole scan is repeated, the max score per model is kept) ---
  mx <- if (file.exists(cf)) readRDS(cf)$mx else NULL
  if (is.null(mx)) mx <- matrix(NA_real_, N_PERM, length(mnames), dimnames = list(NULL, mnames))
  if (nrow(mx) != N_PERM) mx <- rbind(mx, matrix(NA_real_, max(0, N_PERM - nrow(mx)), ncol(mx), dimnames = list(NULL, mnames)))[seq_len(N_PERM), , drop = FALSE]
  todo <- which(is.na(mx[, 1])); n0 <- N_PERM - length(todo); cat(sprintf("\n>>> %-11s n = %d | permutations done: %d / %d\n", rid, sum(ok), N_PERM - length(todo), N_PERM)); t0 <- Sys.time()
  if (length(todo)) { cl <- makeCluster(N_CORES); on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE); clusterEvalQ(cl, suppressMessages(library(GWASpoly))); clusterExport(cl, c("dat", "prm", "rid", "MODELS", "SEED"), envir = environment())
    while (length(todo)) { b <- head(todo, BATCH)
      r <- parLapply(cl, b, function(q) { set.seed(SEED * 1000 + q); d2 <- dat; d2@pheno[, 1] <- sample(dat@pheno[, 1]); f2 <- GWASpoly(d2, models = MODELS, traits = rid, params = prm, n.core = 1, quiet = TRUE)
        apply(f2@scores[[rid]], 2, max, na.rm = TRUE) })
      for (k in seq_along(b)) mx[b[k], ] <- r[[k]][mnames]; todo <- setdiff(todo, b); saveRDS(list(mx = mx), cf)
      done <- N_PERM - length(todo); el <- as.numeric(difftime(Sys.time(), t0, units = "mins")); ds <- length(unique(c(b))) ; n_sess <- N_PERM - n0 - length(todo); cat(sprintf("    %d / %d permutations (%.1f min; about %.0f min left)\n", done, N_PERM, el, el / max(1, n_sess) * length(todo))) }
    stopCluster(cl) }
  thr <- sapply(mnames, function(m) sort(mx[, m], decreasing = TRUE)[max(floor(LEVEL * N_PERM), 1)])
  ## --- observed scores ---
  mp <- as.data.frame(fit@map); names(mp)[1:3] <- c("Marker", "Chrom", "Position"); mp$Chrom <- as.character(mp$Chrom); mp$Position <- as.numeric(mp$Position); raw <- as.data.frame(fit@scores[[rid]])
  df <- rbindlist(lapply(mnames, function(m) data.table(Marker = mp$Marker, Chrom = mp$Chrom, Position = mp$Position, score = raw[[m]], model = m, thr = thr[[m]])))[is.finite(score)]
  sig <- df[score >= thr]
  loci <- if (nrow(sig)) cluster_loci(sig, LOCUS_WINDOW) else NULL
  peaks <- if (nrow(sig)) cluster_loci(sig, PEAK_WINDOW) else NULL
  r2f <- function(L) { if (is.null(L)) return(L); L$R2 <- NA_real_; L$R2_pval <- NA_real_
    for (i in seq_len(nrow(L))) { q <- data.frame(Marker = L$Lead_marker[i], Model = L$Model[i], stringsAsFactors = FALSE)
      fq <- tryCatch(fit.QTL(fit, trait = rid, qtl = q, fixed = data.frame(Effect = "Cluster_2", Type = "numeric", stringsAsFactors = FALSE)), error = function(e) NULL)
      if (!is.null(fq)) { L$R2[i] <- fq$R2[1]; L$R2_pval[i] <- fq$pval[1] } }
    L }
  loci <- r2f(loci); peaks <- r2f(peaks)
  res <- list(rid = rid, n = sum(ok), thr = thr, mx = mx, df = df, loci = loci, peaks = peaks, top = df[order(-score)][1:min(.N, 5)], n_markers = nrow(mp)); saveRDS(res, cf)
  cat(sprintf("    thresholds: %s | significant markers: %d | loci (10 Mb): %d\n", paste(sprintf("%s %.2f", names(thr), thr), collapse = ", "), nrow(sig), if (is.null(loci)) 0L else nrow(loci)))
  res }

R <- list(); for (rid in RUNS) { cf <- file.path(CACHE_DIR, paste0("perm_", rid, ".rds")); ok <- file.exists(cf) && { z <- readRDS(cf); !is.null(z$df) && nrow(z$mx) == N_PERM && !anyNA(z$mx[, 1]) }
  R[[rid]] <- if (ok) { cat("\n>>>", rid, ": finished earlier, loaded from cache\n"); readRDS(cf) } else run_one(rid) }

## ---- tables ----
mk_tab <- function(L, nm) { if (is.null(L)) return(NULL); d <- copy(L); d[, Trait := RUN_LAB[nm]]; d }
T1 <- rbindlist(lapply(names(R), function(r) mk_tab(R[[r]]$loci, r)), fill = TRUE)
T1o <- if (nrow(T1)) T1[, .(Trait, Marker = Lead_marker, Chrom, Position = Lead_position, `Gene action model` = ifelse(Model == "additive", "additive", Model), R2 = round(R2, 3), `-log10(p)` = round(Lead_score, 2), Thresh = round(Thresh, 2),
                            `Region (Mb)` = sprintf("%.2f - %.2f", Start_bp / 1e6, End_bp / 1e6), `Significant markers` = N_sig_markers)] else data.table()
TP <- rbindlist(lapply(names(R), function(r) mk_tab(R[[r]]$peaks, r)), fill = TRUE)
TPo <- if (nrow(TP)) TP[, .(Trait, Chrom, Peak_marker = Lead_marker, Position = Lead_position, Model, R2 = round(R2, 3), `-log10(p)` = round(Lead_score, 2), Thresh = round(Thresh, 2), `Region (Mb)` = sprintf("%.2f - %.2f", Start_bp / 1e6, End_bp / 1e6))][order(Chrom, Position)] else data.table()
THR <- rbindlist(lapply(names(R), function(r) data.table(Run = r, Trait = RUN_LAB[[r]], n = R[[r]]$n, Markers_tested = R[[r]]$n_markers, Model = names(R[[r]]$thr), Permutation_threshold = round(unname(R[[r]]$thr), 2),
  Top_score = sapply(names(R[[r]]$thr), function(m) round(max(R[[r]]$df[model == m]$score), 2)), N_above = sapply(names(R[[r]]$thr), function(m) R[[r]]$df[model == m & score >= R[[r]]$thr[[m]], .N]))))
## by-position QTL summary: lead markers of all runs, grouped within LOCUS_WINDOW (best-scoring first), sorted by chromosome and position
QS <- NULL; if (nrow(T1)) { a <- T1[, .(Run = names(RUN_LAB)[match(Trait, RUN_LAB)], Chrom, Marker = Lead_marker, Position = Lead_position, model = Model, score = Lead_score, R2, thr = Thresh)]; rem <- copy(a); ql <- list()
  while (nrow(rem)) { i <- which.max(rem$score); L <- rem[i]; inw <- rem[Chrom == L$Chrom & abs(Position - L$Position) <= LOCUS_WINDOW]
    ql[[length(ql) + 1]] <- data.table(Chrom = L$Chrom, Region_Mb = sprintf("%.2f - %.2f", min(inw$Position) / 1e6, max(inw$Position) / 1e6), Strongest_run = L$Run, Strongest_marker = L$Marker, Strongest_position = L$Position, Model = L$model,
      `-log10(p)` = round(L$score, 2), R2 = round(L$R2, 3), Runs_significant = paste(unique(inw$Run), collapse = "; "), N_runs = uniqueN(inw$Run), Lead_markers_in_region = paste(sprintf("%s (%s)", inw$Marker, inw$Run), collapse = "; "))
    rem <- rem[!(Chrom == L$Chrom & abs(Position - L$Position) <= LOCUS_WINDOW)] }
  QS <- rbindlist(ql)[order(Chrom, Strongest_position)]; QS[, QTL := seq_len(.N)]; setcolorder(QS, "QTL") }
writexl::write_xlsx(list(Table1_Loci = as.data.frame(T1o), QTL_by_position = as.data.frame(if (is.null(QS)) data.table() else QS), All_peaks_1Mb = as.data.frame(TPo), Thresholds = as.data.frame(THR),
  Permutation_max_scores = as.data.frame(rbindlist(lapply(names(R), function(r) data.table(Run = r, Perm = seq_len(nrow(R[[r]]$mx)), R[[r]]$mx)), fill = TRUE)),
  Settings = data.frame(Setting = c("Permutations", "Level", "Models", "Locus window (bp)", "Peak window (bp)", "Markers (rescued set)", "MAF", "geno.freq", "R2"), Value = c(N_PERM, LEVEL, paste(MODELS, collapse = ", "), LOCUS_WINDOW, PEAK_WINDOW, nrow(Gd), MIN_MAF, MAX_GENO_FREQ, "GWASpoly fit.QTL, one marker, Q fixed"))), file.path(OUT_DIR, "CH2_Permutation_Results_13381.xlsx"))

## ---- print ----
options(width = 250, datatable.print.nrows = 500)
cat("\n================ COPY FROM HERE ================\n"); cat(sprintf("Permutations: %d | alpha %.2f | markers %d | locus window %.0f Mb | models: %s\n\n", N_PERM, LEVEL, nrow(Gd), LOCUS_WINDOW / 1e6, paste(MODELS, collapse = ", ")))
cat("---- thresholds ----\n"); print(THR, row.names = FALSE); cat("\n---- Table 1: one lead marker per 10 Mb locus ----\n"); print(T1o, row.names = FALSE)
cat("\n---- QTL by position (all runs) ----\n"); if (!is.null(QS)) print(QS[, .(QTL, Chrom, Region_Mb, Strongest_run, Strongest_marker, Model, `-log10(p)`, R2, Runs_significant)], row.names = FALSE)
cat("\n---- all peaks (1 Mb) ----\n"); print(TPo, row.names = FALSE); cat("================ END OF COPY ================\n")
unlink(geno_out); cat("\nFiles are in:", OUT_DIR, "\n")
