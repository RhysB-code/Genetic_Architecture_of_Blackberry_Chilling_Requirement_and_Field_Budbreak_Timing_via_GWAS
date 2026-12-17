## =====================================================================
## CH2 -- DOES EXCLUDING THE DUPLICATE-CLONE SELECTIONS CHANGE THE GWAS?   (standalone, prints to the terminal only: NO plots, NO result files)
##
## Runs the same Q + K GWAS (GWASpoly, ploidy 4, LOCO kinship, P3D, additive + 1-dom, MAF 0.05, geno.freq 0.98, M.eff Bonferroni, 1-dom class filter)
## for each of the 5 main traits under four sets of genotypes, using the SAME DAPC clusters (Q) in every set so that the only thing that changes is who is in the data:
##   1. NO EXCLUSIONS      every selection in the master that has a marker column
##   2. CURRENT RULE       one selection dropped from each of the 5 identical-clone pairs (the one with more missing calls / less data)
##        kept A_2854T / dropped A_2876T | kept A_2825T / dropped A_2860T | kept APF_705T / dropped APF_664T | kept A_2823T / dropped A_2811T | kept A_2904T / dropped APF_636T
##   4. ALL 10 OUT         every genotype in the five pairs (kept AND excluded) is removed, since we cannot tell which clone name is the true one
##   3. MISMATCHED PAIRS OUT TOO   as 2, but both members of the two pairs whose phenotypes disagree (different habit / 12-day field difference) are removed:
##        A_2854T + A_2876T and A_2904T + APF_636T
## Printed for every trait x set x model: n genotypes, lambda (genomic inflation), -log10(p) threshold, number of markers above it, strongest marker and its score.
## Then: the change from set 1, how many significant markers are gained / lost, and how much the top-10 markers overlap.
## Edit the lists in SETTINGS to test other exclusions. Needs: data.table, GWASpoly, adegenet, readxl (same as CH2_Final_GWAS_All.R).
## =====================================================================
suppressPackageStartupMessages({ library(data.table); library(GWASpoly); library(readxl) })
if (!requireNamespace("adegenet", quietly = TRUE)) install.packages("adegenet")
suppressPackageStartupMessages(library(adegenet))

## ================= SETTINGS =================
work_dir    <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
master_xlsx <- file.path(work_dir, "PHENO_MasterSheet_AllRuns.xlsx")
marker_file <- file.path(work_dir, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
TRAITS      <- c("BLUE_Y1", "BLUE_Y2", "BLUE_ALL4", "BB10_2025_2026_d45", "BB90_2025_2026")      # remove names here to run fewer traits (each trait x set is one GWAS)
COLUMN_SWITCH <- c(Loch_Ness = "Lochness", A_2791TNPF = "A_2791TN")   # selection = marker column with more reads (same in every set)
EXCLUDE_PAIRS <- list(c(keep = "A_2854T", drop = "A_2876T"), c(keep = "A_2825T", drop = "A_2860T"), c(keep = "APF_705T", drop = "APF_664T"),
                      c(keep = "A_2823T", drop = "A_2811T"), c(keep = "A_2904T", drop = "APF_636T"))
MISMATCHED  <- c("A_2854T", "A_2876T", "A_2904T", "APF_636T")        # set 3 removes all of these as well
MODELS <- c("additive", "1-dom"); MIN_MAF <- 0.05; MAX_GENO_FREQ <- 0.98; THRESH_LEVEL <- 0.05; MIN_CLASS_N <- 10
N_PCA <- 60; MAX_K <- 10; K_OVERRIDE <- NULL                          # DAPC as in CH2_Final_GWAS_All.R (elbow K when BIC keeps falling); set K_OVERRIDE <- 4 to force 4
N_CORES <- max(1L, parallel::detectCores() - 1L); SEED <- 2026
## ============================================
REAL_CHROMS <- paste0("Ra0", 1:7); MODEL_ORDER <- c("additive", "1-dom-alt", "1-dom-ref")
t_start <- Sys.time()
find_file <- function(p) { if (file.exists(p)) return(p); h <- list.files(work_dir, paste0("^", gsub("([.])", "\\\\\\1", basename(p)), "$"), recursive = TRUE, full.names = TRUE); h <- h[!grepl("backup|~\\$", h)]; if (length(h)) h[1] else NA_character_ }
lambda_gc <- function(score) { s <- score[is.finite(score)]; if (length(s) < 20) return(NA_real_); median(qchisq(10^(-s), 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
num <- function(x) suppressWarnings(as.numeric(x))
tmp <- file.path(tempdir(), "excl_cmp"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)       # GWASpoly reads files, so inputs go to a temporary folder (deleted with the R session)

## ---------------- data ----------------
mx <- find_file(master_xlsx); mf <- find_file(marker_file); if (is.na(mx) || is.na(mf)) stop("Master workbook or marker file not found under ", work_dir)
raw <- as.data.table(read_excel(mx, sheet = "Raw_AllSelections", skip = 2, .name_repair = "minimal")); blu <- as.data.table(read_excel(mx, sheet = "BLUEs_LowChill", skip = 2, .name_repair = "minimal"))
raw[, Selection := trimws(as.character(Selection))]; blu[, Selection := trimws(as.character(Selection))]
raw <- raw[Selection != "APF_630T"]; blu <- blu[Selection != "APF_630T"]      # APF-630T removed from every analysis (Margaret, meeting notes)
TRAIT_COL <- list(BLUE_Y1 = c("blu", "BLUE Year 1 (Exp 1.1+1.2) [GWAS]"), BLUE_Y2 = c("blu", "BLUE Year 2 (Exp 2.1+2.2) [GWAS]"), BLUE_ALL4 = c("blu", "BLUE all 4 experiments [GWAS]"),
                  BB10_2025_2026_d45 = c("raw", "10% budbreak 2025-26, early-3 at day 45 (GWAS trait)"), BB90_2025_2026 = c("raw", "90% budbreak 2025-26 mean (GWAS trait, DOY)"))
ph <- data.table(Genotype = raw$Selection)
for (tr in TRAITS) { tc <- TRAIT_COL[[tr]]; src <- if (tc[1] == "raw") raw else blu; set(ph, j = tr, value = num(src[[tc[2]]][match(ph$Genotype, src$Selection)])) }
G <- fread(mf, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position"); G <- G[Chrom %in% REAL_CHROMS]; G <- G[!duplicated(paste(Chrom, Position))]
for (s in names(COLUMN_SWITCH)) if (s %in% ph$Genotype && COLUMN_SWITCH[[s]] %in% names(G)) set(G, j = s, value = G[[COLUMN_SWITCH[[s]]]])
samples_all <- intersect(ph$Genotype, names(G)); ph <- ph[match(samples_all, Genotype)]
M_all <- as.matrix(G[, ..samples_all]); storage.mode(M_all) <- "numeric"; M_all <- pmin(pmax(round(M_all), 0), 4)
drop_cur  <- vapply(EXCLUDE_PAIRS, function(p) p[["drop"]], ""); drop_mis <- union(drop_cur, MISMATCHED)
drop_all  <- unique(unlist(lapply(EXCLUDE_PAIRS, function(p) c(p[["keep"]], p[["drop"]]))))      # all 10 clone-pair genotypes (kept AND excluded) removed from the study
SETS <- list("1. no exclusions" = character(0), "2. current rule (5 clones dropped)" = drop_cur, "3. mismatched pairs out too" = drop_mis, "4. all 10 pair genotypes out" = drop_all)
cat("Genotypes with markers:", length(samples_all), "| markers:", nrow(G), "\nSet 2 drops:", paste(drop_cur, collapse = ", "), "\nSet 3 drops:", paste(drop_mis, collapse = ", "), "\nSet 4 drops:", paste(drop_all, collapse = ", "), "\n")
for (s in names(SETS)) cat(sprintf("  %-38s genotypes: %d\n", s, length(setdiff(samples_all, SETS[[s]]))))

## ---------------- ONE DAPC on all genotypes (the same Q for every set) ----------------
cat("\nDAPC on all", length(samples_all), "genotypes (same clusters used in all four sets)...\n")
frq <- rowMeans(M_all, na.rm = TRUE) / 4; miss <- rowMeans(is.na(M_all)); use <- which(is.finite(frq) & frq >= MIN_MAF & frq <= 1 - MIN_MAF & miss <= 0.10)
X <- t(M_all[use, , drop = FALSE]) / 4; rownames(X) <- samples_all; cm <- colMeans(X, na.rm = TRUE); nas <- which(is.na(X), arr.ind = TRUE); if (nrow(nas)) X[nas] <- cm[nas[, 2]]
X <- X[, apply(X, 2, sd) > 0, drop = FALSE]; pc <- prcomp(X, center = TRUE, scale. = FALSE); n_pca <- min(N_PCA, ncol(pc$x), nrow(X) - 1); PCs <- pc$x[, seq_len(n_pca), drop = FALSE]
set.seed(SEED); fc0 <- find.clusters(PCs, max.n.clust = MAX_K, n.pca = n_pca, scale = FALSE, choose.n.clust = FALSE, criterion = "diffNgroup")
bic <- as.numeric(fc0$Kstat); K_elbow <- length(unique(fc0$grp)); K_min <- which.min(bic)
K <- if (!is.null(K_OVERRIDE)) K_OVERRIDE else K_min
if (is.null(K_OVERRIDE) && (K_min >= MAX_K || K_min < 2)) K <- K_elbow
cat("BIC by K:", paste(sprintf("K%d=%.0f", seq_along(bic), bic), collapse = " "), "| K used:", K, "\n")
set.seed(SEED); fc <- find.clusters(PCs, n.clust = K, n.pca = n_pca, scale = FALSE)
size_order <- names(sort(table(fc$grp), decreasing = TRUE)); grp <- factor(match(as.character(fc$grp), size_order), levels = seq_len(K))
dp <- dapc(PCs, grp = grp, n.pca = n_pca, n.da = K - 1, center = TRUE, scale = FALSE)
P <- as.matrix(dp$posterior)[, as.character(seq_len(K)), drop = FALSE]; colnames(P) <- paste0("Cluster_", seq_len(K)); rownames(P) <- samples_all
Qnames <- paste0("Cluster_", 2:K); cat("Cluster sizes:", paste(table(grp), collapse = " / "), "\n")
## do the excluded selections sit in the same cluster as their partner?
for (p in EXCLUDE_PAIRS) if (all(p %in% samples_all)) cat(sprintf("  %-10s cluster %s | %-10s cluster %s\n", p[["keep"]], grp[match(p[["keep"]], samples_all)], p[["drop"]], grp[match(p[["drop"]], samples_all)]))

## ---------------- one GWAS ----------------
run_one <- function(tr, drop, tag) {
  ok <- is.finite(ph[[tr]]) & !(ph$Genotype %in% drop); smp <- ph$Genotype[ok]
  keep_s <- setdiff(samples_all, drop)
  geno_f <- file.path(tmp, paste0("geno_", tag, ".csv"))
  if (!file.exists(geno_f)) { Gd <- cbind(G[, .(Marker, Chrom, Position)], as.data.table(M_all[, match(keep_s, samples_all), drop = FALSE])); setnames(Gd, c("Marker", "Chrom", "Position", keep_s)); fwrite(Gd, geno_f) }
  pf <- file.path(tmp, paste0("pheno_", tag, "_", tr, ".csv"))
  pd <- data.table(Genotype = smp, v = ph[[tr]][ok], P[match(smp, samples_all), Qnames, drop = FALSE]); setnames(pd, "v", tr); fwrite(pd, pf, na = "NA")      # column order must be Genotype, trait, then Q covariates
  dat <- read.GWASpoly(ploidy = 4, pheno.file = pf, geno.file = geno_f, format = "numeric", n.traits = 1, delim = ","); dat <- set.K(dat, LOCO = TRUE)
  prm <- set.params(MAF = MIN_MAF, geno.freq = MAX_GENO_FREQ, fixed = Qnames, fixed.type = rep("numeric", length(Qnames)))
  fit <- GWASpoly(data = dat, models = MODELS, traits = tr, params = prm, n.core = N_CORES); thr <- set.threshold(fit, method = "M.eff", level = THRESH_LEVEL)
  mp <- as.data.frame(fit@map); names(mp)[1:3] <- c("Marker", "Chrom", "Position"); th <- thr@threshold; th <- if (is.matrix(th)) th[1, ] else th; sc <- as.data.frame(fit@scores[[tr]])
  Mt <- M_all[match(mp$Marker, G$Marker), match(smp, samples_all), drop = FALSE]; nn <- rowSums(!is.na(Mt)); n0 <- rowSums(Mt == 0, na.rm = TRUE); n4 <- rowSums(Mt == 4, na.rm = TRUE)
  cls <- list("1-dom-alt" = pmin(n0, nn - n0), "1-dom-ref" = pmin(n4, nn - n4))
  out <- list()
  for (mo in intersect(MODEL_ORDER, names(sc))) {
    v <- sc[[mo]]; if (mo %in% names(cls) && MIN_CLASS_N > 0) v[cls[[mo]] < MIN_CLASS_N] <- NA_real_
    out[[mo]] <- list(n = length(smp), th = th[[mo]], v = v, mp = mp)
  }
  rm(dat, fit, thr); invisible(gc()); out
}

## ---------------- run everything, print as we go ----------------
RES <- list(); rows <- list()
for (tr in TRAITS) {
  cat(sprintf("\n=================== %s ===================\n", tr))
  for (si in seq_along(SETS)) {
    sn <- names(SETS)[si]; t0 <- Sys.time(); r <- run_one(tr, SETS[[si]], paste0("s", si)); RES[[tr]][[sn]] <- r
    for (mo in names(r)) { o <- r[[mo]]; v <- o$v; ib <- if (any(is.finite(v))) which.max(v) else NA_integer_
      rows[[length(rows) + 1]] <- data.table(Trait = tr, Set = sn, Model = mo, n = o$n, Lambda = round(lambda_gc(v), 3), Threshold = round(o$th, 2), N_above = sum(v >= o$th, na.rm = TRUE),
                                             Top_score = round(v[ib], 2), Top_marker = o$mp$Marker[ib], Chr_Pos = paste0(o$mp$Chrom[ib], ":", format(o$mp$Position[ib], big.mark = ","))) }
    cat(sprintf("  done: %-38s (%.1f min)\n", sn, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  cat("\n"); print(rbindlist(rows)[Trait == tr, -1], nrows = 100)
}
SM <- rbindlist(rows)

## ---------------- comparison ----------------
cat("\n\n#################### CHANGE FROM SET 1 (no exclusions) ####################\n")
ref <- names(SETS)[1]
cmp <- merge(SM[Set != ref, .(Trait, Set, Model, n, Lambda, N_above, Top_score)], SM[Set == ref, .(Trait, Model, n0 = n, Lambda0 = Lambda, N_above0 = N_above, Top_score0 = Top_score)], by = c("Trait", "Model"))
cmp[, `:=`(d_n = n - n0, d_lambda = round(Lambda - Lambda0, 3), d_N_above = N_above - N_above0, d_Top_score = round(Top_score - Top_score0, 2))]
print(cmp[order(match(Trait, TRAITS), Set, Model), .(Trait, Set, Model, d_n, Lambda_before = Lambda0, Lambda_after = Lambda, d_lambda, N_above_before = N_above0, N_above_after = N_above, d_Top_score)], nrows = 200)
cat("\n#################### SIGNIFICANT MARKERS GAINED / LOST, AND TOP-10 OVERLAP (vs set 1) ####################\n")
ov <- list()
for (tr in TRAITS) for (mo in names(RES[[tr]][[ref]])) {
  a <- RES[[tr]][[ref]][[mo]]; sa <- a$mp$Marker[which(a$v >= a$th)]; ta <- a$mp$Marker[order(a$v, decreasing = TRUE, na.last = NA)][1:10]
  for (sn in names(SETS)[-1]) { b <- RES[[tr]][[sn]][[mo]]; sb <- b$mp$Marker[which(b$v >= b$th)]; tb <- b$mp$Marker[order(b$v, decreasing = TRUE, na.last = NA)][1:10]
    ov[[length(ov) + 1]] <- data.table(Trait = tr, Model = mo, Set = sn, Sig_before = length(sa), Sig_after = length(sb), Gained = length(setdiff(sb, sa)), Lost = length(setdiff(sa, sb)), Top10_shared = length(intersect(ta, tb)),
                                       Same_lead_marker = identical(ta[1], tb[1])) } }
print(rbindlist(ov), nrows = 200)
cat("\nHow to read this: lambda close to 1 = well-controlled test statistics (higher = inflation); a real improvement from excluding the clones would show as lambda moving toward 1 and the lead markers\n",
    "staying the same or getting stronger, not as markers appearing or disappearing. Differences of a few hundredths in lambda or a few tenths in -log10(p) are within what one or two genotypes change by chance.\n", sep = "")
cat(sprintf("\nTotal time: %.1f min. No plots or result files were written (only temporary input files in %s).\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), tmp))
