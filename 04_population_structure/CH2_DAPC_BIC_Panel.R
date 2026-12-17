## BIC panel (Fig. 7d): reruns the DAPC input of CH2_Final_GWAS_NoLug_QK.R (markers, 60 PCs) and computes k-means BIC for K = 1..10 (n*log(SSW/n) + K*log(n)).
## Edit work_dir / master / marker file paths first. Output: BIC_final.csv
work_dir <- "/tmp/bic/wd"
suppressMessages({ library(data.table); library(readxl) })
HAVE_ADEGENET <- requireNamespace("adegenet", quietly = TRUE); if (HAVE_ADEGENET) suppressMessages(library(adegenet))
GENO_DIR <- file.path(work_dir, "GENO_Inputs_Seq_Files"); master_xlsx <- file.path(work_dir, "PHENO_MasterSheet_CURRENT.xlsx"); marker_file <- file.path(GENO_DIR, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
CONC_CUTOFF <- 0.90; MIN_PAIRS <- 10; KEEP_UNTESTABLE <- FALSE; PAIR_R_MIN <- 0.83; PAIR_R_MAX <- 0.93
K <- 2; N_PCA <- 60; SEED <- 2026; MIN_MAF <- 0.05; MAX_GENO_FREQ <- 0.98; THRESH_LEVEL <- 0.05; MIN_CLASS_N <- 10
MODELS_ALL <- c("additive", "general", "1-dom", "2-dom")                  # fitted once
SETS <- list(main = c("additive", "1-dom-alt", "1-dom-ref"), alt = c("additive", "general", "1-dom-alt", "1-dom-ref", "2-dom-alt", "2-dom-ref"))   # what each folder reports
OUT_DIRS <- c(main = file.path(work_dir, "Final_GWAS_noLug"), alt = file.path(work_dir, "Final_GWAS_noLug_AllModels"))   # xlsx / pptx / rds
FIELD_PNG_DIR <- file.path(work_dir, "FieldBudbreakGWAS", "Final_Results"); LC_PNG_DIR <- file.path(work_dir, "LowChillGWAS", "Final_Output")
PNG_DIRS <- list(main_field = FIELD_PNG_DIR, main_lc = LC_PNG_DIR, alt_lc = file.path(LC_PNG_DIR, "5_Models"))
is_field <- function(r) grepl("^BB", r)
for (d_ in PNG_DIRS) dir.create(d_, recursive = TRUE, showWarnings = FALSE)
LOCUS_WINDOW <- 2.5e6; OVERLAP_WINDOW <- 1e5
KEY_MARKERS <- c("^Ra01:144240_", "^Ra01:625526_", "^Ra05:34864163_", "^Ra03:2190906_")
N_CORES <- max(1L, parallel::detectCores() - 1L)
RUNS <- data.table(Run = c("BB10_pooled", "BB90_pooled", "Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both"),
  Col = c("10% 2025-26 pooled, early-3 at day 45", "90% 2025-26 pooled", "BLUE Exp 1.1", "BLUE Exp 1.2", "BLUE Exp 2.1", "BLUE Exp 2.2", "BLUE both years (all 4 experiments)"),
  Label = c("Field 10% budbreak 2025-26 (day of year; early-3 = day 45)", "Field 90% budbreak 2025-26 (day of year)", "Low-chill Exp 1.1 (6 Dec 2024)", "Low-chill Exp 1.2 (18 Dec 2024)", "Low-chill Exp 2.1 (11 Dec 2025)",
            "Low-chill Exp 2.2 (5 Jan 2026)", "Low-chill ALL four experiments (experiment fixed)"), Group = "main")
## ============================================

REAL_CHROMS <- paste0("Ra0", 1:7); MODEL_ORDER <- c("additive", "general", "1-dom-alt", "1-dom-ref", "2-dom-alt", "2-dom-ref")
MCOL <- c(additive = "#0072B2", general = "#009E73", "1-dom-alt" = "#E6B800", "1-dom-ref" = "#E6B800", "2-dom-alt" = "#CC79A7", "2-dom-ref" = "#CC79A7")
MPCH <- c(additive = 15, general = 3, "1-dom-alt" = 16, "1-dom-ref" = 17, "2-dom-alt" = 18, "2-dom-ref" = 4)

FIG_RUNS <- RUNS[Group == "main"]$Run
find_file <- function(p) { if (file.exists(p)) return(p); h <- list.files(work_dir, paste0("^", gsub("([.])", "\\\\\\1", basename(p)), "$"), recursive = TRUE, full.names = TRUE); if (length(h)) h[1] else NA_character_ }
lambda_gc <- function(score) { s <- score[is.finite(score)]; if (length(s) < 20) return(NA_real_); median(qchisq(10^(-s), 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
skew <- function(v) { v <- v[is.finite(v)]; if (length(v) < 3 || sd(v) == 0) return(NA_real_); mean((v - mean(v))^3) / sd(v)^3 }
quiet <- function(expr) { invisible(capture.output(r <- suppressMessages(expr))); r }
safe <- function(what, expr) tryCatch(expr, error = function(e) { cat(sprintf("[diagnostic '%s' failed: %s]\n", what, conditionMessage(e))); NULL })
rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }
tmp_files <- character(0); on.exit(unlink(tmp_files), add = TRUE)

## ---- 1. phenotypes from the updated master ----
mx <- find_file(master_xlsx); if (is.na(mx)) stop("Master phenotype workbook not found: ", master_xlsx)
## read a temp COPY of the master so a copy that is open in Excel / locked by OneDrive sync still reads
mx_read <- tempfile(fileext = ".xlsx"); cp_ok <- isTRUE(suppressWarnings(file.copy(mx, mx_read, overwrite = TRUE))); if (cp_ok) tmp_files <- c(tmp_files, mx_read) else mx_read <- mx
cat(sprintf("Master sheet: %s | size %s bytes | copied to a temp file: %s\n", mx, format(file.size(mx), big.mark = ","), cp_ok))
if (is.na(file.size(mx)) || file.size(mx) < 50000) stop("The master sheet is empty or online-only (", file.size(mx), " bytes). In File Explorer right-click it > Always keep on this device, wait for the green check, and run again.")
if (!cp_ok) stop("R cannot open or copy the master sheet (another program has it locked, or OneDrive is not finished syncing it). Close Excel, or copy the file to a normal folder (e.g. C:/Users/RhysB/Documents) and run  master_xlsx <- \"C:/Users/RhysB/Documents/PHENO_MasterSheet_CURRENT.xlsx\"  before source().")
rd <- function(s) as.data.table(read_excel(mx_read, sheet = s, skip = 2, .name_repair = "minimal"))
PH <- rd("GWAS_Phenotypes"); PR <- rd("Marker_Pairs"); PH[, Selection := trimws(as.character(Selection))]
PH <- PH[Selection != "APF_630T"]; stopifnot(!anyDuplicated(PH$Selection))
ph <- data.table(Genotype = PH$Selection)
for (i in seq_len(nrow(RUNS))) { if (!RUNS$Col[i] %in% names(PH)) stop("Column not found in GWAS_Phenotypes: ", RUNS$Col[i]); ph[[RUNS$Run[i]]] <- suppressWarnings(as.numeric(PH[[RUNS$Col[i]]])) }
cat(sprintf("================ PHENOTYPES (master %s; low-chill BLUEs, no lug correction) ================\n", basename(mx)))
PHS <- rbindlist(lapply(RUNS$Run, function(r) { v <- ph[[r]]; data.table(Run = r, n = sum(is.finite(v)), mean = round(mean(v, na.rm = TRUE), 2), sd = round(sd(v, na.rm = TRUE), 2), min = round(min(v, na.rm = TRUE), 2), max = round(max(v, na.rm = TRUE), 2), skew = round(skew(v), 2)) })); print(PHS)

## ---- 2. markers: K = 2 filtered set ----
mf <- find_file(marker_file); if (is.na(mf)) stop("Marker file not found: ", marker_file)
G <- fread(mf, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
G <- G[Chrom %in% REAL_CHROMS]; G <- G[!duplicated(paste(Chrom, Position))]
col_use <- trimws(as.character(PH[["Seq name (marker column used in GWAS)"]]))
pl <- list(); pa_ <- trimws(as.character(PR[["Marker column A (used in GWAS)"]])); pb_ <- trimws(as.character(PR[["Marker column B (same genotype, other sample)"]])); pr_ <- suppressWarnings(as.numeric(PR[["Concordance r"]]))
for (i in seq_along(pa_)) if (!is.na(pa_[i]) && pa_[i] %in% names(G) && pb_[i] %in% names(G) && pa_[i] != pb_[i] && is.finite(pr_[i]) && pr_[i] >= PAIR_R_MIN && pr_[i] <= PAIR_R_MAX) pl[[length(pl) + 1]] <- data.table(a = pa_[i], b = pb_[i])
pairs <- unique(rbindlist(pl)); pairs <- pairs[!duplicated(paste(pmin(a, b), pmax(a, b)))]
if (nrow(pairs) < 5) stop("Fewer than 5 cross-platform duplicate pairs found in the Marker_Pairs sheet.")
ca <- pairs$a; cb <- pairs$b; PA <- rnd(as.matrix(G[, ..ca])); PB <- rnd(as.matrix(G[, ..cb])); called <- !is.na(PA) & !is.na(PB)
n_pairs <- rowSums(called); conc <- ifelse(n_pairs > 0, rowSums(PA == PB & called, na.rm = TRUE) / n_pairs, NA_real_)
keep_conc <- (n_pairs >= MIN_PAIRS & !is.na(conc) & conc >= CONC_CUTOFF) | (KEEP_UNTESTABLE & n_pairs < MIN_PAIRS)
cat(sprintf("\nMarkers in the shared-marker file (real chromosomes, one per position): %d | duplicate pairs used: %d | kept by the < %.0f%% concordance filter: %d\n", nrow(G), nrow(pairs), 100 * CONC_CUTOFF, sum(keep_conc)))
keepv <- tolower(as.character(PH[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes"); drop_sel <- PH$Selection[!keepv]
for (i in which(keepv & col_use != PH$Selection & col_use %in% names(G))) set(G, j = PH$Selection[i], value = G[[col_use[i]]])   # genotype whose marker column has another name (e.g. Tupy_FLEX)
if ("A_2868TN_7" %in% PH$Selection || !("A_2868TN_2" %in% PH$Selection)) stop("A_2868TN_2 must be the A-2868TN genotype in the phenotype sheet (not _7).")
ph <- ph[!(Genotype %in% drop_sel)]; samples <- intersect(ph$Genotype, names(G)); ph <- ph[match(samples, Genotype)]
Mg <- rnd(as.matrix(G[keep_conc, ..samples])); Gd <- cbind(G[keep_conc, .(Marker, Chrom, Position)], as.data.table(Mg))
geno_out <- tempfile(fileext = ".csv"); tmp_files <- c(tmp_files, geno_out); fwrite(Gd, geno_out); cat("Genotypes in the DAPC:", length(samples), "| markers in the GWAS:", nrow(Gd), "\n")

## ---- 3. DAPC K = 2 on the filtered markers ----
frq <- rowMeans(Mg, na.rm = TRUE) / 4; miss <- rowMeans(is.na(Mg)); use <- which(is.finite(frq) & frq >= MIN_MAF & frq <= 1 - MIN_MAF & miss <= 0.10)
X <- t(Mg[use, , drop = FALSE]) / 4; rownames(X) <- samples; cm <- colMeans(X, na.rm = TRUE); nas <- which(is.na(X), arr.ind = TRUE); if (nrow(nas)) X[nas] <- cm[nas[, 2]]
X <- X[, apply(X, 2, sd) > 0, drop = FALSE]; N_DAPC_MARKERS <- ncol(X); cat(sprintf("Markers used in the DAPC (MAF 0.05, <= 10%% missing): %d  (Margaret: 6069)\n", N_DAPC_MARKERS))
DAPC_COUNTS <- rbindlist(lapply(c(0.02, 0.05, 0.10, 0.20, 0.50), function(mc) { u <- which(is.finite(frq) & frq >= MIN_MAF & frq <= 1 - MIN_MAF & miss <= mc)
  data.table(Max_missing = mc, DAPC_markers = sum(apply(Mg[u, , drop = FALSE], 1, function(v) isTRUE(sd(v, na.rm = TRUE) > 0)))) }))
pc <- prcomp(X, center = TRUE, scale. = FALSE); n_pca <- min(N_PCA, ncol(pc$x), nrow(X) - 1); PCs <- pc$x[, seq_len(n_pca), drop = FALSE]; set.seed(SEED)
if (HAVE_ADEGENET) { fc <- quiet(find.clusters(PCs, n.clust = K, n.pca = n_pca, scale = FALSE)); ord <- names(sort(table(fc$grp), decreasing = TRUE)); grp <- factor(match(as.character(fc$grp), ord), levels = seq_len(K))
  dp <- quiet(dapc(PCs, grp = grp, n.pca = n_pca, n.da = K - 1, center = TRUE, scale = FALSE)); P <- as.matrix(dp$posterior)[, as.character(seq_len(K)), drop = FALSE]
} else { km <- kmeans(PCs, centers = K, nstart = 25, iter.max = 1e5); ord <- order(table(km$cluster), decreasing = TRUE); grp <- factor(match(km$cluster, ord), levels = seq_len(K)); P <- predict(MASS::lda(PCs, grouping = grp))$posterior[, as.character(seq_len(K)), drop = FALSE] }
colnames(P) <- paste0("Cluster_", seq_len(K)); Qn <- "Cluster_2"; cat("DAPC K = 2 cluster sizes (1 = largest):", paste(table(grp), collapse = " / "), "\n")
ph_q <- cbind(ph, as.data.table(P)[, ..Qn])
cat("N markers X:",ncol(X)," n:",nrow(X),"\n")
saveRDS(list(PCs=PCs,grp=grp,P=P,samples=samples),"/tmp/bic/prep.rds")
cat("length(use) =",length(use),"\n")
set.seed(2026)
n<-nrow(PCs); bic<-numeric(10); ssw<-numeric(10)
for(k in 1:10){ km<-kmeans(PCs,centers=k,nstart=25,iter.max=1e5); ssw[k]<-km$tot.withinss; bic[k]<-n*log(ssw[k]/n)+k*log(n) }
print(round(bic,1)); print(round(diff(bic),1))
write.csv(data.frame(K=1:10,BIC=round(bic,1)),"/tmp/bic/BIC_final.csv",row.names=FALSE)
print(as.data.frame(DAPC_COUNTS))
suppressMessages(library(ggplot2))
b <- read.csv("/tmp/bic/BIC_final.csv")
b$sel <- b$K == 2
p <- ggplot(b, aes(K, BIC)) + geom_line(colour = "grey35", linewidth = 0.6) +
  geom_point(aes(fill = sel, size = sel), shape = 21, colour = "black", stroke = 0.4) +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#E69F00"), guide = "none") + scale_size_manual(values = c(`FALSE` = 2.6, `TRUE` = 4), guide = "none") +
  annotate("text", x = 2.35, y = b$BIC[2] + 4, label = "K = 2", hjust = 0, size = 4.2) +
  scale_x_continuous(breaks = 1:10) + labs(x = "Number of clusters (K)", y = "BIC") +
  theme_bw(base_size = 13) + theme(panel.grid.minor = element_blank())
ggsave("bic_panel.png", p, width = 6.5, height = 4.75, dpi = 300, bg = "white")
