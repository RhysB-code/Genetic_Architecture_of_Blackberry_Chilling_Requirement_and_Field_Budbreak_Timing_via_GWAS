## =====================================================================================================================
## CH2_Marker_Counts_Check.R   (Rhys Brock, MS thesis Ch. 2; 20 Nov 2026)   -- reads files, writes NOTHING
## How many markers are in each genotype file, and how many survive each step to the low-chill / field GWAS?
##     source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Marker_Counts_Check.R")
## Needs in <work_dir>/GENO_Inputs_Seq_Files:  captureseq2025_Freebayes_updog_postmean_filtered.csv, FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv,
##        Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv, Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv
## and in <work_dir>:  PHENO_MasterSheet_CURRENT.xlsx   (sheets GWAS_Phenotypes + Marker_Pairs, same as the main GWAS script)
## When it finishes, paste everything between  COPY FROM HERE  and  END  back to Claude.
## =====================================================================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
if (!exists("work_dir")) work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
GENO_DIR <- file.path(work_dir, "GENO_Inputs_Seq_Files")
f_capture <- file.path(GENO_DIR, "captureseq2025_Freebayes_updog_postmean_filtered.csv")
f_flex    <- file.path(GENO_DIR, "FlexSeq_2026_ARK133905_TetraploidPostmean_NOFILTER.csv")
f_overlap <- file.path(GENO_DIR, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready.csv")
f_plusPF  <- file.path(GENO_DIR, "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")
if (!exists("master")) master <- file.path(work_dir, "PHENO_MasterSheet_CURRENT.xlsx")
CONC_CUTOFF <- 0.90; MIN_PAIRS <- 10; PAIR_R_MIN <- 0.83; PAIR_R_MAX <- 0.93; MIN_MAF <- 0.05; MAX_GENO_FREQ <- 0.98   # same as the main GWAS script
RUNS <- c(BB10_pooled = "10% 2025-26 pooled, early-3 at day 45", Exp1.1 = "BLUE Exp 1.1", Exp1.2 = "BLUE Exp 1.2", Exp2.1 = "BLUE Exp 2.1", Exp2.2 = "BLUE Exp 2.2", LC_Both = "BLUE both years (all 4 experiments)")
REAL <- paste0("Ra0", 1:7)
say <- function(...) cat(paste0(...), "\n", sep = "")
chr_tab <- function(ch) { t <- table(ch); paste(names(t), t, sep = "=", collapse = ", ") }
rnd <- function(m) { storage.mode(m) <- "numeric"; pmin(pmax(round(m), 0), 4) }
cat("\n############ COPY FROM HERE ############\n")

## ---------- A. each genotype file ----------
describe <- function(f, label) {
  say("\n== ", label, " ==")
  if (!file.exists(f)) { say("  FILE NOT FOUND: ", f); return(invisible(NULL)) }
  D <- fread(f, header = TRUE, check.names = FALSE); nm <- names(D)
  chrc <- grep("^chrom", nm, ignore.case = TRUE, value = TRUE)[1]; if (is.na(chrc)) chrc <- nm[2]
  pc <- grep("^pos", nm, ignore.case = TRUE, value = TRUE)[1]; if (is.na(pc)) pc <- nm[3]
  sm <- setdiff(nm, c(nm[1], chrc, pc)); X <- suppressWarnings(as.matrix(D[, ..sm])); storage.mode(X) <- "numeric"
  on <- D[[chrc]] %in% REAL
  say("markers (rows): ", nrow(D), " | samples (columns): ", length(sm), " | % missing calls: ", round(100 * mean(is.na(X)), 2))
  say("markers on Ra01-Ra07: ", sum(on), " | on other scaffolds: ", sum(!on), " | duplicated chrom:position among Ra01-Ra07: ", sum(duplicated(paste(D[[chrc]], D[[pc]])[on])))
  say("per chromosome: ", chr_tab(D[[chrc]][on]))
  frq <- rowMeans(X, na.rm = TRUE) / 4; maf <- pmin(frq, 1 - frq)
  say("markers with MAF >= ", MIN_MAF, " across all of this file's samples: ", sum(maf >= MIN_MAF, na.rm = TRUE), " | with <= 10% missing calls: ", sum(rowMeans(is.na(X)) <= 0.10))
  invisible(list(key = paste(D[[chrc]], D[[pc]]), on = on, id = D[[1]], samples = sm))
}
CP <- describe(f_capture, "A1. ORIGINAL Capture-Seq file (updog posterior means)")
FL <- describe(f_flex,    "A2. Flex-Seq file (updog posterior means)")
OV <- describe(f_overlap, "A3. Shared-marker file (Capture-Seq + Flex-Seq overlap)")
PF <- describe(f_plusPF,  "A4. Shared-marker file + PF samples (the GWAS input)")
if (!is.null(CP) && !is.null(FL)) {
  say("\n== A5. Overlap between the platforms ==")
  say("same chrom:position in the Capture-Seq and Flex-Seq files: ", length(intersect(CP$key[CP$on], FL$key[FL$on])))
  if (!is.null(OV)) say("shared-marker file: ", sum(OV$on), " Ra01-Ra07 markers | present in the Capture-Seq file by position: ", sum(OV$key[OV$on] %in% CP$key), " | in the Flex-Seq file: ", sum(OV$key[OV$on] %in% FL$key))
  if (!is.null(OV)) say("share of the Capture-Seq file's Ra01-Ra07 markers that are in the shared set: ", round(100 * sum(CP$key[CP$on] %in% OV$key[OV$on]) / sum(CP$on), 1), "%")
}

## ---------- B. funnel for the GWAS: shared -> concordance filter -> MAF / geno.freq per run ----------
say("\n== B. FUNNEL INTO THE GWAS (same logic as CH2_Final_GWAS_NoLug_QK.R) ==")
if (file.exists(f_plusPF) && file.exists(master)) {
  master_read <- tempfile(fileext = ".xlsx"); if (!isTRUE(suppressWarnings(file.copy(master, master_read, overwrite = TRUE)))) master_read <- master   # copy first: works when the file is open in Excel
  rd <- function(s) as.data.table(read_excel(master_read, sheet = s, skip = 2, .name_repair = "minimal"))
  PH <- rd("GWAS_Phenotypes"); PR <- rd("Marker_Pairs"); PH[, Selection := trimws(as.character(Selection))]; PH <- PH[Selection != "APF_630T"]
  G <- fread(f_plusPF, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
  say("rows in the GWAS input file: ", nrow(G)); G <- G[Chrom %in% REAL]; G <- G[!duplicated(paste(Chrom, Position))]
  say("1. shared markers on Ra01-Ra07, one per position: ", nrow(G))
  col_use <- trimws(as.character(PH[["Seq name (marker column used in GWAS)"]]))
  pa <- trimws(as.character(PR[["Marker column A (used in GWAS)"]])); pb <- trimws(as.character(PR[["Marker column B (same genotype, other sample)"]])); pr <- suppressWarnings(as.numeric(PR[["Concordance r"]]))
  ok <- !is.na(pa) & pa %in% names(G) & pb %in% names(G) & pa != pb & is.finite(pr) & pr >= PAIR_R_MIN & pr <= PAIR_R_MAX
  pairs <- unique(data.table(a = pa[ok], b = pb[ok])); pairs <- pairs[!duplicated(paste(pmin(a, b), pmax(a, b)))]
  ca <- pairs$a; cb <- pairs$b; PA <- rnd(as.matrix(G[, ..ca])); PB <- rnd(as.matrix(G[, ..cb])); called <- !is.na(PA) & !is.na(PB)
  np <- rowSums(called); conc <- ifelse(np > 0, rowSums(PA == PB & called, na.rm = TRUE) / np, NA_real_)
  keep <- np >= MIN_PAIRS & !is.na(conc) & conc >= CONC_CUTOFF
  say("2. kept by the platform-concordance filter (>= ", 100 * CONC_CUTOFF, "% agreement over ", nrow(pairs), " duplicate pairs): ", sum(keep), " (", round(100 * sum(keep) / nrow(G), 1), "% of the shared markers; ", sum(!keep), " removed)")
  keepv <- tolower(as.character(PH[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes")
  for (i in which(keepv & col_use != PH$Selection & col_use %in% names(G))) set(G, j = PH$Selection[i], value = G[[col_use[i]]])
  samples <- intersect(PH$Selection[keepv], names(G)); Mg <- rnd(as.matrix(G[keep, ..samples]))
  cnt <- function(M) { frq <- rowMeans(M, na.rm = TRUE) / 4; maf <- pmin(frq, 1 - frq)
    mx <- apply(M, 1, function(v) { v <- v[!is.na(v)]; if (!length(v)) NA_real_ else max(tabulate(v + 1, 5)) / length(v) })
    c(MAF = sum(maf >= MIN_MAF, na.rm = TRUE), MAF_and_geno.freq = sum(maf >= MIN_MAF & mx <= MAX_GENO_FREQ, na.rm = TRUE)) }
  out <- rbind(all_genotypes = c(n = length(samples), cnt(Mg)))
  for (r in names(RUNS)) { if (!RUNS[[r]] %in% names(PH)) { say("  column not found in GWAS_Phenotypes: ", RUNS[[r]]); next }
    v <- suppressWarnings(as.numeric(PH[[RUNS[[r]]]])); names(v) <- PH$Selection; s <- intersect(samples, names(v)[is.finite(v)]); out <- rbind(out, setNames(c(length(s), cnt(Mg[, s, drop = FALSE])), colnames(out)))
    rownames(out)[nrow(out)] <- r }
  say("3. markers testable in each run (additive-model filters: MAF >= ", MIN_MAF, " and no genotype class > ", 100 * MAX_GENO_FREQ, "% of the genotypes with a phenotype):"); print(out)
  say("   (the 1-dom / 2-dom models test fewer, because each needs >= 10 genotypes in the smaller class)")
} else say("(skipped: need ", basename(f_plusPF), " and ", basename(master), ")")
cat("\n############ END ############\n")
