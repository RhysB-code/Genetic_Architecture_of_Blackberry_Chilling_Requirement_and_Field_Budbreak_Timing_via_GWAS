## ============================================================================
## CH2_GWAS_Results_Tables.R   (standalone)
## ONE simple table of ALL GWAS results (field earliness + low-chill), laid out like Alexander's Table 1
## (Tables_GWAS_flowering_components_v3_MW_2.xlsx):
##   Trait | Marker | Chrom | Position | Gene action model | R2 | -log10(p) | Thresh
## Q + K (DAPC K = 2), additive and 1-dom only. One row per significant locus x model (lead SNP of the region), grouped by trait.
## Reads CH2_Final_GWAS_Results.xlsx (written by CH2_Final_GWAS_NoLug_QK.R); no GWAS rerun.
## Output:  <work_dir>/CH2_GWAS_Results_Table.xlsx   (work_dir = C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS), sheets as in Alexander's workbook:
##   Table 1                  lead SNP of every significant region, all runs
##   Supplementary Table 1    every marker above its threshold, one block per run: additive / 1-dom (alt) / 1-dom (ref) -log10(p)  [needs Final_GWAS_noLug/CH2_Final_state.rds]
##   Supplementary Table 2    DAPC (K = 2) membership coefficients per genotype
## R2 = variance explained by the lead marker over Q (R2 of y ~ Q + marker minus R2 of y ~ Q); blank if the marker file cannot be read.
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(openxlsx) })
if (!exists("work_dir")) work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
if (!exists("RES_MAIN")) RES_MAIN <- file.path(work_dir, "Final_GWAS_noLug", "CH2_Final_GWAS_Results.xlsx")
MARKER_FILE <- file.path(work_dir, "GENO_Inputs_Seq_Files", "Overlap_CaptureSeq_FlexSeq_SharedMarkers_GWASready_plusPF.csv")

RUNS <- c("BB10_pooled", "BB90_pooled", "Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both")        # order of the traits in the table
TRAIT_LABEL <- c(BB10_pooled = "Field 10% budbreak (DOY; early-3 = day 45)", BB90_pooled = "Field 90% budbreak (DOY)",
                 Exp1.1 = "Low-chill budbreak - Exp 1.1", Exp1.2 = "Low-chill budbreak - Exp 1.2",
                 Exp2.1 = "Low-chill budbreak - Exp 2.1", Exp2.2 = "Low-chill budbreak - Exp 2.2", LC_Both = "Low-chill budbreak - all four experiments")
MODELS <- c("additive", "1-dom-alt", "1-dom-ref"); MODEL_LABEL <- c(additive = "additive", "1-dom-alt" = "1-dom", "1-dom-ref" = "1-dom")

rd_xlsx <- function(p, sheet) { tf <- tempfile(fileext = ".xlsx"); on.exit(unlink(tf)); file.copy(p, tf, overwrite = TRUE); as.data.table(read_excel(tf, sheet = sheet)) }   # copy first: OneDrive/Excel lock
if (!file.exists(RES_MAIN)) {                                       # look for the workbook anywhere under work_dir
  hit <- list.files(work_dir, "GWAS_Results.*\\.xlsx$", recursive = TRUE, full.names = TRUE); hit <- hit[!grepl("AllModels|Table|~\\$", hit)]
  if (!length(hit)) stop("No CH2_Final_GWAS_Results.xlsx under ", work_dir, ". Run CH2_Final_GWAS_NoLug_QK.R first, or set RES_MAIN to its full path before source().")
  RES_MAIN <- hit[which.max(file.mtime(hit))]; cat("Using", RES_MAIN, "\n") }

## ---- R2 of each lead marker over Q (optional) ------------------------------
GENO <- tryCatch({ if (!file.exists(MARKER_FILE)) stop("marker file not found: ", MARKER_FILE)
  G <- fread(MARKER_FILE, header = TRUE, check.names = FALSE); names(G)[1:3] <- c("Marker", "Chrom", "Position")
  list(G = G, PU = rd_xlsx(RES_MAIN, "Phenotypes_used"), DM = rd_xlsx(RES_MAIN, "DAPC_membership")) }, error = function(e) { message("R2 left blank: ", conditionMessage(e)); NULL })
r2_marker <- function(run, model, chrom, pos) {
  if (is.null(GENO)) return(NA_real_)
  G <- GENO$G; PU <- GENO$PU; DM <- GENO$DM
  lab <- grep(paste0("^", if (run == "BB10_pooled") "Field 10%" else if (run == "BB90_pooled") "Field 90%" else if (run == "LC_Both") "Low-chill ALL" else paste0("Low-chill Exp ", sub("^Exp", "", run), " ")), names(PU), value = TRUE)
  if (length(lab) != 1) return(NA_real_)
  gi <- which(G$Chrom == chrom & G$Position == pos); if (length(gi) != 1) return(NA_real_)
  d <- data.table(Genotype = PU$Genotype, y = suppressWarnings(as.numeric(PU[[lab]])))
  d <- merge(d, DM[, .(Genotype, Q = Cluster_2)], by = "Genotype")
  d <- d[Genotype %in% names(G)]; d[, g := suppressWarnings(as.numeric(unlist(G[gi, d$Genotype, with = FALSE])))]
  d <- d[is.finite(y) & is.finite(g) & is.finite(Q)]; if (nrow(d) < 30) return(NA_real_)
  x <- switch(model, additive = d$g, "1-dom-alt" = as.numeric(d$g >= 1), "1-dom-ref" = as.numeric(d$g <= 3))
  if (length(unique(x)) < 2) return(NA_real_)
  max(0, summary(lm(y ~ Q + x, d))$r.squared - summary(lm(y ~ Q, d))$r.squared) }

## ---- build the table --------------------------------------------------------
SL <- rd_xlsx(RES_MAIN, "Significant_loci")[Run %in% RUNS & Model %in% MODELS]; SM <- rd_xlsx(RES_MAIN, "Summary")
SL <- merge(SL, SM[, .(Run, Model, Thr = as.numeric(Threshold))], by = c("Run", "Model"), all.x = TRUE)
SL[, `:=`(Pos = as.numeric(Lead_position), ci = as.integer(sub("^Ra0?", "", Chrom)), mi = match(Model, MODELS), ri = match(Run, RUNS))]
setorder(SL, ri, ci, Pos, mi)
SL[, R2 := mapply(r2_marker, Run, Model, Chrom, Pos)]
T <- SL[, .(Run, Trait = TRAIT_LABEL[Run], Marker = Lead_marker, Chrom, Position = Pos, `Gene action model` = MODEL_LABEL[Model],
            R2 = round(R2, 3), `-log10(p)` = round(as.numeric(Lead_score), 2), Thresh = round(Thr, 2))]

## ---- write: one sheet, Alexander's Table 1 layout --------------------------
wb <- createWorkbook(); sh <- "Table 1"; addWorksheet(wb, sh)
writeData(wb, sh, "Table 1. Associations identified for field budbreak earliness and low-chill forced budbreak in tetraploid blackberries. Marker is the SNP with the strongest association in each genomic region.", startRow = 1, startCol = 1)
writeData(wb, sh, as.data.frame(t(c("Trait", "Marker", "Chrom", "Position", "Gene action model", "R2", "-log10(p)", "Thresh"))), startRow = 2, startCol = 1, colNames = FALSE)
r <- 3; last <- NULL
for (i in seq_len(nrow(T))) {
  if (!is.null(last) && T$Run[i] != last) r <- r + 1                  # blank row between traits
  writeData(wb, sh, data.frame(T$Trait[i], T$Marker[i], T$Chrom[i], T$Position[i], T$`Gene action model`[i], T$R2[i], T$`-log10(p)`[i], T$Thresh[i]), startRow = r, startCol = 1, colNames = FALSE)
  last <- T$Run[i]; r <- r + 1 }
addStyle(wb, sh, createStyle(fontName = "Times New Roman", fontSize = 12), rows = 1:(r + 1), cols = 1:8, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, createStyle(border = "topbottom", borderStyle = "thin"), rows = 2, cols = 1:8, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, createStyle(numFmt = "0.000"), rows = 3:r, cols = 6, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, createStyle(numFmt = "0.00"), rows = 3:r, cols = 7:8, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, createStyle(numFmt = "0"), rows = 3:r, cols = 4, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, createStyle(border = "bottom", borderStyle = "thin"), rows = r - 1, cols = 1:8, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, sh, cols = 1:8, widths = c(46, 24, 9, 12, 18, 9, 11, 9))

## ---- Supplementary Table 1: every marker above threshold, side-by-side blocks per run (like Alexander's Supp Table 4) ----
RDS <- file.path(dirname(RES_MAIN), "CH2_Final_state.rds")
if (file.exists(RDS)) {
  ST <- readRDS(RDS)$RES; sh2 <- "Supplementary Table 1"; addWorksheet(wb, sh2)
  writeData(wb, sh2, "Supplementary Table 1. SNP markers above the M.eff threshold for field budbreak earliness and low-chill forced budbreak (-log10 p; Q + K, DAPC K = 2).", startRow = 1, startCol = 1)
  col <- 1; maxr <- 3
  for (rid in RUNS) { d <- ST[[rid]]; if (is.null(d)) next
    W <- dcast(d, Marker + Chrom + Position ~ model, value.var = "score"); thr <- unique(d[, .(model, thr)])
    for (m in MODELS) if (!m %in% names(W)) W[[m]] <- NA_real_
    keep <- rowSums(sapply(MODELS, function(m) { t <- thr$thr[thr$model == m]; !is.na(W[[m]]) & W[[m]] >= t }), na.rm = TRUE) > 0
    W <- W[keep]; W[, ci := as.integer(sub("^Ra0?", "", Chrom))]; setorder(W, ci, Position); W[, ci := NULL]
    out <- W[, .(Marker, Chrom, Position, additive = round(additive, 2), `1-dom (alt)` = round(`1-dom-alt`, 2), `1-dom (ref)` = round(`1-dom-ref`, 2))]
    writeData(wb, sh2, TRAIT_LABEL[rid], startRow = 2, startCol = col); writeData(wb, sh2, out, startRow = 3, startCol = col, headerStyle = createStyle(border = "topbottom", borderStyle = "thin"))
    addStyle(wb, sh2, createStyle(numFmt = "0"), rows = 4:(3 + nrow(out)), cols = col + 2, gridExpand = TRUE, stack = TRUE)
    maxr <- max(maxr, 3 + nrow(out)); setColWidths(wb, sh2, cols = col:(col + 5), widths = c(22, 8, 11, 10, 11, 11)); setColWidths(wb, sh2, cols = col + 6, widths = 3); col <- col + 7 }
  addStyle(wb, sh2, createStyle(fontName = "Times New Roman", fontSize = 12), rows = 1:(maxr + 1), cols = 1:(col - 1), gridExpand = TRUE, stack = TRUE)
} else message("Supplementary Table 1 skipped: ", RDS, " not found (CH2_Final_GWAS_NoLug_QK.R writes it with the results workbook)")

## ---- Supplementary Table 2: DAPC membership (like Alexander's Supp Table 3) ----
DM <- tryCatch(rd_xlsx(RES_MAIN, "DAPC_membership"), error = function(e) NULL)
if (!is.null(DM)) { sh3 <- "Supplementary Table 2"; addWorksheet(wb, sh3)
  writeData(wb, sh3, "Supplementary Table 2. Discriminant Analysis of Principal Components (DAPC, K = 2). Membership coefficients for the blackberry panel.", startRow = 1, startCol = 1)
  M <- DM[, .(Genotype, `Cluster 1` = round(Cluster_1, 4), `Cluster 2` = round(Cluster_2, 4), `Assigned cluster` = Assigned_cluster)]
  writeData(wb, sh3, M, startRow = 2, startCol = 1, headerStyle = createStyle(border = "topbottom", borderStyle = "thin"))
  addStyle(wb, sh3, createStyle(fontName = "Times New Roman", fontSize = 12), rows = 1:(nrow(M) + 3), cols = 1:4, gridExpand = TRUE, stack = TRUE); setColWidths(wb, sh3, cols = 1:4, widths = c(24, 11, 11, 16)) }

OUT_XLSX <- file.path(work_dir, "CH2_GWAS_Results_Table.xlsx")
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
print(T[, !"Run"], nrows = 200); cat("\nDone. Wrote", nrow(T), "rows to", OUT_XLSX, "\n")
