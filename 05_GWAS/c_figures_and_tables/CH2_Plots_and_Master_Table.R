## =====================================================================================================================
## CH2_Plots_and_Master_Table.R   (Rhys Brock, MS thesis Ch. 2)    Run AFTER the HPC permutation run has finished (needs only the 7 cache files).
##   Windows:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Plots_and_Master_Table.R")
## STEP A  Manhattan + QQ plots (dark, colour-blind-safe, NO yellow; model also coded by SHAPE: additive = filled circle, 1-dom = triangle).
##         Per-run files OVERWRITE the old ones, same names, same folders:
##            FieldBudbreakGWAS/Final_Results/Manhattan_BB10_pooled.png, Manhattan_BB90_pooled.png, QQ_<run>_by_chromosome.png
##            LowChillGWAS/Final_Output/Manhattan_<Exp>.png, Manhattan_LC_Both.png, QQ_<run>_by_chromosome.png
##         plus the stacked figures Fig_Manhattan_Field, Fig_Manhattan_Forcing_Exp1, _Exp2 and _All (.png/.pdf) in Final_GWAS_RESCUED_permute/.
##         (The 5_Models plots are NOT touched: they come from a different analysis, five gene-action models, and are not part of this run.)
## STEP B  MASTER results table  CH2_GWAS_Master_Results_RESCUED.xlsx, in Margaret's layout, sorted by QTL (chromosome, then position; NOT by trait):
##         one row per peak marker, ONE model per marker (the higher -log10(p) of additive vs 1-dom), R2 from the one-marker model (fit.QTL, Q fixed).
## SETTINGS: set before source() to test or change:
##    PREVIEW <- TRUE      writes everything into <work_dir>/Preview_new_plots instead of overwriting the old files (default FALSE = overwrite)
##    CACHE_DIR <- "..."   cache folder to read (default Final_GWAS_RESCUED_permute/cache)
##    DO_PLOTS / DO_TABLE  <- FALSE to skip a step
## =====================================================================================================================
if (!exists("work_dir")) { cand <- c(Sys.getenv("CH2_DIR"), "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS", getwd(), "~/CH2_GWAS", "~/CH2 GWAS")
  cand <- cand[nzchar(cand) & dir.exists(path.expand(cand))]; if (!length(cand)) stop("Set work_dir <- \"/path/to/CH2 GWAS\" first"); work_dir <- path.expand(cand[1]) }
if (!exists("PREVIEW"))  PREVIEW  <- FALSE
if (!exists("DO_PLOTS")) DO_PLOTS <- TRUE
if (!exists("DO_TABLE")) DO_TABLE <- TRUE
if (!exists("OUT_DIR"))   OUT_DIR   <- file.path(work_dir, "Final_GWAS_RESCUED_permute")
if (!exists("CACHE_DIR")) CACHE_DIR <- file.path(OUT_DIR, "cache")
## fallback: if the perm_<run>.rds files were left loose in the main folder (as downloaded from the HPC), read them from there
if (!length(list.files(CACHE_DIR, "^perm_.*\\.rds$")) && length(list.files(work_dir, "^perm_.*\\.rds$"))) { CACHE_DIR <- work_dir; cat("Reading perm_*.rds from", work_dir, "\n") }
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table", repos = "https://cloud.r-project.org")
if (!requireNamespace("writexl",   quietly = TRUE)) install.packages("writexl",   repos = "https://cloud.r-project.org")
suppressMessages(library(data.table))
REAL_CHROMS <- paste0("Ra0", 1:7); LOCUS_WINDOW <- 10e6
RUN_LAB <- c(BB10_pooled = "Field 10% budbreak", BB90_pooled = "Field 90% budbreak", Exp1.1 = "Forced budbreak Exp 1.1 (40 h)", Exp1.2 = "Forced budbreak Exp 1.2 (112 h)",
             Exp2.1 = "Forced budbreak Exp 2.1 (186 h)", Exp2.2 = "Forced budbreak Exp 2.2 (338 h)", LC_Both = "Forced budbreak, all four experiments")
FIELD_RUNS <- c("BB10_pooled", "BB90_pooled"); FORCE_RUNS <- c("Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both")
F_FIELD <- file.path(work_dir, "FieldBudbreakGWAS", "Final_Results"); F_FORCE <- file.path(work_dir, "LowChillGWAS", "Final_Output")
if (PREVIEW) { PV <- file.path(work_dir, "Preview_new_plots"); F_FIELD <- F_FORCE <- OUT_DIR <- PV }
for (d_ in unique(c(F_FIELD, F_FORCE, OUT_DIR))) dir.create(d_, recursive = TRUE, showWarnings = FALSE)
files <- file.path(CACHE_DIR, paste0("perm_", names(RUN_LAB), ".rds")); names(files) <- names(RUN_LAB); files <- files[file.exists(files)]
if (!length(files)) stop("No perm_<run>.rds files in ", CACHE_DIR)
R <- lapply(files, readRDS); cat("Read", length(R), "runs from", CACHE_DIR, "| PREVIEW =", PREVIEW, "\n")

## ---------------- palette: validated for colour-blind separation; dark; no yellow ----------------
COL_ADD <- "#0B4F9E"; COL_DOM <- "#A02800"                          # dark blue, dark vermillion
COL_ADD_LINE <- "#08336B"; COL_DOM_LINE <- "#5C1700"                  # thresholds (darker, dashed)
MODEL_COL <- c(additive = COL_ADD, "1-dom-alt" = COL_DOM, "1-dom-ref" = COL_DOM)
MODEL_PCH <- c(additive = 16, "1-dom-alt" = 17, "1-dom-ref" = 25)    # circle, triangle up (alt), triangle down (ref)
MODEL_LAB <- c(additive = "Additive", "1-dom-alt" = "1-dom (alt)", "1-dom-ref" = "1-dom (ref)")
INK <- "#1A1A1A"

## chromosome layout from the data
lens <- rbindlist(lapply(R, function(z) z$df[, .(len = max(Position)), by = Chrom]))[, .(len = max(len)), by = Chrom][match(REAL_CHROMS, Chrom)]
offs <- c(0, cumsum(lens$len))[seq_along(REAL_CHROMS)]; names(offs) <- REAL_CHROMS; mids <- offs + lens$len / 2; XMAX <- sum(lens$len)

draw_manh <- function(rid, k = 1, n = 1, letter = NULL, legend_here = TRUE) {
  ## style follows the reference figure: no grey bands, semi-transparent overlapping dots, thin dotted threshold, small legend top-left, panel letter at the far left
  d <- copy(R[[rid]]$df); d[, x := Position + offs[Chrom]]; ymax <- max(c(d$score, d$thr), na.rm = TRUE) * 1.08; ymax <- max(pretty(c(0, ymax)))
  par(mar = c(if (k == n) 3.0 else 0.8, 5.4, 1.3, 0.8), bty = "n", xpd = NA, col.axis = INK, col.lab = INK, fg = INK)
  plot(NA, xlim = c(0, XMAX), ylim = c(0, ymax), xaxt = "n", yaxt = "n", xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  ## 1-dom first, additive on top, so both stay visible where they overlap; same triangle for 1-dom alt and ref here
  for (m in intersect(c("1-dom-ref", "1-dom-alt", "additive"), unique(d$model))) { dm <- d[model == m]; pc <- if (m == "additive") 16 else 17
    points(dm$x, dm$score, pch = pc, cex = if (m == "additive") 0.5 else 0.55, col = adjustcolor(MODEL_COL[[m]], if (m == "additive") 0.4 else 0.95), bg = adjustcolor(MODEL_COL[[m]], if (m == "additive") 0.4 else 0.95), lwd = 0.4) }
  for (m in intersect(c("additive", "1-dom-alt", "1-dom-ref"), unique(d$model))) segments(0, d[model == m]$thr[1], XMAX, d[model == m]$thr[1], lty = 3, lwd = 1.1, col = if (m == "additive") COL_ADD_LINE else COL_DOM_LINE)
  ## thin white gaps between chromosomes
  for (j in 2:length(REAL_CHROMS)) segments(offs[j], 0, offs[j], if (legend_here) ymax * 0.82 else ymax, col = "white", lwd = 2.2)
  at <- pretty(c(0, ymax)); axis(2, at = at[at <= ymax], las = 1, cex.axis = 0.85, lwd = 0.8); mtext(expression(-log[10](italic(p))), 2, line = 2.8, cex = 0.8)
  axis(1, at = c(0, offs[-1], XMAX), labels = FALSE, lwd = 0.8, tck = -0.02)
  if (k == n) { axis(1, at = mids, labels = names(offs), tick = FALSE, cex.axis = 0.8, line = -0.6); mtext("Chr", 1, line = 1.6, adj = 0, cex = 0.7) }
  if (!is.null(letter)) mtext(tolower(letter), 3, line = 0.1, adj = -0.075, font = 2, cex = 1.2)
  if (is.null(letter)) mtext(RUN_LAB[[rid]], 3, line = 0.2, adj = 0, font = 2, cex = 0.8) else mtext(RUN_LAB[[rid]], 3, line = 0.2, adj = 0.03, font = 2, cex = 0.75)
  if (legend_here) legend("topleft", bty = "n", cex = 0.7, legend = c("additive (dotted line = its permutation threshold)", "1-dom (dotted line(s) = its thresholds; alt and ref each have one)"), col = c(COL_ADD, COL_DOM), pch = c(16, 17), pt.bg = c(COL_ADD, COL_DOM), y.intersp = 0.9) }

qq_run <- function(rid) {
  d <- R[[rid]]$df; panels <- c("All", REAL_CHROMS); layout(matrix(1:8, 2, 4, byrow = TRUE)); par(oma = c(0, 0, 2.2, 0))
  for (pn in panels) { par(mar = c(3.3, 3.6, 1.6, 0.6), bty = "l", col.axis = INK, col.lab = INK, fg = INK)
    dd <- if (pn == "All") d else d[Chrom == pn]; mx <- max(c(dd$score, 1), na.rm = TRUE) * 1.05; ex_max <- -log10(0.5 / max(1, dd[model == "additive", .N]))
    plot(NA, xlim = c(0, max(ex_max, 1) * 1.05), ylim = c(0, mx), xlab = "", ylab = "", las = 1, cex.axis = 0.85); abline(0, 1, col = "#555555", lwd = 1)
    for (m in intersect(c("additive", "1-dom-alt", "1-dom-ref"), unique(dd$model))) { s <- sort(dd[model == m]$score); nn <- length(s); if (!nn) next
      ex <- -log10((nn:1 - 0.5) / nn); points(ex, s, pch = MODEL_PCH[[m]], cex = 0.5, col = MODEL_COL[[m]], bg = MODEL_COL[[m]]) }
    mtext(if (pn == "All") "All chromosomes" else pn, 3, line = 0.3, adj = 0, font = 2, cex = 0.8)
    lam <- sapply(intersect(c("additive", "1-dom-alt", "1-dom-ref"), unique(dd$model)), function(m) { p <- 10^(-dd[model == m]$score); round(median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), 2) })
    legend("topleft", bty = "n", cex = 0.62, legend = sprintf("%s  \u03BB = %.2f", MODEL_LAB[names(lam)], lam), col = MODEL_COL[names(lam)], pch = MODEL_PCH[names(lam)], pt.bg = MODEL_COL[names(lam)])
    mtext("Expected -log10(p)", 1, line = 2.1, cex = 0.65); mtext("Observed -log10(p)", 2, line = 2.4, cex = 0.65) }
  mtext(sprintf("QQ plots by chromosome: %s", RUN_LAB[[rid]]), 3, outer = TRUE, font = 2, cex = 0.95, line = 0.4) }

if (DO_PLOTS) {
  ## move the OLD plots into their own folder (Old_plots_v1) before anything is overwritten; not done in PREVIEW
  if (!PREVIEW) for (fd in unique(c(F_FIELD, F_FORCE, OUT_DIR))) {
    old <- list.files(fd, pattern = "^(Manhattan_|QQ_|Fig_Manhattan_).*\\.(png|pdf)$", full.names = TRUE)
    if (length(old)) { bk <- file.path(fd, "Old_plots_v1"); dir.create(bk, showWarnings = FALSE)
      for (o in old) { dest <- file.path(bk, basename(o)); if (!file.exists(dest)) file.copy(o, dest) }  # never overwrite an earlier backup
      cat("Backed up", length(old), "old plot files to", bk, "\n") } }
  for (rid in names(R)) { folder <- if (rid %in% FIELD_RUNS) F_FIELD else F_FORCE
    png(file.path(folder, paste0("Manhattan_", rid, ".png")), width = 7.5, height = 3.2, units = "in", res = 300); layout(1); draw_manh(rid); dev.off()
    png(file.path(folder, paste0("QQ_", rid, "_by_chromosome.png")), width = 10, height = 5.4, units = "in", res = 300); qq_run(rid); dev.off() }
  stack <- function(runs, file, panel_h = 3.0) { runs <- intersect(runs, names(R)); n <- length(runs); if (!n) return(invisible())
    for (dev in c("png", "pdf")) { f <- file.path(OUT_DIR, paste0(file, ".", dev)); h <- panel_h * n + 0.9
      if (dev == "png") png(f, width = 7.5, height = h, units = "in", res = 300) else pdf(f, width = 7.5, height = h)
      layout(matrix(seq_len(n), n, 1)); for (k in seq_len(n)) draw_manh(runs[k], k, n, LETTERS[k], legend_here = (k == 1)); dev.off() } }
  stack(FIELD_RUNS, "Fig_Manhattan_Field"); stack(c("Exp1.1", "Exp1.2"), "Fig_Manhattan_Forcing_Exp1"); stack(c("Exp2.1", "Exp2.2"), "Fig_Manhattan_Forcing_Exp2"); stack("LC_Both", "Fig_Manhattan_Forcing_All", panel_h = 3.4)
  cat("Plots written to:\n  ", F_FIELD, "\n  ", F_FORCE, "\n  ", OUT_DIR, "\n") }

## ---------------- STEP B: master results table ----------------
if (DO_TABLE) {
  cluster_loci <- function(d, window) { d <- copy(d); out <- list()
    while (nrow(d)) { i <- which.max(d$score); L <- d[i]; inw <- d[Chrom == L$Chrom & abs(Position - L$Position) <= window]
      out[[length(out) + 1]] <- data.table(Chrom = L$Chrom, Start_bp = min(inw$Position), End_bp = max(inw$Position), N_sig_markers = uniqueN(inw$Marker), Lead_marker = L$Marker,
                                           Lead_position = L$Position, Model = L$model, Lead_score = L$score, Thresh = L$thr)
      d <- d[!(Chrom == L$Chrom & abs(Position - L$Position) <= window)] }
    if (length(out)) rbindlist(out) else NULL }
  ## peaks per run, from the cached peak table (1-Mb windows; additive and 1-dom ranked together so a marker is reported once with its better model)
  PK <- rbindlist(lapply(names(R), function(r) { p <- R[[r]]$peaks; if (is.null(p) || !nrow(p)) return(NULL); p <- copy(p); p[, Run := r]; p }), fill = TRUE)
  if (!nrow(PK)) stop("No significant peaks in any run.")
  ## one model per marker: if the same marker is listed under both models within a run, keep the higher -log10(p)
  PK <- PK[order(-Lead_score)][!duplicated(paste(Run, Lead_marker))]
  PK[, Trait := RUN_LAB[Run]]
  PK[, Gene_action := ifelse(Model == "additive", "additive", "1-dom")]; PK[, Dom_allele := fifelse(Model == "1-dom-alt", "alt", fifelse(Model == "1-dom-ref", "ref", ""))]
  ## QTL = lead markers of ALL runs grouped within 10 Mb (strongest first), numbered along the genome
  rem <- copy(PK)[, .(Run, Chrom, Position = Lead_position, score = Lead_score)]; rem[, id := .I]; qtl <- integer(nrow(rem)); qn <- 0L
  grp <- list(); while (nrow(rem)) { i <- which.max(rem$score); L <- rem[i]; inw <- rem[Chrom == L$Chrom & abs(Position - L$Position) <= LOCUS_WINDOW]; qn <- qn + 1L; qtl[inw$id] <- qn
    rem <- rem[!(Chrom == L$Chrom & abs(Position - L$Position) <= LOCUS_WINDOW)] }
  PK[, QTLtmp := qtl]; ordq <- PK[, .(Chrom = Chrom[1], mn = min(Lead_position)), by = QTLtmp][order(Chrom, mn)][, QTL := seq_len(.N)]; PK[ordq, QTL := i.QTL, on = "QTLtmp"]
  PK[, Run := factor(Run, names(RUN_LAB))]; setorder(PK, QTL, Lead_position, Run)
  PK[, Region_Mb := { s <- sprintf("%.1f-%.1f", min(Lead_position) / 1e6, max(Lead_position) / 1e6); s }, by = QTL]
  ## the three loci reported in Results (edit the ranges if a locus boundary changes); everything else is a minor locus (Discussion only, listed in the supplement)
  REPORT_LOCI <- data.table(Locus = c("Ra01", "Ra03", "Ra05"), Chrom = c("Ra01", "Ra03", "Ra05"), From_bp = c(0, 0, 30e6), To_bp = c(15e6, 10e6, 40e6))
  PK[, Locus := NA_character_]; for (k in seq_len(nrow(REPORT_LOCI))) PK[Chrom == REPORT_LOCI$Chrom[k] & Lead_position >= REPORT_LOCI$From_bp[k] & Lead_position <= REPORT_LOCI$To_bp[k], Locus := REPORT_LOCI$Locus[k]]
  PK[, Reported := !is.na(Locus)]
  T1_all <- PK[, .(QTL, Locus, Trait, Marker = Lead_marker, Chrom, Position = Lead_position, `Gene action model` = Gene_action, `1-dom allele` = Dom_allele, R2 = round(R2, 3), `-log10(p)` = round(Lead_score, 2), Thresh = round(Thresh, 2))]
  ## MAIN TABLE: only the three reported loci, labelled by locus, sorted by locus then position (higher-scoring of additive / 1-dom per marker)
  T1 <- T1_all[!is.na(Locus)][, .(QTL = Locus, Trait, Marker, Chrom, Position, `Gene action model`, `1-dom allele`, R2, `-log10(p)`, Thresh)]
  T1[, QTL := factor(QTL, REPORT_LOCI$Locus)]; setorder(T1, QTL, Position, Trait); T1[, QTL := as.character(QTL)]
  ## QTL summary (all loci; flag which are reported in Results vs mentioned only in Discussion)
  QS <- PK[, .(Chrom = Chrom[1], Region_Mb = Region_Mb[1], Reported_in_Results = any(Reported), N_traits = uniqueN(Run), Traits = paste(unique(as.character(RUN_LAB[as.character(Run)])), collapse = "; "),
               Best_marker = Lead_marker[which.max(Lead_score)], Best_model = Gene_action[which.max(Lead_score)], Best_log10p = round(max(Lead_score), 2), Max_R2 = round(max(R2, na.rm = TRUE), 3)), by = QTL]
  ## SUPPLEMENT: every marker above its permutation threshold, all traits, one model per marker per trait (higher -log10(p)); QTL = nearest peak lead within LOCUS_WINDOW
  SG <- rbindlist(lapply(names(R), function(r) { d <- copy(R[[r]]$df)[score >= thr]; if (!nrow(d)) return(NULL); d <- d[order(-score)][!duplicated(Marker)]; d[, Run := r]; d }))
  qt <- unique(PK[, .(Chrom, Lp = Lead_position, QTL, Locus)])
  SG[, c("QTL", "Locus") := { j <- vapply(seq_len(.N), function(i) { q <- qt[Chrom == SG$Chrom[i] & abs(Lp - SG$Position[i]) <= LOCUS_WINDOW]; if (!nrow(q)) NA_integer_ else q$QTL[which.min(abs(q$Lp - SG$Position[i]))] }, integer(1)); list(j, PK$Locus[match(j, PK$QTL)]) }]
  SG[, Trait := RUN_LAB[Run]]; SG[, Run := factor(Run, names(RUN_LAB))]
  SG[, `Gene action model` := ifelse(model == "additive", "additive", "1-dom")]; SG[, `1-dom allele` := fifelse(model == "1-dom-alt", "alt", fifelse(model == "1-dom-ref", "ref", ""))]
  SG[, Reported_in_Results := !is.na(Locus)]; setorder(SG, QTL, Position, Run)
  SUPP <- SG[, .(QTL, Reported_in_Results, Trait, Marker, Chrom, Position, `Gene action model`, `1-dom allele`, `-log10(p)` = round(score, 2), Thresh = round(thr, 2))]
  THR <- rbindlist(lapply(names(R), function(r) data.table(Run = r, Trait = RUN_LAB[[r]], n_genotypes = R[[r]]$n, Markers_tested = R[[r]]$n_markers, Model = names(R[[r]]$thr), Permutation_threshold = round(unname(R[[r]]$thr), 2))))
  spaced <- rbindlist(lapply(split(T1, factor(T1$QTL, REPORT_LOCI$Locus)), function(x) rbind(x, x[1][, lapply(.SD, function(v) NA)])), fill = TRUE); spaced <- spaced[-nrow(spaced)]
  outf <- file.path(OUT_DIR, if (PREVIEW) "CH2_GWAS_Master_Results_PREVIEW.xlsx" else "CH2_GWAS_Master_Results_RESCUED.xlsx")
  writexl::write_xlsx(list(`Table 1 (3 loci)` = as.data.frame(spaced), `Table 1 (no spacers)` = as.data.frame(T1), `Supp - all significant` = as.data.frame(SUPP), `QTL summary` = as.data.frame(QS), Thresholds = as.data.frame(THR)), outf)
  fwrite(T1_all[, .(QTL, Locus, Trait, Marker, Chrom, Position)], file.path(OUT_DIR, "peaks_all_for_candidate_genes.csv"))
  cat("\nMaster table:", outf, "\n"); options(width = 220); print(as.data.frame(T1), row.names = FALSE) }
