## =====================================================================================================================
## CH2_Chromosome_Peak_Map.R   (Rhys Brock, MS thesis Ch. 2; 20 Nov 2026)   -- STANDALONE: chromosome maps of the GWAS peaks, one for field earliness and one for low-chill
##     source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Chromosome_Peak_Map.R")
## Needs NO GWASpoly and NO genotype file: it reads the results workbook that CH2_Final_GWAS_NoLug_QK.R already wrote
##     <work_dir>/Final_GWAS_noLug/CH2_Final_GWAS_Results.xlsx          (sheets Significant_loci + Summary)
##     (optional) <work_dir>/Final_GWAS_noLug_AllModels/CH2_Final_GWAS_Results.xlsx   for the third map: low-chill with general + 2-dom as well
##     (optional) <work_dir>/GENO_Inputs_Seq_Files/Annotated Reference Genome.xlsx     only to draw the chromosomes at their true length
## One lollipop per peak = the lead marker of every locus above its M.eff threshold, in every run (loci of one run within 1 Mb are one peak).
## Peaks from different runs within 1.5 Mb of each other form ONE locus (its highest peak also states the position). Labels are placed automatically (ggrepel) so they do not overlap.
## OUTPUT (slide-ready, 13.33 x 7.5 in, PNG + PDF), each saved to Thesis_Figures AND to its study folder:
##     Fig_Chromosome_map_FieldEarliness.png        field 10% + 90% budbreak (additive + 1-dom)           -> FieldBudbreakGWAS/Final_Results
##     Fig_Chromosome_map_LowChill.png              Exp 1.1, 1.2, 2.1, 2.2 + all four (additive + 1-dom)  -> LowChillGWAS/Final_Output
##     Fig_Chromosome_map_LowChill_5models.png      same low-chill runs with general + 2-dom added        -> LowChillGWAS/Final_Output/5_Models
##   and a Peak_table_for_chromosome_map_<study>.csv next to each Thesis_Figures PNG.
## =====================================================================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(ggplot2) })
if (!requireNamespace("ggrepel", quietly = TRUE) || packageVersion("ggrepel") < "0.9.0") try(install.packages("ggrepel"), silent = TRUE)
if (!requireNamespace("ggrepel", quietly = TRUE)) stop("Please install.packages(\"ggrepel\") once, then source this script again.")

## ================= SETTINGS =================
if (!exists("work_dir")) work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
RES_MAIN <- file.path(work_dir, "Final_GWAS_noLug", "CH2_Final_GWAS_Results.xlsx")
RES_ALT  <- file.path(work_dir, "Final_GWAS_noLug_AllModels", "CH2_Final_GWAS_Results.xlsx")
if (!exists("MAKE_LOWCHILL_5MODELS")) MAKE_LOWCHILL_5MODELS <- TRUE       # TRUE = also draw the low-chill map with general + 2-dom (needs the AllModels workbook); field is always additive + 1-dom
GENE_FILE <- file.path(work_dir, "GENO_Inputs_Seq_Files", "Annotated Reference Genome.xlsx")
OUT_DIR   <- file.path(work_dir, "Thesis_Figures")
FIELD_DIR <- file.path(work_dir, "FieldBudbreakGWAS", "Final_Results")         # same folders as CH2_Final_GWAS_NoLug_QK.R
LC_DIR    <- file.path(work_dir, "LowChillGWAS", "Final_Output"); LC5_DIR <- file.path(LC_DIR, "5_Models")
MERGE_WINDOW   <- 1e6                   # bp: loci of the same run closer than this on a chromosome are ONE peak (the highest one)
CLUSTER_WINDOW <- 1.5                   # Mb: peaks of different runs closer than this count as ONE locus
REAL_CHROMS <- paste0("Ra0", 1:7)
## run order, short tag (used on the labels), legend text and colour. Field = F10 / F90, low-chill = E1.1 ... E2.2, all four experiments = ALL (black).
## Colours are the colour-blind-checked categorical slots; shapes + the tag text in every label block carry the identity as well, so nothing relies on colour alone.
RUN_INFO <- data.table(
  Run   = c("BB10_pooled", "BB90_pooled", "Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both"),
  Tag   = c("F10", "F90", "E1.1", "E1.2", "E2.1", "E2.2", "ALL"),
  Name  = c("Field 10% budbreak", "Field 90% budbreak", "Low-chill Exp 1.1", "Low-chill Exp 1.2", "Low-chill Exp 2.1", "Low-chill Exp 2.2", "Low-chill all four"),
  Color = c("#eb6834", "#eda100", "#2a78d6", "#1baf7a", "#6250d6", "#e87ba4", "#222222"))
FAM_SHAPE <- c("additive" = 21, "1-dom" = 24, "general" = 22, "2-dom" = 23)      # circle, triangle, square, diamond
FAM_LABEL <- c("additive" = "additive", "1-dom" = "1-dom (alt or ref)", "general" = "general", "2-dom" = "2-dom (alt or ref)")
LABEL_SIZE <- 3.5                       # label text size in mm (3.5 = 10 pt)
ROW_ROOM <- 2.3                         # extra row height (y-units) per peak in a row, so crowded chromosomes get room for their labels
## ============================================

say <- function(...) cat(paste0(...), "\n", sep = "")
rd_xlsx <- function(f, sheet) { tf <- tempfile(fileext = ".xlsx"); ok <- isTRUE(suppressWarnings(file.copy(f, tf, overwrite = TRUE))); on.exit(unlink(tf))      # copy first: works while the file is open in Excel
  if (!ok) stop("Cannot open ", f, " (is it open in Excel or still syncing from OneDrive?)"); as.data.table(read_excel(tf, sheet = sheet, .name_repair = "minimal")) }
if (!file.exists(RES_MAIN)) stop("Results workbook not found: ", RES_MAIN, "\nRun CH2_Final_GWAS_NoLug_QK.R first (it writes this file).")

## ---------- 1. peaks ----------
peaks_from <- function(LM) {                                        # one row per run x peak (loci of one run within MERGE_WINDOW = one peak)
  if (!"Lead_position" %in% names(LM)) return(NULL)
  LM[, Lead_position := as.numeric(Lead_position)]; LM[, Lead_score := as.numeric(Lead_score)]
  LM <- LM[Chrom %in% REAL_CHROMS & is.finite(Lead_position) & is.finite(Lead_score) & Run %in% RUN_INFO$Run]
  if (!nrow(LM)) return(NULL)
  LM[, Fam := sub("-(alt|ref)$", "", Model)]
  setorder(LM, Run, Chrom, Lead_position); LM[, g := cumsum(c(TRUE, diff(Lead_position) > MERGE_WINDOW)), by = .(Run, Chrom)]
  PK <- LM[, { i <- which.max(Lead_score); .(Model = Model[i], Fam = Fam[i], Lead_marker = Lead_marker[i], Position = Lead_position[i], Score = Lead_score[i], Models_at_peak = paste(sort(unique(Fam)), collapse = " + ")) }, by = .(Run, Chrom, g)][, g := NULL]
  merge(PK, RUN_INFO[, .(Run, Tag)], by = "Run") }
SM <- rd_xlsx(RES_MAIN, "Summary")
PKm <- peaks_from(rd_xlsx(RES_MAIN, "Significant_loci"))                                        # additive + 1-dom, all runs
PKa <- if (MAKE_LOWCHILL_5MODELS && file.exists(RES_ALT)) peaks_from(rd_xlsx(RES_ALT, "Significant_loci")) else NULL     # all six models, low-chill runs only
if (is.null(PKm)) stop("No marker is above its threshold in any run (the Significant_loci sheet only has a note), so there is nothing to map.")
nrun <- if ("n" %in% names(SM)) SM[, .(n = max(as.numeric(n), na.rm = TRUE)), by = Run] else data.table(Run = character(), n = numeric())
RI_ALL <- merge(RUN_INFO, nrun, by = "Run", all.x = TRUE)[Run %in% unique(SM$Run)]; RI_ALL <- RI_ALL[match(RUN_INFO$Run[RUN_INFO$Run %in% RI_ALL$Run], Run)]
RI_ALL[, Legend := ifelse(is.finite(n), sprintf("%s (%s, n = %d)", Name, Tag, as.integer(n)), sprintf("%s (%s)", Name, Tag))]
FIELD_RUNS <- c("BB10_pooled", "BB90_pooled"); LC_RUNS <- c("Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both")

## ---------- 2. chromosome lengths ----------
len <- setNames(rep(NA_real_, 7), REAL_CHROMS)
if (file.exists(GENE_FILE)) { gl <- tryCatch({ tf <- tempfile(fileext = ".xlsx"); file.copy(GENE_FILE, tf, overwrite = TRUE); g <- as.data.table(read_excel(tf, skip = 2, .name_repair = "minimal")); unlink(tf)
  g[, .(len = max(as.numeric(`End position`), na.rm = TRUE)), by = .(Chrom = as.character(Chromosome))] }, error = function(e) NULL)
  if (!is.null(gl)) for (ch in REAL_CHROMS) if (ch %in% gl$Chrom) len[ch] <- gl[Chrom == ch]$len } else say("[gene annotation file not found: chromosomes are drawn only as long as needed to hold the peaks]")
for (ch in REAL_CHROMS) if (!is.finite(len[ch])) len[ch] <- max(c(PKm[Chrom == ch]$Position, if (!is.null(PKa)) PKa[Chrom == ch]$Position, 25e6), na.rm = TRUE) + 2e6
CL <- data.table(Chrom = factor(REAL_CHROMS, levels = REAL_CHROMS), len = unname(len) / 1e6)
XMAX <- ceiling(max(CL$len)) + 4                                                  # a little room right of the longest chromosome for labels
bar_lo <- -1.5; bar_hi <- -0.3
ink <- "#0b0b0b"; txt <- "#1F2933"; mut <- "#52514e"; grid <- "#e1e0d9"; ps <- 4.2

## ---------- 3. one map ----------
make_map <- function(PK0, runs, file_stub, title, subtitle, caption, dirs) {
  PK <- copy(PK0[Run %in% runs]); RI <- RI_ALL[Run %in% runs]
  if (!nrow(PK)) { say("\n[", file_stub, "] no locus above threshold in these runs: nothing to draw."); return(invisible(NULL)) }
  PK[, Run := factor(Run, levels = RI$Run)]; PK[, Chrom := factor(Chrom, levels = REAL_CHROMS)]
  say("\n[", file_stub, "] peaks to draw: ", nrow(PK), " in ", uniqueN(PK$Run), " of ", nrow(RI), " runs.  Runs without any locus above threshold: ", paste(setdiff(RI$Run, PK$Run), collapse = ", "), "")
  ## loci (peaks of different runs close together) and label text
  PK[, x := Position / 1e6]; setorder(PK, Chrom, x); PK[, cl := cumsum(c(TRUE, diff(x) > CLUSTER_WINDOW)), by = Chrom]
  PK[, span := max(x) - min(x), by = .(Chrom, cl)]
  PK[, top := Score == max(Score), by = .(Chrom, cl)]                                  # the highest peak of each locus also carries the locus position
  PK[, lab := ifelse(span >= 0.02, sprintf("%s  %.1f  @%.2f", Tag, Score, x),        # peaks of one locus at different positions: every label says where
              ifelse(top, sprintf("%s  %.1f  @%.2f", Tag, Score, x), sprintf("%s  %.1f", Tag, Score)))]
  ## which side of its locus each label goes: right if there is free room before the next locus, else left, else above the dot
  cw_mb <- 0.6 * LABEL_SIZE * 2.845 / 72 * XMAX / 11.6                                  # approximate width of one label character in Mb
  CLU <- PK[, .(xmin = min(x), xmax = max(x), n = .N, W = max(nchar(lab)) * cw_mb), by = .(Chrom, cl)]; CLU[, side := "R"]
  for (i in seq_len(nrow(CLU))) { o <- CLU[Chrom == CLU$Chrom[i] & cl != CLU$cl[i]]
    rlo <- CLU$xmax[i] + 0.7; rhi <- rlo + CLU$W[i]; lhi <- CLU$xmin[i] - 0.7; llo <- lhi - CLU$W[i]
    rok <- rhi <= XMAX && !any(o$xmax >= rlo - 0.6 & o$xmin <= rhi); lok <- llo >= 0 && !any(o$xmax >= llo & o$xmin <= lhi + 0.6)
    set(CLU, i, "side", if (rok) "R" else if (lok) "L" else if (CLU$n[i] == 1) "U" else "R") }     # no free side: a single peak goes above its dot, a multi-run locus keeps the right side
  PK <- merge(PK, CLU[, .(Chrom, cl, side, cxmin = xmin, cxmax = xmax)], by = c("Chrom", "cl"))
  PK[, `:=`(nx = ifelse(side == "R", cxmax + 0.7 - x, ifelse(side == "L", cxmin - 0.7 - x, 0)), ny = ifelse(side == "U", 3, 0), hj = c(R = 0, L = 1, U = 0.5)[side])]    # all labels of a locus line up at its edge; leader lines join them to the dots
  ## height of each chromosome row (one common y scale; busy rows get more room for their labels)
  rowinfo <- merge(data.table(Chrom = factor(REAL_CHROMS, levels = REAL_CHROMS)), PK[, .(top = max(Score), npk = .N), by = Chrom], by = "Chrom", all.x = TRUE); rowinfo[is.na(top), `:=`(top = 0, npk = 0L)]
  Rhi <- ifelse(rowinfo$npk == 0, 3, pmax(rowinfo$top + 4.5, 5 + ROW_ROOM * rowinfo$npk))
  LIM <- data.table(Chrom = rowinfo$Chrom, hi = Rhi, lo = bar_lo - 0.2)
  EMPTY <- CL[Chrom %in% setdiff(REAL_CHROMS, as.character(PK$Chrom))]
  ## figure
  cols <- setNames(RI$Color, RI$Run); leg <- setNames(RI$Legend, RI$Run)
  fams <- intersect(names(FAM_SHAPE), unique(as.character(PK$Fam))); PK[, Fam := factor(Fam, levels = names(FAM_SHAPE))]
  nr <- min(3, nrow(RI))
  p <- ggplot() +
    geom_blank(data = LIM, aes(x = 0, y = hi)) + geom_blank(data = LIM, aes(x = 0, y = lo)) +
    geom_rect(data = CL, aes(xmin = 0, xmax = len, ymin = bar_lo, ymax = bar_hi), fill = "#d9d8d1", colour = "#898781", linewidth = 0.4) +
    geom_text(data = EMPTY, aes(x = len / 2, y = 1.1, label = "no locus above threshold in any run"), colour = mut, size = LABEL_SIZE, fontface = "italic") +
    geom_segment(data = PK[order(-Score)], aes(x = x, xend = x, y = bar_hi, yend = Score, colour = Run), linewidth = 1, lineend = "round", show.legend = FALSE) +
    geom_point(data = PK[order(-Score)], aes(x = x, y = Score, fill = Run, shape = Fam), size = ps, colour = ink, stroke = 0.45) +
    ggrepel::geom_text_repel(data = PK, aes(x = x, y = Score, label = lab, hjust = hj), direction = "y", nudge_x = PK$nx, nudge_y = PK$ny, size = LABEL_SIZE, colour = ink, bg.color = "white", bg.r = 0.18,
                             box.padding = 0.12, point.padding = 0.2, force = 1.5, force_pull = 1, min.segment.length = 0.1, segment.colour = "#898781", segment.size = 0.3,
                             xlim = c(0, XMAX), ylim = c(0.5, NA), seed = 11, max.overlaps = Inf, max.iter = 30000) +
    scale_fill_manual(values = cols, labels = leg, name = NULL, drop = FALSE, guide = guide_legend(order = 1, nrow = nr, byrow = FALSE, override.aes = list(shape = 21, size = ps, colour = ink))) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = FAM_SHAPE, breaks = fams, labels = FAM_LABEL[fams], name = NULL, guide = guide_legend(order = 2, nrow = max(nr, length(fams)), override.aes = list(fill = "#898781", colour = ink, size = ps))) +
    facet_grid(Chrom ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(breaks = seq(0, 100, 5), limits = c(0, XMAX), expand = expansion(mult = c(0.004, 0.004))) +
    scale_y_continuous(breaks = function(l) { l <- l[is.finite(l)]; if (!length(l)) return(0); hi <- min(floor(max(l) / 5) * 5, 100); if (hi < 5) 0 else seq(0, hi, by = 5) }, expand = c(0, 0)) +
    labs(x = "Position on chromosome (Mb)", y = expression(-log[10](italic(p))), title = title, subtitle = subtitle, caption = caption) +
    theme_minimal(base_size = 13, base_family = "sans") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = grid, linewidth = 0.3),
          plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 14, colour = txt, hjust = 1), panel.spacing.y = unit(0.1, "lines"),
          axis.text.y = element_text(size = 8, colour = "#898781"), axis.title.y = element_text(size = 11, colour = mut), axis.text.x = element_text(size = 11, colour = txt), axis.title.x = element_text(size = 12, colour = txt, margin = margin(t = 4)),
          plot.title.position = "plot", plot.caption.position = "plot",
          plot.title = element_text(face = "bold", size = 19, colour = ink), plot.subtitle = element_text(size = 11, colour = mut, margin = margin(b = 6), lineheight = 1.05), plot.caption = element_text(size = 9, colour = mut, hjust = 0, margin = margin(t = 2)),
          legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top", legend.text = element_text(size = 11, colour = txt), legend.key.size = unit(0.85, "lines"), legend.margin = margin(t = 0, b = 0), legend.spacing.x = unit(1.2, "lines"), legend.key.height = unit(0.95, "lines"), plot.margin = margin(10, 14, 6, 10))
  for (d in dirs) { dir.create(d, recursive = TRUE, showWarnings = FALSE)
    ggsave(file.path(d, paste0(file_stub, ".png")), p, width = 13.33, height = 7.5, dpi = 300, bg = "white"); ggsave(file.path(d, paste0(file_stub, ".pdf")), p, width = 13.33, height = 7.5)
    cat("  wrote ", file.path(d, paste0(file_stub, ".png")), "\n", sep = "") }
  out <- PK[order(match(Chrom, REAL_CHROMS), Position), .(Chrom = as.character(Chrom), Locus = cl, Position_bp = Position, Position_Mb = round(Position / 1e6, 3), Run = as.character(Run), Tag, Peak_score = round(Score, 2), Model = Model, Models_at_peak, Lead_marker)]
  fwrite(out, file.path(OUT_DIR, sub("^Fig_Chromosome_map", "Peak_table_for_chromosome_map", paste0(file_stub, ".csv"))))
  invisible(out) }

## ---------- 4. the maps ----------
SUB <- "Lead marker of every locus above its M.eff threshold (Q + K, DAPC K = 2). Stem height = peak score (-log10 p); labels give run and score; @ = position of the lead marker (Mb)."
res <- list()
res$field <- make_map(PKm, FIELD_RUNS, "Fig_Chromosome_map_FieldEarliness", "Field earliness: where the GWAS peaks sit", SUB,
                      "Field = day of year to 10% / 90% budbreak, 2025-26 pooled (10%: early-3 genotypes start at day 45); additive and 1-dom models. Grey bars = chromosomes at reference length.", c(OUT_DIR, FIELD_DIR))
res$lc <- make_map(PKm, LC_RUNS, "Fig_Chromosome_map_LowChill", "Low-chill forcing: where the GWAS peaks sit", SUB,
                   "Low-chill = forcing BLUEs per experiment and across all four experiments; additive and 1-dom models. Grey bars = chromosomes at reference length.", c(OUT_DIR, LC_DIR))
if (!is.null(PKa)) {
  res$lc5 <- make_map(PKa, LC_RUNS, "Fig_Chromosome_map_LowChill_5models", "Low-chill forcing, all models: where the GWAS peaks sit", SUB,
                      "Low-chill = forcing BLUEs per experiment and across all four; additive, general, 1-dom and 2-dom models. Grey bars = chromosomes at reference length.", c(OUT_DIR, LC5_DIR))
} else if (MAKE_LOWCHILL_5MODELS) say("\n[low-chill, all models] skipped: ", RES_ALT, " not found or no locus above threshold in it.")
options(width = 220)
for (nm in names(res)) if (!is.null(res[[nm]])) { cat(sprintf("\n################ COPY FROM HERE: peaks on the map (%s) ################\n", nm)); print(res[[nm]], nrows = 200); cat("################ END OF COPY ################\n") }
