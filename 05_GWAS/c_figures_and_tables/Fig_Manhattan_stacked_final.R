suppressMessages(library(data.table))
REAL_CHROMS <- paste0("Ra0", 1:7); LOCUS_WINDOW <- 10e6
RUN_LAB <- c(BB10_pooled = "Field 10% budbreak", BB90_pooled = "Field 90% budbreak", Exp1.1 = "Forced budbreak Exp. 1.1 (40 h)", Exp1.2 = "Forced budbreak Exp. 1.2 (112 h)",
             Exp2.1 = "Forced budbreak Exp. 2.1 (186 h)", Exp2.2 = "Forced budbreak Exp. 2.2 (338 h)", LC_Both = "Forced budbreak, all four experiments")
FIELD_RUNS <- c("BB10_pooled", "BB90_pooled"); FORCE_RUNS <- c("Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both")
CACHE_DIR <- "/tmp/t3/newc2"; work_dir<-"/tmp/manh"; PREVIEW<-FALSE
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
  par(mar = c(if (k == n) 3.0 else 0.8, 5.4, if (legend_here) 2.2 else 1.3, 0.8), bty = "n", xpd = NA, col.axis = INK, col.lab = INK, fg = INK)
  plot(NA, xlim = c(0, XMAX), ylim = c(0, ymax), xaxt = "n", yaxt = "n", xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  ## 1-dom first, additive on top, so both stay visible where they overlap; same triangle for 1-dom alt and ref here
  for (m in intersect(c("1-dom-ref", "1-dom-alt", "additive"), unique(d$model))) { dm <- d[model == m]; pc <- if (m == "additive") 16 else 17
    points(dm$x, dm$score, pch = pc, cex = if (m == "additive") 0.5 else 0.55, col = adjustcolor(MODEL_COL[[m]], if (m == "additive") 0.4 else 0.95), bg = adjustcolor(MODEL_COL[[m]], if (m == "additive") 0.4 else 0.95), lwd = 0.4) }
  for (m in intersect(c("additive", "1-dom-alt", "1-dom-ref"), unique(d$model))) segments(0, d[model == m]$thr[1], XMAX, d[model == m]$thr[1], lty = 3, lwd = 1.1, col = if (m == "additive") COL_ADD_LINE else COL_DOM_LINE)
  ## thin white gaps between chromosomes
  for (j in 2:length(REAL_CHROMS)) segments(offs[j], 0, offs[j], ymax, col = "white", lwd = 2.2)
  at <- pretty(c(0, ymax)); axis(2, at = at[at <= ymax], las = 1, cex.axis = 0.85, lwd = 0.8); mtext(expression(-log[10](italic(p))), 2, line = 2.8, cex = 0.8)
  axis(1, at = c(0, offs[-1], XMAX), labels = FALSE, lwd = 0.8, tck = -0.02)
  if (k == n) { axis(1, at = mids, labels = names(offs), tick = FALSE, cex.axis = 0.8, line = -0.6); mtext("Chr", 1, line = 1.6, adj = 0, cex = 0.7) }
  if (!is.null(letter)) mtext(tolower(letter), 3, line = 0.1, adj = -0.075, font = 2, cex = 1.2)
  if (is.null(letter)) mtext(RUN_LAB[[rid]], 3, line = 0.2, adj = 0, font = 2, cex = 0.8) else mtext(RUN_LAB[[rid]], 3, line = 0.2, adj = 0.03, font = 2, cex = 0.75)
  if (legend_here) legend(x = XMAX, y = ymax * 1.02, xjust = 1, yjust = 0, horiz = TRUE, bty = "n", cex = 0.72, legend = c("Additive", "1-dom"), col = c(COL_ADD, COL_DOM), pch = c(16, 17), pt.bg = c(COL_ADD, COL_DOM), x.intersp = 0.8, text.width = NA) }


stack <- function(runs, file, panel_h = 3.0, letters = TRUE) { n <- length(runs)
  png(paste0("/tmp/manh/", file, ".png"), width = 7.5, height = panel_h * n + 0.9, units = "in", res = 300)
  layout(matrix(seq_len(n), n, 1)); for (k in seq_len(n)) draw_manh(runs[k], k, n, if (letters) LETTERS[k] else NULL, legend_here = (k == 1)); dev.off() }
stack(FIELD_RUNS, "Fig8"); stack(c("Exp1.1","Exp1.2"), "Fig9"); stack(c("Exp2.1","Exp2.2"), "Fig10"); stack("LC_Both", "Fig11", panel_h = 3.4, letters = FALSE)
