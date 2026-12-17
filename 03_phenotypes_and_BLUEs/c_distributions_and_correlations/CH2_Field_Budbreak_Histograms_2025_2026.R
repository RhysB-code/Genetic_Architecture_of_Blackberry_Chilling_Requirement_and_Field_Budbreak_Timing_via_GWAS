## =====================================================================
## CH2_Field_Budbreak_Histograms_2025_2026.R   (thesis version of Field_Earliness_Distributions_by_Year.R)
##   Genotype-level distribution of field budbreak in EACH year, 2025 and 2026 ONLY (2024 is not used anywhere).
##   v2 (23 Nov 2026): the three very early 2026 genotypes are drawn at day 45 (orange), as analysed, so the main distribution is not squeezed.
##   Panels:  (A) 10% budbreak 2025   (B) 10% budbreak 2026   (C) 90% budbreak 2025   (D) 90% budbreak 2026
##            (E) January bud scores 2026 (8 and 22 Jan; genotype means rounded to the nearest score)
## Source:   PHENO_MasterSheet_AllRuns.xlsx, sheet Raw_AllSelections (one row per selection; only rows with "Keep in GWAS" = TRUE).
## Colours:  blue = observed date | orange = filled in, not observed (the 3 very early 2026 genotypes A-2615T, A-2857T, A-2877T).
##           These 3 are drawn at day 45, the value the GWAS trait BB10_2025_2026_d45 analyses (their real dates were 8 to 22 Jan);
##           that is stated in the figure caption in the thesis, not applied here.
##           2025: a missing 10% date was set to the 90% date minus 6 d; those values cannot be told apart in the master sheet,
##           so they are not coloured (say this in the caption).
## Nothing is analysed or changed; the script only reads the master sheet and draws the figure. Everything prints to the console.
## Needs: readxl, ggplot2, patchwork (installed automatically if missing).
## Output (in OUT_DIR):  Fig_Field_Budbreak_Distributions_2025_2026.png / .pdf   (6.5 x 4.6 in, 300 dpi, no title: the caption goes in the thesis)
## =====================================================================

## ================= SETTINGS =================
work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"     # folder that contains (or has subfolders with) the master sheet
IN_XLSX  <- NULL                                           # or type the full path of PHENO_MasterSheet_AllRuns.xlsx
OUT_DIR  <- file.path(work_dir, "Field_Earliness_Distributions")
EARLY3   <- c("A_2615T", "A_2857T", "A_2877T")
COL_OBS  <- "#2A78D6"                                      # observed (blue)
COL_FILL <- "#EB6834"                                      # filled in, not observed (orange)
BASE_PT  <- 8                                              # text size (pt) in the figure
## ============================================

for (pk in c("readxl", "ggplot2", "patchwork")) if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

if (is.null(IN_XLSX) || !file.exists(IN_XLSX)) {
  hit <- list.files(work_dir, "^PHENO_MasterSheet_AllRuns\\.xlsx$", recursive = TRUE, full.names = TRUE)
  hit <- hit[!grepl("~\\$", hit)]                          # ignore Excel lock files
  if (!length(hit)) stop("Could not find PHENO_MasterSheet_AllRuns.xlsx under ", work_dir, ". Set IN_XLSX to its full path.")
  IN_XLSX <- hit[1]
}
cat("Reading:", IN_XLSX, "\n")

## ---------------- read (header is row 3 of the sheet) ----------------
r <- as.data.frame(readxl::read_excel(IN_XLSX, sheet = "Raw_AllSelections", skip = 2), check.names = FALSE)
r <- r[!is.na(r$Selection), ]
r <- r[as.character(r[["Keep in GWAS (one entry per genotype)"]]) %in% c("TRUE", "True", "1"), ]
num <- function(x) suppressWarnings(as.numeric(x))
g <- data.frame(Genotype = r$Selection,
                b10_25 = num(r[["10% budbreak 2025 (DOY)"]]), b10_26 = num(r[["10% budbreak 2026 (DOY)"]]),
                b90_25 = num(r[["90% budbreak 2025 (DOY)"]]), b90_26 = num(r[["90% budbreak 2026 (DOY)"]]),
                jan8   = num(r[["Jan 8 score (0-3)"]]),       jan22  = num(r[["Jan 22 score (0-3)"]]),
                stringsAsFactors = FALSE)
g$b10_26[g$Genotype %in% EARLY3] <- 45                      # drawn at day 45, as analysed in the GWAS trait (BB10_2025_2026_d45)
cat("Selections kept for GWAS:", nrow(g), "\n\n")

## ---------------- one histogram panel ----------------
hist_panel <- function(v, gen, title, filled = FALSE) {
  d <- data.frame(doy = v, gen = gen, stringsAsFactors = FALSE)
  d <- d[is.finite(d$doy), , drop = FALSE]
  d$grp <- if (filled) ifelse(d$gen %in% EARLY3, "Set to day 45", "Observed") else "Observed"
  lv <- unique(c("Observed", d$grp)); d$grp <- factor(d$grp, levels = lv)
  cols <- setNames(c(COL_OBS, COL_FILL)[seq_along(lv)], lv)
  p <- ggplot(d, aes(x = doy, fill = grp)) +
    geom_histogram(binwidth = 1, boundary = -0.5, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = cols, name = NULL) +
    scale_x_continuous(breaks = scales::pretty_breaks(6)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(title = title, x = "Day of year", y = "Genotypes") +
    annotate("text", x = Inf, y = Inf, label = sprintf("n = %d", nrow(d)), hjust = 1.1, vjust = 1.6, size = BASE_PT * 0.33, family = "serif") +
    theme_classic(base_size = BASE_PT, base_family = "serif") +
    theme(plot.title = element_text(size = BASE_PT, face = "plain", hjust = 0), legend.position = if (length(lv) > 1) "bottom" else "none",
          legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = BASE_PT - 1))
  f <- d[d$grp != "Observed", , drop = FALSE]
  if (filled && nrow(f)) {                                              # label the filled-in genotypes with a line pointing at their bar
    f$gen <- sub("^A_", "A-", f$gen)
    lab <- do.call(rbind, lapply(split(f, f$doy), function(z) data.frame(doy = z$doy[1], n = nrow(z), txt = paste0(sort(unique(z$gen)), collapse = "\n"))))
    ytop <- max(table(d$doy[d$grp == "Observed"]), 1)
    lab$x <- lab$doy + 22; lab$y <- ytop * 0.5
    p <- p + geom_segment(data = lab, aes(x = doy + 0.6, y = n, xend = x - 0.6, yend = y), inherit.aes = FALSE, colour = "grey35", linewidth = 0.3) +
      geom_text(data = lab, aes(x = x, y = y, label = txt), inherit.aes = FALSE, hjust = 0, size = BASE_PT * 0.3, lineheight = 0.95, family = "serif", colour = "grey15")
  }
  cat(sprintf("  %-26s n = %3d genotypes | filled in: %d | day of year: min %g, median %g, mean %.1f, max %g\n", title, nrow(d), sum(d$grp != "Observed"),
              min(d$doy), median(d$doy), mean(d$doy), max(d$doy)))
  p
}

cat("Panels:\n")
pA <- hist_panel(g$b10_25, g$Genotype, "(A) 10% budbreak 2025")
pB <- hist_panel(g$b10_26, g$Genotype, "(B) 10% budbreak 2026", filled = TRUE)
pC <- hist_panel(g$b90_25, g$Genotype, "(C) 90% budbreak 2025")
pD <- hist_panel(g$b90_26, g$Genotype, "(D) 90% budbreak 2026")

## January bud scores (2026): genotypes at each score, 8 Jan and 22 Jan side by side
jan <- rbind(data.frame(date = "8 Jan 2026",  score = g$jan8), data.frame(date = "22 Jan 2026", score = g$jan22))
jan <- jan[is.finite(jan$score), , drop = FALSE]
jan$score <- factor(floor(jan$score + 0.5), levels = 0:3); jan$date <- factor(jan$date, levels = c("8 Jan 2026", "22 Jan 2026"))
pE <- ggplot(jan, aes(x = score, fill = date)) +
  geom_bar(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_dodge(width = 0.8), vjust = -0.3, size = BASE_PT * 0.3, family = "serif") +
  scale_fill_manual(values = c(COL_OBS, COL_FILL), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "(E) January bud scores", x = "Bud score (0 to 3)", y = "Genotypes") +
  annotate("text", x = Inf, y = Inf, label = sprintf("n = %d", sum(is.finite(g$jan22))), hjust = 1.1, vjust = 1.6, size = BASE_PT * 0.33, family = "serif") +
  theme_classic(base_size = BASE_PT, base_family = "serif") +
  theme(plot.title = element_text(size = BASE_PT, face = "plain", hjust = 0), legend.position = "bottom", legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = BASE_PT - 1))
cat(sprintf("  %-26s genotypes at score 0,1,2,3 | 8 Jan: %s | 22 Jan: %s\n", "(E) January bud scores",
            paste(as.integer(table(jan$score[jan$date == "8 Jan 2026"])), collapse = ", "), paste(as.integer(table(jan$score[jan$date == "22 Jan 2026"])), collapse = ", ")))

## ---------------- save ----------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig <- patchwork::wrap_plots(list(A = pA, B = pB, C = pC, D = pD, E = pE), design = "ABE\nCDE", widths = c(1, 1, 0.8))
f_png <- file.path(OUT_DIR, "Fig_Field_Budbreak_Distributions_2025_2026.png")
f_pdf <- file.path(OUT_DIR, "Fig_Field_Budbreak_Distributions_2025_2026.pdf")
ggsave(f_png, fig, width = 6.5, height = 4.6, dpi = 300, bg = "white")
ggsave(f_pdf, fig, width = 6.5, height = 4.6, bg = "white")
cat("\nSaved:\n ", f_png, "\n ", f_pdf, "\n")
cat("Send me the PNG and I will place it in the thesis (caption: day of year, 1 Jan = 1; orange = date filled in, not observed;\n",
    "the three early genotypes are analysed at day 45; 2025 dates missing for 10% were set to the 90% date minus 6 d).\n")
