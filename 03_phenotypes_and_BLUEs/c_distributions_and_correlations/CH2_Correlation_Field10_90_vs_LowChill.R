## =====================================================================================================================
## CH2_Correlation_Field10_90_vs_LowChill.R   (Rhys Brock, MS thesis Ch. 2; 21 Nov 2026)
## Adds FIELD 90% budbreak to  Fig_Correlation_Field10_vs_each_LowChill_experiment.png
##   Columns (7):  Field 10% pooled | Field 90% pooled | Exp 1.1 | Exp 1.2 | Exp 2.1 | Exp 2.2 | All four
##   Same layout as the original figure (density on the diagonal, scatter below, Pearson r with stars and n above).
## Run:   source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/CH2_Correlation_Field10_90_vs_LowChill.R")
## Needs: PHENO_MasterSheet_CURRENT.xlsx (sheet GWAS_Phenotypes) in work_dir, packages readxl + writexl.
## Output (in <work_dir>/Thesis_Figures; the original figure is NOT overwritten):
##   Fig_Correlation_Field10_and_90_vs_each_LowChill_experiment.png / .pdf
##   Correlation_Field10_and_90_vs_LowChill.xlsx   (r, p, n for every pair)
## Optional: set  master_xlsx <- "C:/.../PHENO_MasterSheet_CURRENT.xlsx"  or  work_dir <- "..."  before source().
## =====================================================================================================================
suppressMessages({ library(readxl); library(writexl) })
if (!exists("work_dir"))   work_dir   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
if (!exists("master_xlsx")) master_xlsx <- file.path(work_dir, "PHENO_MasterSheet_CURRENT.xlsx")
FIG_DIR <- file.path(work_dir, "Thesis_Figures"); dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- read the master sheet (a temp copy, so OneDrive / Excel locks do not matter) ----
if (!file.exists(master_xlsx)) stop("Master sheet not found: ", master_xlsx)
tmp <- tempfile(fileext = ".xlsx"); if (!isTRUE(file.copy(master_xlsx, tmp, overwrite = TRUE))) stop("Cannot copy the master sheet (is it locked by Excel or still online-only in OneDrive?)")
PH <- as.data.frame(read_excel(tmp, sheet = "GWAS_Phenotypes", skip = 2, .name_repair = "minimal"))
unlink(tmp)
PH$Selection <- trimws(as.character(PH$Selection)); PH <- PH[PH$Selection != "APF_630T", ]
col <- function(nm) { if (!nm %in% names(PH)) stop("Column not found in GWAS_Phenotypes: ", nm); suppressWarnings(as.numeric(PH[[nm]])) }

M <- data.frame(`Field 10% pooled` = col("10% 2025-26 pooled, early-3 at day 45"),
                `Field 90% pooled` = col("90% 2025-26 pooled"),
                `Exp 1.1`  = col("BLUE Exp 1.1"), `Exp 1.2` = col("BLUE Exp 1.2"),
                `Exp 2.1`  = col("BLUE Exp 2.1"), `Exp 2.2` = col("BLUE Exp 2.2"),
                `All four` = col("BLUE both years (all 4 experiments)"), check.names = FALSE)

## ---- figure: density on the diagonal, scatter below, Pearson r above (stars: *** < 0.001, ** < 0.01, * < 0.05, . < 0.1) ----
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ifelse(p < 0.1, ".", ""))))
corr_fig <- function(M, file_base, w_px = 3000, h_px = 2800) {
  nm <- names(M); n <- length(nm); out <- list()
  for (fmt in c("png", "pdf")) {
    f <- file.path(FIG_DIR, paste0(file_base, ".", fmt))
    if (fmt == "png") png(f, width = w_px, height = h_px, res = 300) else pdf(f, width = w_px / 300, height = h_px / 300)
    par(mfrow = c(n, n), mar = c(0.25, 0.25, 0.25, 0.25), oma = c(3.2, 3.6, 3.4, 3.4), mgp = c(1.6, 0.5, 0), tcl = -0.25, cex.axis = 0.7)
    for (i in seq_len(n)) for (j in seq_len(n)) {
      xi <- M[[j]]; yi <- M[[i]]
      if (i == j) { v <- xi[is.finite(xi)]; plot(density(v), main = "", xlab = "", ylab = "", axes = FALSE); box()
      } else if (j > i) {
        ok <- is.finite(xi) & is.finite(yi); ct <- cor.test(xi[ok], yi[ok]); plot.new(); box()
        text(0.5, 0.66, "Corr:", col = "grey40", cex = 0.95); text(0.5, 0.42, sprintf("%.3f%s", ct$estimate, stars(ct$p.value)), col = "grey40", cex = 1.15)
        text(0.5, 0.17, sprintf("n = %d", sum(ok)), col = "grey55", cex = 0.75)
        if (fmt == "png") out[[length(out) + 1]] <- data.frame(Trait_1 = nm[i], Trait_2 = nm[j], n = sum(ok), r = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
      } else { ok <- is.finite(xi) & is.finite(yi); plot(xi[ok], yi[ok], pch = 16, cex = 0.45, col = rgb(0, 0, 0, 0.6), axes = FALSE, xlab = "", ylab = ""); box() }
      if (i == n) axis(1, labels = TRUE)
      if (j == 1 && i != 1) axis(2, labels = TRUE)
      usr <- par("usr")
      if (i == 1) { hh <- diff(usr[3:4]) * 0.17; rect(usr[1], usr[4], usr[2], usr[4] + hh, col = "grey90", border = "black", xpd = NA); text(mean(usr[1:2]), usr[4] + hh / 2, nm[j], font = 2, cex = 0.55, xpd = NA) }
      if (j == n) { ww <- diff(usr[1:2]) * 0.17; rect(usr[2], usr[3], usr[2] + ww, usr[4], col = "grey90", border = "black", xpd = NA); text(usr[2] + ww / 2, mean(usr[3:4]), nm[i], srt = 270, font = 2, cex = 0.55, xpd = NA) }
    }
    invisible(dev.off())
  }
  do.call(rbind, out)
}
R <- corr_fig(M, "Fig_Correlation_Field10_and_90_vs_each_LowChill_experiment")
write_xlsx(list(Correlations = R), file.path(FIG_DIR, "Correlation_Field10_and_90_vs_LowChill.xlsx"))
cat("\nFigure and table written to:", FIG_DIR, "\n"); print(R[R$Trait_2 %in% c("Field 10% pooled", "Field 90% pooled") | R$Trait_1 %in% c("Field 10% pooled", "Field 90% pooled"), ], row.names = FALSE)
