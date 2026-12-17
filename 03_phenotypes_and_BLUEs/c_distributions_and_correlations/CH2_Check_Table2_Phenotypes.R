## =====================================================================
## CH2_Check_Table2_Phenotypes.R
## Recomputes Table 2 (forced + field budbreak phenotypes) from the PLOT-LEVEL and RAW field data in checkinput.xlsx,
## with the model described in Methods (genotype + block fixed; emmeans over blocks; >= 3 blocks; all four experiments in one
## model with block nested in experiment, using only genotype x experiment combinations with >= 3 blocks in that experiment; field: genotype + year). Prints REPORTED vs RECOMPUTED.
## Needs: data.table, readxl, emmeans.   Set CH2_BASE for another folder.  Writes CH2_Table2_check_results.csv to BASE.
## =====================================================================
suppressMessages({ library(data.table); library(readxl); library(emmeans) })
BASE <- Sys.getenv("CH2_BASE", "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")
f <- file.path(BASE, "checkinput.xlsx"); stopifnot(file.exists(f))
rd <- function(s, skip) as.data.table(read_excel(f, sheet = s, skip = skip, .name_repair = "minimal"))
PL <- rd("LowChill_plot_level", 2); BL <- rd("BLUEs_LowChill", 2); GP <- rd("GWAS_Phenotypes", 2)
setnames(PL, c("Selection", "Experiment", "Block", "% budbreak"), c("Sel", "Exp", "Block", "pct"))
PL[, pct := suppressWarnings(as.numeric(pct))]; PL[, Sel := trimws(Sel)]; PL[, Exp := as.character(Exp)]
keep <- GP[tolower(as.character(GP[["Keep in GWAS (one entry per genotype)"]])) %in% c("true", "1", "yes"), trimws(Selection)]
cat("genotypes kept for GWAS:", length(keep), "| plot rows:", nrow(PL), "| rows with a % budbreak:", sum(is.finite(PL$pct)), "\n")
REP <- data.table(
  Exp = c("1.1", "1.2", "2.1", "2.2", "ALL"), plots = c(885, 885, 850, 811, 3431), n = c(204, 204, 194, 184, 299),
  mean = c(6.8, 5.0, 5.6, 19.7, 10.9), median = c(0.7, 0.0, 1.4, 15.3, 6.3), min = c(0.0, -0.3, -1.1, -0.9, -4.3), max = c(72.1, 77.8, 61.1, 87.5, 70.6),
  sd = c(12.6, 10.7, 9.3, 17.2, 12.7), H = c(0.88, 0.85, 0.82, 0.89, 0.92))
blue_fit <- function(d, form, all4 = FALSE) {   # d = plot rows. Model is fitted to genotype x block CELL MEANS (as in Methods).
  d <- d[is.finite(pct)]
  if (all4) { nb <- d[, .(nb = uniqueN(Block)), by = .(Sel, Exp)]; d <- merge(d, nb[nb >= 3, .(Sel, Exp)], by = c("Sel", "Exp")) }   # only genotype x experiment cells with >= 3 blocks IN THAT experiment
  else { nb <- d[, .(nb = uniqueN(Block)), by = Sel]; d <- d[Sel %in% nb[nb >= 3, Sel]] }                                                # single experiment: genotypes with >= 3 blocks
  nplots <- nrow(d)
  d <- d[, .(pct = mean(pct)), by = .(Sel, Exp, Block)]
  d[, Sel := factor(Sel)]; d[, Block := factor(Block)]; d[, EB := factor(paste(Exp, Block))]
  m <- lm(form, data = d); em <- as.data.table(summary(emmeans(m, "Sel", weights = "equal"))); em[, Sel := as.character(Sel)]; list(em = em, nplots = nplots) }
H_of <- function(em) { v <- var(em$emmean); (v - mean(em$SE^2)) / v }
OUT <- list()
for (e in c("1.1", "1.2", "2.1", "2.2", "ALL")) {
  d <- if (e == "ALL") PL[Sel %in% keep] else PL[Exp == e & Sel %in% keep]
  r <- blue_fit(d, if (e == "ALL") pct ~ Sel + EB else pct ~ Sel + Block, all4 = (e == "ALL")); em <- r$em
  rp <- REP[Exp == e]; x <- em$emmean
  got <- c(plots = r$nplots, n = nrow(em), mean = mean(x), median = median(x), min = min(x), max = max(x), sd = sd(x), H = H_of(em))
  for (k in names(got)) {
    ok <- if (k %in% c("plots", "n")) got[[k]] == rp[[k]] else abs(round(got[[k]], if (k == "H") 2 else 1) - rp[[k]]) < 1e-9
    OUT[[length(OUT) + 1]] <- data.table(Experiment = e, Item = k, Reported = rp[[k]], Recomputed = round(got[[k]], 3), Status = if (ok) "OK" else "DIFFERENT") }
}
## field traits: raw 2025 and 2026 dates in GWAS_Phenotypes (2026 10% with the three early genotypes set to day 45)
cn <- names(GP); pick <- function(p) cn[grep(p, cn, fixed = TRUE)][1]
fld <- function(c25, c26, lab, Hrep, mean_r, med_r, mn_r, mx_r, sd_r) {
  d <- rbind(data.table(Sel = trimws(GP$Selection), Year = "2025", y = suppressWarnings(as.numeric(GP[[c25]]))),
             data.table(Sel = trimws(GP$Selection), Year = "2026", y = suppressWarnings(as.numeric(GP[[c26]]))))[Sel %in% keep & is.finite(y)]
  d[, Sel := factor(Sel)]; d[, Year := factor(Year)]; m <- lm(y ~ Sel + Year, d); em <- as.data.table(summary(emmeans(m, "Sel", weights = "equal"))); x <- em$emmean
  got <- c(n = nrow(em), mean = mean(x), median = median(x), min = min(x), max = max(x), sd = sd(x), H = H_of(em)); rp <- c(n = 380, mean = mean_r, median = med_r, min = mn_r, max = mx_r, sd = sd_r, H = Hrep)
  for (k in names(got)) { ok <- if (k == "n") got[[k]] == rp[[k]] else abs(round(got[[k]], if (k == "H") 2 else 1) - rp[[k]]) < 1e-9
    OUT[[length(OUT) + 1]] <<- data.table(Experiment = lab, Item = k, Reported = rp[[k]], Recomputed = round(got[[k]], 3), Status = if (ok) "OK" else "DIFFERENT") } }
c10_25 <- pick("10% 2025 (DOY)"); c10_26 <- pick("10% 2026, early-3"); c90_25 <- pick("90% 2025 (DOY)"); c90_26 <- pick("90% 2026 (DOY)")
cat("field columns used:", c10_25, "|", c10_26, "|", c90_25, "|", c90_26, "\n")
fld(c10_25, c10_26, "Field 10%", 0.70, 59.8, 58.6, 51.4, 79.4, 5.7)
fld(c90_25, c90_26, "Field 90%", 0.73, 65.1, 64.6, 54.0, 83.0, 5.7)
R <- rbindlist(OUT); print(R, nrows = 200); cat(sprintf("\n%d OK | %d DIFFERENT\n", sum(R$Status == "OK"), sum(R$Status == "DIFFERENT")))
fwrite(R, file.path(BASE, "CH2_Table2_check_results.csv"))
