## =====================================================================================================================
## CH2_Make_BLUEs.R  --  recomputes every BLUE in the sheet "BLUEs" of the master phenotype workbook (prints a check; writes nothing to the workbook)
## Input : C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Master_Phenotype_LowChill_FieldEarliness.xlsx  (sheets Master_Phenotype, LowChill_plots)
## LOW-CHILL (per experiment, Osage and Ouachita are in every lug):
##   1. checks only:  % budbreak ~ check + block + lug number  ->  lug effects (centred, so the mean does not change)
##   2. every plot:   y* = y - (lug effect - mean lug effect)
##   3. average the plots of each genotype x block within an experiment
##   4. Year 1 (Exp 1.1+1.2), Year 2 (Exp 2.1+2.2), all four:  lm(mean ~ genotype + experiment/block); BLUE = marginal mean of the genotype (equal weight on every experiment x block cell)
##   RULE (Margaret): a genotype needs data in >= 3 of the 4 blocks (A-D) within a year (a block counts if scored in either experiment of that year); otherwise it is left out of that year
##   and out of the all-four BLUE for that year's data.
## FIELD: lm(DOY ~ Genotype + factor(Year)) on the genotype-year means, marginal mean per genotype (2025 and 2026; the 3 early genotypes at day 45 in 2026). Single-year traits are the genotype's own value.
## =====================================================================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
work_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
master   <- file.path(work_dir, "Master_Phenotype_LowChill_FieldEarliness.xlsx")
MIN_BLOCKS <- 3
pl <- as.data.table(read_excel(master, sheet = "LowChill_plots")); ph <- as.data.table(read_excel(master, sheet = "Master_Phenotype", .name_repair = "minimal"))
setnames(pl, c("Genotype", "% budbreak", "Check plot", "Lug"), c("g", "y", "chk", "lug")); pl[, `:=`(exp = as.character(Experiment), blk = Block, y = as.numeric(y), lug = factor(lug), isc = chk == "yes")]
pl <- pl[is.finite(y) & g != "APF_630T"]
pl[, ya := NA_real_]
for (e in unique(pl$exp)) {                                    # 1-2: lug correction from the checks of that experiment
  d <- pl[exp == e & isc == TRUE]; fit <- lm(y ~ factor(g) + factor(blk) + lug, data = d)
  cf <- coef(fit); le <- c(0, cf[grep("^lug", names(cf))]); names(le) <- levels(d$lug)[seq_along(le)]; le <- le - mean(le)
  pl[exp == e, ya := y - le[as.character(lug)]] }
gb <- pl[, .(m = mean(ya)), by = .(g, year = ifelse(exp %in% c("1.1", "1.2"), 1L, 2L), exp, blk)]       # 3: genotype x block (x experiment) means
nbl <- gb[, .(n_blocks = uniqueN(blk)), by = .(g, year)]
blue <- function(d) {                                                                                    # 4: lm(m ~ g + exp/block); marginal mean over the existing exp x block cells
  d <- copy(d); d[, cell := paste(exp, blk)]; d[, g := factor(g)]; d[, cell := factor(cell)]
  fit <- if (uniqueN(d$cell) > 1) lm(m ~ g + cell, data = d) else lm(m ~ g, data = d)
  gr <- as.data.table(expand.grid(g = levels(d$g), cell = levels(d$cell))); gr[, p := predict(fit, gr)]; gr[, .(blue = mean(p)), by = g] }
ok1 <- nbl[year == 1 & n_blocks >= MIN_BLOCKS, g]; ok2 <- nbl[year == 2 & n_blocks >= MIN_BLOCKS, g]
b1 <- blue(gb[year == 1 & g %in% ok1]); b2 <- blue(gb[year == 2 & g %in% ok2]); b4 <- blue(gb[(year == 1 & g %in% ok1) | (year == 2 & g %in% ok2)])
## field
pool2 <- function(ids, a, b) { d <- rbind(data.frame(g = ids, yr = "2025", y = a), data.frame(g = ids, yr = "2026", y = b)); d <- d[is.finite(d$y), ]; d$g <- factor(d$g); d$yr <- factor(d$yr)
  fit <- lm(y ~ g + yr, data = d); gr <- expand.grid(g = levels(d$g), yr = levels(d$yr)); gr$p <- predict(fit, gr); bl <- tapply(gr$p, gr$g, mean); unname(bl[match(ids, names(bl))]) }
nm <- function(x) suppressWarnings(as.numeric(ph[[x]])); ids <- ph[[1]]
a10 <- nm("10% budbreak 2025 (DOY, as recorded)"); b10 <- nm("10% budbreak 2026 (DOY, early-3 at day 45)"); a90 <- nm("90% budbreak 2025 (DOY)"); b90 <- nm("90% budbreak 2026 (DOY)")
OUT <- data.table(Genotype = ids)
OUT[, `:=`(n_blocks_Y1 = nbl[year == 1][match(ids, g), n_blocks], n_blocks_Y2 = nbl[year == 2][match(ids, g), n_blocks],
           BLUE_Y1 = b1[match(ids, g), blue], BLUE_Y2 = b2[match(ids, g), blue], BLUE_ALL4 = b4[match(ids, g), blue],
           BB10_2025_2026_d45 = pool2(ids, a10, b10), BB90_2025_2026 = pool2(ids, a90, b90), BB10_2026_d45 = b10, BB90_2025 = a90, BB90_2026 = b90)]
fwrite(OUT, file.path(work_dir, "BLUEs_recomputed.csv"))
cat("Genotypes with a BLUE: Y1", sum(is.finite(OUT$BLUE_Y1)), "| Y2", sum(is.finite(OUT$BLUE_Y2)), "| all four", sum(is.finite(OUT$BLUE_ALL4)), "| field 10% pooled", sum(is.finite(OUT$BB10_2025_2026_d45)), "| 90% pooled", sum(is.finite(OUT$BB90_2025_2026)), "\n")
sh <- tryCatch(as.data.table(read_excel(master, sheet = "BLUEs")), error = function(e) NULL)
if (!is.null(sh)) for (cn in setdiff(names(OUT), "Genotype")) cat(sprintf("%-20s max |recomputed - sheet| = %.6f\n", cn, max(abs(OUT[[cn]] - as.numeric(sh[[cn]][match(OUT$Genotype, sh$Genotype)])), na.rm = TRUE)))
