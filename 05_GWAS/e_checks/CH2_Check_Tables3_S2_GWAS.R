## =====================================================================
## CH2_Check_Tables3_S2_GWAS.R
## Rebuilds the permutation thresholds, lead markers (10 Mb), 1-Mb peaks and regions of Tables 3 and S2 from the saved per-run scores
## (Final_GWAS_permute/cache/perm_*.rds) with its own clustering code, and compares them with the thesis values (read from
## CH2_Permutation_Results.xlsx, which Tables 3 and S2 were typed from). R2 cannot be rebuilt here: it needs GWASpoly::fit.QTL (see the end).
## Needs data.table, readxl.  Set CH2_BASE for another folder.
## =====================================================================
suppressMessages({ library(data.table); library(readxl) })
BASE <- Sys.getenv("CH2_BASE", "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")
CA <- file.path(BASE, "Final_GWAS_permute", "cache"); XL <- file.path(BASE, "Final_GWAS_permute", "CH2_Permutation_Results.xlsx")
RUNS <- c("BB10_pooled", "BB90_pooled", "Exp1.1", "Exp1.2", "Exp2.1", "Exp2.2", "LC_Both")
Z <- setNames(lapply(RUNS, function(r) readRDS(file.path(CA, paste0("perm_", r, ".rds")))), RUNS)
clus <- function(d, w) { out <- list(); while (nrow(d)) { i <- which.max(d$score); L <- d[i]; inw <- d[Chrom == L$Chrom & abs(Position - L$Position) <= w]
  out[[length(out) + 1]] <- data.table(Chrom = L$Chrom, Lead = L$Marker, Pos = L$Position, model = L$model, score = L$score, thr = L$thr, lo = min(inw$Position), hi = max(inw$Position), nsig = uniqueN(inw$Marker))
  d <- d[!(Chrom == L$Chrom & abs(Position - L$Position) <= w)] }; rbindlist(out) }
res <- list()
for (r in RUNS) { z <- Z[[r]]
  thv <- apply(z$mx, 2, function(v) sort(v, decreasing = TRUE)[50])                     # 95th percentile of 1,000 permutation maxima
  cat(sprintf("%-12s n=%d | markers tested %d | thresholds: %s | stored = recomputed: %s\n", r, z$n, z$n_markers, paste(sprintf("%s %.2f", names(thv), thv), collapse = ", "), isTRUE(all.equal(unname(thv), unname(z$thr[names(thv)])))))
  df <- copy(z$df); df[, thr := unname(thv[model])]; sig <- df[score >= thr]
  df <- NULL; if (nrow(sig)) res[[r]] <- list(loci = clus(sig, 10e6), peaks = clus(sig, 1e6), nsig = nrow(sig)) }
W <- list(loci = as.data.table(read_excel(XL, "Table1_Loci")), peaks = as.data.table(read_excel(XL, "All_peaks_1Mb")))
lab <- c(BB10_pooled = "Field 10% budbreak", BB90_pooled = "Field 90% budbreak", Exp1.1 = "Forced budbreak Exp 1.1 (40 h)", Exp1.2 = "Forced budbreak Exp 1.2 (112 h)",
         Exp2.1 = "Forced budbreak Exp 2.1 (186 h)", Exp2.2 = "Forced budbreak Exp 2.2 (338 h)", LC_Both = "Forced budbreak, all four experiments")
chk <- function(kind) { bad <- 0; n <- 0
  for (r in names(res)) { mine <- res[[r]][[kind]]; wb <- W[[kind]][Trait == lab[[r]]]; mk <- if (kind == "loci") "Marker" else "Peak_marker"
    cat(sprintf("  %-38s %s: recomputed %d | in workbook/thesis %d\n", lab[[r]], kind, nrow(mine), nrow(wb)))
    for (i in seq_len(nrow(mine))) { n <- n + 1; w <- wb[get(mk) == mine$Lead[i]]
      if (nrow(w) != 1) { cat("    MISSING in workbook:", mine$Lead[i], "\n"); bad <- bad + 1; next }
      reg <- sprintf("%.2f - %.2f", mine$lo[i] / 1e6, mine$hi[i] / 1e6)
      ok <- abs(round(mine$score[i], 2) - w[["-log10(p)"]]) < 1e-9 && abs(round(mine$thr[i], 2) - w$Thresh) < 1e-9 && identical(reg, w[["Region (Mb)"]]) && identical(mine$model[i], w[[if (kind == "loci") "Gene action model" else "Model"]])
      if (!ok) { bad <- bad + 1; cat("    DIFFERENT:", mine$Lead[i], "| mine", round(mine$score[i], 2), round(mine$thr[i], 2), reg, mine$model[i], "| workbook", w[["-log10(p)"]], w$Thresh, w[["Region (Mb)"]], "\n") } }
    extra <- setdiff(wb[[mk]], mine$Lead); if (length(extra)) { bad <- bad + length(extra); cat("    in workbook but NOT recomputed:", paste(extra, collapse = ", "), "\n") } }
  cat(sprintf("  => %s: %d rows checked, %d problems\n", kind, n, bad)) }
cat("\nLead markers (Table 3):\n"); chk("loci"); cat("\n1-Mb peaks (Table S2):\n"); chk("peaks")
cat("\nR2: the R2 values in Tables 3 and S2 come from GWASpoly::fit.QTL, which needs GWASpoly. To recheck them run, in R with GWASpoly installed:\n",
    "  source(Final_GWAS_permute/CH2_Permutation_GWAS.R)  (it reuses the cache, so it only refits the lead markers) and compare the Table1_Loci sheet.\n")
