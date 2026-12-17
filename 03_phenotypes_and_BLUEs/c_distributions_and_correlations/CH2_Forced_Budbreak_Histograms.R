## =====================================================================================================
## CH2_Forced_Budbreak_Histograms.R
## Genotype-level distribution of forced budbreak (BLUE of % budbreak) in each forcing experiment and in all four combined,
## in the same style as CH2_Field_Budbreak_Histograms_2025_2026.R.  Redrawn 23 Nov 2026 from the BLUEs that went into the GWAS
## (CH2_Final_state.rds, ph_q) with the chill hours of the current chill map (Chill_Map_BothYears_CURRENT.xlsx; Modified Weinberger, as applied):
## Exp. 1.1 = 178 h, 1.2 = 250 h, 2.1 = 265 h, 2.2 = 417 h.  If Margaret picks a different chill model, change CHILL below and rerun.
## Output: Fig_Forced_Budbreak_Distributions.png / .pdf (6.5 x 4.4 in, 300 dpi; no title, caption goes in the thesis)
## =====================================================================================================
work_dir <- Sys.getenv("CH2_DIR", "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")
STATE    <- file.path(work_dir, "CH2_Final_state.rds")
OUT_DIR  <- Sys.getenv("CH2_OUT", file.path(work_dir, "Forced_Budbreak_Distributions"))
CHILL    <- c(Exp1.1 = 178, Exp1.2 = 250, Exp2.1 = 265, Exp2.2 = 417)       # hours at 0 to 7.2 degC at collection
COL <- "#2A78D6"; BASE_PT <- 8
for (pk in c("ggplot2", "patchwork")) if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
ph <- as.data.frame(readRDS(STATE)$ph_q)
panel <- function(col, title) {
  v <- ph[[col]]; v <- v[is.finite(v)]; d <- data.frame(v = v)
  cat(sprintf("  %-34s n = %3d | mean %.1f | median %.1f | range %.1f to %.1f\n", title, length(v), mean(v), median(v), min(v), max(v)))
  ggplot(d, aes(v)) + geom_histogram(binwidth = 5, boundary = 0, fill = COL, colour = "white", linewidth = 0.25) +
    geom_vline(xintercept = median(v), linetype = "dashed", linewidth = 0.4) +
    scale_x_continuous(limits = c(-10, 100), breaks = seq(0, 100, 20)) + scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(title = title, x = "BLUE of budbreak (%)", y = "Genotypes") +
    annotate("text", x = Inf, y = Inf, label = sprintf("n = %d\nmedian = %.1f%%", length(v), median(v)), hjust = 1.05, vjust = 1.3, size = BASE_PT * 0.33, family = "serif", lineheight = 0.95) +
    theme_classic(base_size = BASE_PT, base_family = "serif") + theme(plot.title = element_text(size = BASE_PT, face = "plain", hjust = 0))
}
cat("Panels:\n")
P <- list(panel("Exp1.1", sprintf("(A) Exp. 1.1 (%d h)", CHILL[["Exp1.1"]])), panel("Exp1.2", sprintf("(B) Exp. 1.2 (%d h)", CHILL[["Exp1.2"]])),
          panel("Exp2.1", sprintf("(C) Exp. 2.1 (%d h)", CHILL[["Exp2.1"]])), panel("Exp2.2", sprintf("(D) Exp. 2.2 (%d h)", CHILL[["Exp2.2"]])),
          panel("LC_Both", "(E) All four experiments"))
fig <- patchwork::wrap_plots(P, ncol = 3)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT_DIR, "Fig_Forced_Budbreak_Distributions.png"), fig, width = 6.5, height = 4.4, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Fig_Forced_Budbreak_Distributions.pdf"), fig, width = 6.5, height = 4.4, bg = "white")
cat("Saved in", OUT_DIR, "\n")
