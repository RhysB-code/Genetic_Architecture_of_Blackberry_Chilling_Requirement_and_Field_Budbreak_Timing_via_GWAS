## 03_compare_platforms.R -- shared SNPs and dosage agreement for genotypes sequenced on both platforms.
## Run after 02_updog.R for both platforms, in the same folder:   Rscript 03_compare_platforms.R
## Inputs : captureseq_/flexseq_ geno.csv.gz and postmean.csv.gz, paired_genotypes.csv
## Outputs: Shared_SNPs_list.csv, Shared_SNPs_paired_genotypes_dosages.csv,
##          Platform_dosage_differences.xlsx, Fig_platform_concordance.png/.pdf
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(openxlsx) })
say <- function(...) cat(sprintf(...), "\n")
rd <- function(f) fread(f)
cg <- rd("captureseq_geno.csv.gz"); cp <- rd("captureseq_postmean.csv.gz")
fg <- rd("flexseq_geno.csv.gz");    fp <- rd("flexseq_postmean.csv.gz")
pairs <- fread("paired_genotypes.csv")
pairs <- pairs[final_name %in% names(cg) & final_name %in% names(fg)]
gn <- pairs$final_name
say("Genotypes on both platforms with dosages in both files: %d", length(gn))

## ---- shared SNPs: same chromosome and position, same two alleles ---------------------------
lead <- c("marker", "chrom", "pos", "ref", "alt")
m <- merge(cg[, ..lead], fg[, ..lead], by = c("marker", "chrom", "pos"), suffixes = c("_cap", "_flex"))
m[, status := fifelse(ref_cap == ref_flex & alt_cap == alt_flex, "same",
               fifelse(ref_cap == alt_flex & alt_cap == ref_flex, "swapped", "different alleles"))]
say("Same position on both platforms: %d (same alleles %d, REF/ALT swapped %d, different alleles %d)",
    nrow(m), m[status == "same", .N], m[status == "swapped", .N], m[status == "different alleles", .N])
sh <- m[status != "different alleles"][order(chrom, pos)]
fwrite(sh[, .(marker, chrom, pos, ref = ref_cap, alt = alt_cap, flex_alleles = status)], "Shared_SNPs_list.csv")

## UpDog dosage = copies of the REF allele; flip FlexSeq where its REF/ALT are swapped
pick <- function(d, cols) { x <- as.matrix(d[match(sh$marker, d$marker), ..cols]); rownames(x) <- sh$marker; x }
CP <- pick(cp, gn); FP <- pick(fp, gn); CG <- pick(cg, gn); FG <- pick(fg, gn)
sw <- sh$status == "swapped"; FP[sw, ] <- 4 - FP[sw, ]
## discrete calls for the 5 x 5 table: posterior mean rounded to the nearest dosage, the same rule on both platforms
CG <- round(CP); FG <- round(FP)
D <- abs(CP - FP)

## ---- per-SNP and per-genotype summaries ----------------------------------------------------
bins <- function(x) c(lt0.1 = mean(x < 0.1, na.rm = TRUE), lt0.5 = mean(x < 0.5, na.rm = TRUE),
                      lt1 = mean(x < 1, na.rm = TRUE), ge1 = mean(x >= 1, na.rm = TRUE)) * 100
snp <- data.table(sh[, .(marker, chrom, pos, ref = ref_cap, alt = alt_cap)], round(D, 3))
snp[, mean_abs_diff := round(rowMeans(D, na.rm = TRUE), 3)][, n_pairs := rowSums(!is.na(D))]
gen <- rbindlist(lapply(seq_along(gn), function(j) {
  d <- D[, j]; b <- bins(d); ok <- !is.na(CG[, j]) & !is.na(FG[, j])
  data.table(genotype = gn[j], captureseq_name = pairs$capture_name[j], flexseq_name = pairs$flex_name[j],
             snps_compared = sum(!is.na(d)), mean_abs_diff = round(mean(d, na.rm = TRUE), 3),
             pct_lt0.1 = round(b[1], 1), pct_lt0.5 = round(b[2], 1), pct_lt1 = round(b[3], 1), pct_ge1 = round(b[4], 1),
             pct_discrete_exact = round(100 * mean(CG[ok, j] == FG[ok, j]), 1),
             pct_discrete_within1 = round(100 * mean(abs(CG[ok, j] - FG[ok, j]) <= 1), 1))
}))[order(pct_lt0.5)]
sm <- snp$mean_abs_diff
agree <- data.table(level = c(rep("SNP (mean over genotypes)", 4), rep("every SNP x genotype call", 4)),
  agreement = rep(c("< 0.1", "< 0.5", "< 1", ">= 1 (not in agreement)"), 2),
  n = c(sum(sm < .1, na.rm = TRUE), sum(sm < .5, na.rm = TRUE), sum(sm < 1, na.rm = TRUE), sum(sm >= 1, na.rm = TRUE),
        sum(D < .1, na.rm = TRUE), sum(D < .5, na.rm = TRUE), sum(D < 1, na.rm = TRUE), sum(D >= 1, na.rm = TRUE)))
agree[, pct := round(100 * n / c(rep(sum(!is.na(sm)), 4), rep(sum(!is.na(D)), 4)), 1)]
print(agree)
cm <- table(CaptureSeq = factor(CG, 0:4), FlexSeq = factor(FG, 0:4))

## ---- file with only the paired genotypes at the shared SNPs --------------------------------
both <- data.table(sh[, .(marker, chrom, pos, ref = ref_cap, alt = alt_cap)])
for (j in seq_along(gn)) { both[[paste0(gn[j], "_CaptureSeq")]] <- round(CP[, j], 3); both[[paste0(gn[j], "_FlexSeq")]] <- round(FP[, j], 3) }
fwrite(both, "Shared_SNPs_paired_genotypes_dosages.csv")

## ---- workbook --------------------------------------------------------------------------------
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold")
readme <- data.table(Item = c("Dosage", "Difference", "Per_SNP", "Per_genotype", "Agreement", "Discrete_5x5", "Shared SNP"),
  Description = c("UpDog posterior mean dosage (copies of the REF allele, 0 to 4), tetraploid norm model",
    "|CaptureSeq posterior mean - FlexSeq posterior mean| for the same genotype and SNP",
    "One row per shared SNP in chromosome and position order; one column per paired genotype; mean over genotypes",
    "Mean difference and % of SNPs below each cut-off for each genotype (low values flag possible sample mix-ups)",
    "Counts of shared SNPs by agreement class, per SNP (mean over genotypes) and per individual call",
    "Posterior means rounded to 0-4 on both platforms, cross-tabulated over all paired genotypes x shared SNPs",
    "Passed both platforms' filters, same position and same two alleles (FlexSeq flipped where REF/ALT swapped)"))
for (s in list(list("README", readme), list("Per_SNP", snp), list("Per_genotype", gen), list("Agreement", agree),
               list("Discrete_5x5", as.data.frame.matrix(cm)))) {
  addWorksheet(wb, s[[1]]); writeData(wb, s[[1]], s[[2]], headerStyle = hs, rowNames = s[[1]] == "Discrete_5x5")
  freezePane(wb, s[[1]], firstRow = TRUE); setColWidths(wb, s[[1]], 1:ncol(s[[2]]), "auto")
}
saveWorkbook(wb, "Platform_dosage_differences.xlsx", overwrite = TRUE)

## ---- figure: A 5x5 concordance, B histogram of per-SNP mean difference, C agreement by genotype
ink <- "#1F2933"; hue <- "#2F5D8C"
cmd <- as.data.table(cm)[, `:=`(CaptureSeq = as.integer(as.character(CaptureSeq)), FlexSeq = as.integer(as.character(FlexSeq)), N = as.numeric(N))]
cmd[, pct := 100 * N / sum(N), by = CaptureSeq]
pA <- ggplot(cmd, aes(FlexSeq, CaptureSeq, fill = pct)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = format(N, big.mark = ","), colour = pct > 55), size = 3) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +
  scale_fill_gradient(low = "#EEF2F7", high = hue, limits = c(0, 100), name = "% of\nrow") +
  scale_x_continuous(breaks = 0:4, expand = c(0, 0)) + scale_y_continuous(breaks = 0:4, expand = c(0, 0)) +
  coord_equal() + labs(x = "FlexSeq dosage", y = "CaptureSeq dosage",
  subtitle = sprintf("Exact match %.1f%%", 100 * sum(diag(cm)) / sum(cm))) + theme_minimal(11) + theme(panel.grid = element_blank())
pB <- ggplot(data.table(d = sm), aes(d)) + geom_histogram(binwidth = 0.05, boundary = 0, fill = hue, colour = "white", linewidth = .2) +
  geom_vline(xintercept = c(.1, .5, 1), linetype = 2, colour = "grey40") +
  labs(x = "Mean |dosage difference| per SNP", y = "Shared SNPs",
       subtitle = sprintf("%s SNPs; %.1f%% below 0.5", format(length(sm), big.mark = ","), 100 * mean(sm < .5, na.rm = TRUE))) +
  theme_minimal(11) + theme(panel.grid.minor = element_blank())
gen[, genotype := factor(genotype, genotype)]
pC <- ggplot(gen, aes(pct_lt0.5, genotype)) + geom_segment(aes(x = 0, xend = pct_lt0.5, yend = genotype), colour = "grey80") +
  geom_point(colour = hue, size = 2.4) + scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = "% of shared SNPs in agreement (< 0.5)", y = NULL) + theme_minimal(11) + theme(panel.grid.minor = element_blank())
fig <- (pA | pB | pC) + plot_layout(widths = c(1, 1.1, 1)) + plot_annotation(tag_levels = "A")
ggsave("Fig_platform_concordance.png", fig, width = 14, height = 5.4, dpi = 300, bg = "white")
ggsave("Fig_platform_concordance.pdf", fig, width = 14, height = 5.4)
fwrite(gen, "Per_genotype_agreement.csv")
say("[DONE] %d shared SNPs x %d paired genotypes", nrow(sh), length(gn))
