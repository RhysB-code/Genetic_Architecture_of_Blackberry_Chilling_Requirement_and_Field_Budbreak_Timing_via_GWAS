# 09_density_1Mb.R
# Three-panel marker density figure, 1 Mb bins (style of the gene/marker density figure):
#   a  CaptureSeq SNPs passing filters
#   b  FlexSeq SNPs passing filters
#   c  Shared SNPs (same position and alleles on both platforms)
#   The counts CSV also has, per Mb, how many shared SNPs agree (mean |CaptureSeq - FlexSeq| < 0.5)
# Run from the folder that holds the pipeline outputs: Rscript 09_density_1Mb.R
# Outputs: Fig_platform_density_1Mb.png / .pdf, Platform_density_1Mb_counts.csv

suppressMessages({ library(data.table); library(ggplot2); library(grid) })
# run from the folder that holds the pipeline outputs
AGREE <- 0.5   # a shared SNP "agrees" if its mean |CaptureSeq - FlexSeq| dosage difference is below this (counts CSV)

META <- c("snp","marker","chrom","chr","position","pos","ref","alt")
is_meta <- function(h) tolower(h) %in% META
find_col <- function(h, pats) { for (p in pats) { i <- grep(p, h, ignore.case = TRUE); if (length(i)) return(h[i[1]]) }; NULL }
make_key <- function(d) {
  h <- names(d); cc <- find_col(h, c("^chrom$","^chr$")); pc <- find_col(h, c("^pos$","^position$"))
  paste0(d[[cc]], ":", as.numeric(d[[pc]]))
}
read_pm <- function(f, cols) {
  hdr <- names(fread(f, nrows = 0)); meta <- hdr[is_meta(hdr)]
  samp <- intersect(hdr[!is_meta(hdr)], cols)
  d <- fread(f, select = c(meta, samp))
  list(key = make_key(d), m = as.matrix(d[, ..samp]))
}

cap_f <- "captureseq_postmean.csv.gz"; flex_f <- "flexseq_postmean.csv.gz"
samp <- function(f) { h <- names(fread(f, nrows = 0)); h[!is_meta(h)] }
pairs <- intersect(samp(cap_f), samp(flex_f))
cat("Pairs:", length(pairs), "\n")
cap  <- read_pm(cap_f, pairs); flex <- read_pm(flex_f, pairs)

sl <- fread("Shared_SNPs_list.csv"); shared <- make_key(sl)
CP <- cap$m[match(shared, cap$key), pairs, drop = FALSE]
FP <- flex$m[match(shared, flex$key), pairs, drop = FALSE]
md <- rowMeans(abs(CP - FP), na.rm = TRUE)
agree <- shared[!is.na(md) & md < AGREE]
cat(sprintf("Shared SNPs: %d; agreeing (mean diff < %.1f): %d (%.1f%%)\n",
            length(shared), AGREE, length(agree), 100 * length(agree) / length(shared)))

# ---- 1 Mb counts, Ra01-Ra07 only
to_dt <- function(k, set) {
  d <- data.table(chrom = sub(":[^:]*$", "", k), pos = as.numeric(sub(".*:", "", k)))
  d <- d[grepl("^Ra0[1-7]$", chrom)]; d[, bin := floor(pos / 1e6)]; d[, set := set]; d
}
all <- rbind(to_dt(cap$key, "CaptureSeq"), to_dt(flex$key, "FlexSeq"),
             to_dt(shared, "Shared"), to_dt(agree, "Agree"))
chr_len <- all[, .(len_mb = ceiling(max(pos) / 1e6)), by = chrom]       # chromosome ends from marker positions
grid_dt <- chr_len[, .(bin = 0:(len_mb - 1)), by = chrom]
cnt <- all[, .N, by = .(set, chrom, bin)]
full <- rbindlist(lapply(c("CaptureSeq","FlexSeq","Shared","Agree"), function(s) {
  x <- merge(grid_dt, cnt[set == s, .(chrom, bin, N)], by = c("chrom","bin"), all.x = TRUE)
  x[is.na(N), N := 0L]; x[, set := s]; x }))
wide <- dcast(full, chrom + bin ~ set, value.var = "N")
wide[, pct_agree := fifelse(Shared > 0, round(100 * Agree / Shared, 1), NA_real_)]
setcolorder(wide, c("chrom","bin","CaptureSeq","FlexSeq","Shared","Agree","pct_agree"))
setnames(wide, "bin", "Mb_start")
fwrite(wide, "Platform_density_1Mb_counts.csv")
cat("\nRa01 per Mb (Shared / Agree):\n"); print(wide[chrom == "Ra01", .(Mb_start, CaptureSeq, FlexSeq, Shared, Agree)], nrows = 100)
cat(sprintf("\nRa01 21-31 Mb: shared %d, agreeing %d\n",
            wide[chrom == "Ra01" & Mb_start %in% 21:30, sum(Shared)], wide[chrom == "Ra01" & Mb_start %in% 21:30, sum(Agree)]))

# ---- plotting: discrete bins like the reference figure (0 = grey, then 8 classes)
nice_step <- function(x) { s <- x / 8; m <- 10^floor(log10(s)); r <- s / m
  m * (if (r <= 1) 1 else if (r <= 2) 2 else if (r <= 2.5) 2.5 else if (r <= 5) 5 else 10) }
make_panel <- function(s, letter, title, unit_lab) {
  d <- full[set == s]
  step <- nice_step(quantile(d$N[d$N > 0], 0.95))
  br <- c(-Inf, 0, step * 1:7, Inf)
  labs <- c("0", sprintf("%s-%s", c(1, step * 1:6 + 1), step * 1:7), sprintf(">= %s", step * 7 + 1))
  d[, cls := cut(N, br, labels = labs)]
  pal <- c("grey92", rev(viridisLite::viridis(8, end = 0.95)))
  names(pal) <- labs
  d[, chrom := factor(chrom, levels = rev(sprintf("Ra0%d", 1:7)))]
  n_tot <- nrow(all[set == s])
  ggplot(d, aes(xmin = bin, xmax = bin + 1, ymin = as.numeric(chrom) - 0.32, ymax = as.numeric(chrom) + 0.32, fill = cls)) +
    geom_rect(colour = NA) +
    scale_fill_manual(values = pal, drop = FALSE, name = unit_lab) +
    scale_y_continuous(breaks = 1:7, labels = levels(d$chrom), expand = c(0.02, 0.02)) +
    scale_x_continuous(position = "top", breaks = seq(0, 45, 5), labels = paste0(seq(0, 45, 5), "Mb"),
                       limits = c(0, 47), expand = c(0, 0)) +
    labs(title = sprintf("%s  %s (%s SNPs, SNPs per Mb)", letter, title, format(n_tot, big.mark = ",")), x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 11),
          axis.text.y = element_text(colour = "black"), legend.title = element_text(size = 9),
          legend.text = element_text(size = 8), legend.key.size = unit(0.35, "cm"),
          axis.ticks.x = element_line(colour = "black"), axis.line.x.top = element_line(colour = "black"))
}
pa <- make_panel("CaptureSeq", "a", "CaptureSeq", "Markers per Mb")
pb <- make_panel("FlexSeq",    "b", "FlexSeq",    "Markers per Mb")
pc <- make_panel("Shared",     "c", "Shared by CaptureSeq and FlexSeq", "Markers per Mb")

draw <- function() {
  grid.newpage(); pushViewport(viewport(layout = grid.layout(3, 1)))
  for (i in 1:3) print(list(pa, pb, pc)[[i]], vp = viewport(layout.pos.row = i, layout.pos.col = 1))
}
png("Fig_platform_density_1Mb.png", width = 9, height = 10, units = "in", res = 300); draw(); invisible(dev.off())
pdf("Fig_platform_density_1Mb.pdf", width = 9, height = 10); draw(); invisible(dev.off())
cat("\nWrote Fig_platform_density_1Mb.png/.pdf and Platform_density_1Mb_counts.csv\n")

