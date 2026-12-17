## 04_marker_density.R -- composite figure of marker density across the genome (100-kb windows),
## as in Chizk et al. (2023): (A) CaptureSeq, (B) FlexSeq, (C) shared, (D) gene density in R. argutus 'Hillquist'.
## Usage: Rscript 04_marker_density.R Annotated_Reference_Genome_Hillquist.xlsx [window_bp=100000]
## Inputs: captureseq_geno.csv.gz, flexseq_geno.csv.gz, Shared_SNPs_list.csv (from 03), annotation workbook
## Outputs: Fig_marker_density_100kb.png/.pdf, Marker_density_100kb.csv, Marker_counts_by_chromosome.csv
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(readxl) })
a <- commandArgs(TRUE); annf <- a[1]; win <- as.numeric(ifelse(is.na(a[2]), 1e5, a[2]))
CH <- sprintf("Ra%02d", 1:7)
pos <- function(f) fread(f, select = c("chrom", "pos"))
fs <- c(CaptureSeq = "captureseq_geno.csv.gz", FlexSeq = "flexseq_geno.csv.gz", Shared = "Shared_SNPs_list.csv")
if (!all(file.exists(fs))) cat("Missing (panel skipped):", fs[!file.exists(fs)], "\n")
sets <- lapply(fs[file.exists(fs)], pos)
ann <- as.data.table(read_excel(annf, skip = 2))
ann <- ann[grepl("\\.t1$", Protein_ID), .(chrom = Chromosome, pos = as.numeric(`Start position`))]   # one row per gene
sets$Genes <- ann
len <- rbindlist(sets)[chrom %in% CH, .(len = max(pos)), by = chrom]
grid <- len[, .(start = seq(0, len, by = win)), by = chrom]
dens <- rbindlist(lapply(names(sets), function(s) {
  x <- sets[[s]][chrom %in% CH][, start := floor(pos / win) * win][, .N, by = .(chrom, start)]
  g <- merge(grid, x, by = c("chrom", "start"), all.x = TRUE); g[is.na(N), N := 0L]; g[, set := s]
}))
fwrite(dens, sprintf("Marker_density_%dkb.csv", win / 1000))
tot <- rbindlist(lapply(names(sets), function(s) sets[[s]][, .(set = s, on_chromosomes = sum(chrom %in% CH), off_chromosomes = sum(!chrom %in% CH))]))
byc <- dcast(rbindlist(lapply(names(sets), function(s) sets[[s]][chrom %in% CH, .N, by = chrom][, set := s])), chrom ~ set, value.var = "N")
fwrite(byc, "Marker_counts_by_chromosome.csv"); print(tot); print(byc)

lab <- c(CaptureSeq = "CaptureSeq SNPs", FlexSeq = "FlexSeq SNPs", Shared = "Shared SNPs", Genes = "Genes")
panel <- function(s) {
  d <- dens[set == s]; d[, chrom := factor(chrom, rev(CH))]
  n <- tot[set == s, on_chromosomes]
  ggplot(d, aes(start / 1e6 + win / 2e6, chrom, fill = pmax(N, 0))) + geom_tile(width = win / 1e6, height = .7) +
    scale_fill_gradientn(colours = c("#F1F3F6", "#9EB6D3", "#2F5D8C", "#11263F"), name = sprintf("per %d kb", win / 1000), trans = if (s == "Genes") "identity" else "sqrt",
      breaks = function(l) { b <- c(0, 10, 50, 100, 200, 400, 800); if (s == "Genes") pretty(l) else b[b <= l[2]] }) +
    scale_x_continuous(expand = c(0, 0), breaks = seq(0, 60, 10)) +
    labs(x = if (s == "Genes") "Physical position (Mb)" else NULL, y = NULL,
         title = sprintf("%s (n = %s)", lab[[s]], format(n, big.mark = ","))) +
    theme_minimal(11) + theme(panel.grid = element_blank(), plot.title = element_text(size = 11, face = "bold"),
                              legend.key.height = unit(10, "pt"))
}
fig <- wrap_plots(lapply(names(sets), panel), ncol = 1) + plot_annotation(tag_levels = "A")
ggsave(sprintf("Fig_marker_density_%dkb.png", win / 1000), fig, width = 9, height = 10, dpi = 300, bg = "white")
ggsave(sprintf("Fig_marker_density_%dkb.pdf", win / 1000), fig, width = 9, height = 10)
