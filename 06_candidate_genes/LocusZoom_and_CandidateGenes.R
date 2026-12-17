## =====================================================================
## Locus-zoom plots + candidate-gene table from the GWASpoly runs
## Run AFTER GWAS_LowChill_BLUEs_GWASpoly.R.  Needs: data.table, GWASpoly (to load
## the saved objects), readxl, openxlsx.  install.packages(c("readxl","openxlsx")) if missing.
## =====================================================================
suppressPackageStartupMessages({ library(data.table); library(GWASpoly); library(readxl); library(openxlsx) })

## ---------------- SETTINGS (edit these) ----------------
gwas_dir   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/LowChillGWAS/Final_Output/08_GWAS"
annot_file <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Annotated_Reference_Genome.xlsx"  # Table S8
out_dir    <- file.path(dirname(gwas_dir), "10_LocusZoom_and_Candidates")
COVSETS    <- c("K_only")
HALF_WIN   <- 500e3     # plot window = peak +/- this many bp
GENE_WIN   <- 250e3     # candidate genes = within this of the peak SNP (or of the sig. interval)
MIN_SCORE_FOR_LOCUS <- 0   # extra filter on peak score (0 = every peak that crossed threshold)
TOP_RUNS_PER_LOCUS  <- 5   # runs listed per locus in the summary
LOCUS_MERGE <- 1e6      # peaks within this distance (same chrom) are one locus
## -------------------------------------------------------
dir.create(file.path(out_dir, "LocusZoom"), recursive = TRUE, showWarnings = FALSE)
save_png <- function(f, w, h) { if (capabilities("cairo")) png(f, w, h, units = "in", res = 600, type = "cairo") else png(f, w, h, units = "in", res = 600) }

## ---- annotation (Table S8) ----
an <- as.data.table(read_excel(annot_file, sheet = "Table S8", skip = 2, col_names = FALSE, .name_repair = "minimal"))
an <- an[-1]                                   # header row (row 3 of sheet)
setnames(an, c("ID","Chr","Start","End","Strand","nr_match","nr_desc","AT_match","AT_desc","SP_match","SP_desc","TR_match","TR_desc","RS_match","RS_desc"))
an[, `:=`(Start = as.numeric(Start), End = as.numeric(End))]
an[, Gene := sub("\\.t[0-9]+$", "", ID)]

## ---- peaks and significant markers from the summary tables ----
sumdir <- file.path(gwas_dir, "09_Summary_Tables")
pk  <- fread(file.path(sumdir, "Peak_markers_all.csv"))
sig <- fread(file.path(sumdir, "Significant_markers_all.csv"))
if (!nrow(pk)) stop("No significant peaks found.")
pk <- pk[Score >= MIN_SCORE_FOR_LOCUS]
setorder(pk, Chrom, Position)
## merge peaks from different runs into loci
pk[, Locus := { l <- 1L; out <- integer(.N); out[1] <- 1L
                for (i in seq_len(.N)[-1]) { if (Chrom[i] != Chrom[i-1] || Position[i] - Position[i-1] > LOCUS_MERGE) l <- l + 1L; out[i] <- l }
                out }]
loci <- pk[, .(Chrom = Chrom[1], MinPos = min(Position), MaxPos = max(Position),
               BestScore = max(Score), nRuns = .N), by = Locus]
loci[, Lead := pk[, .SD[which.max(Score)], by = Locus]$PeakMarker]
loci[, LeadPos := pk[, .SD[which.max(Score)], by = Locus]$Position]
setorder(loci, -BestScore); loci[, LocusID := sprintf("L%02d_%s_%.2fMb", .I, Chrom, LeadPos/1e6)]
fwrite(loci, file.path(out_dir, "Loci_summary.csv"))

## ---- load full score tables ----
load_scores <- function(cs) {
  e <- new.env(); load(file.path(gwas_dir, cs, "Tables", paste0("gwasPoly_objects_", cs, ".RData")), envir = e)
  map <- as.data.frame(e$fit@map); setnames(map, 1:3, c("Marker","Chrom","Position"))
  list(fit = e$fit, thr = e$thr, map = map)
}
G <- setNames(lapply(COVSETS, load_scores), COVSETS)

## ---- genotypes for LD (r^2 with the lead SNP) ----
geno <- fread(file.path(gwas_dir, "00_Input", "geno_GWASpoly_input.csv"))
Mx <- as.matrix(geno[, -(1:3), with = FALSE]); rownames(Mx) <- geno$Marker
r2_with <- function(lead, markers) {
  if (!lead %in% rownames(Mx)) return(rep(NA_real_, length(markers)))
  x <- Mx[lead, ]; m <- intersect(markers, rownames(Mx))
  r <- suppressWarnings(cor(t(Mx[m, , drop = FALSE]), x, use = "pairwise.complete.obs"))^2
  out <- rep(NA_real_, length(markers)); out[match(m, markers)] <- r[, 1]; out
}
ld_col <- function(r2) { r2[is.na(r2)] <- 0; cut_i <- cut(r2, c(-1, .2, .4, .6, .8, 1.01), labels = FALSE)
  c("grey65","#4575b4","#66bd63","#fdae61","#d73027")[cut_i] }

## ---- locus-zoom plotting ----
zoom_plot <- function(chrom, lead, lead_pos, cs, trait, model, file) {
  g <- G[[cs]]; sc <- as.data.frame(g$fit@scores[[trait]])
  md <- model; if (!md %in% colnames(sc)) return(invisible())
  d <- data.table(g$map, Score = sc[[md]], thr = g$thr@threshold[trait, md])
  lo <- lead_pos - HALF_WIN; hi <- lead_pos + HALF_WIN
  w <- d[Chrom == chrom & Position >= lo & Position <= hi & is.finite(Score)]
  if (!nrow(w)) return(invisible())
  w[, r2 := r2_with(lead, Marker)]
  ge <- an[Chr == chrom & End >= lo & Start <= hi]
  ge1 <- ge[, .SD[1], by = Gene]                      # one row per gene model
  save_png(file, 10, 6.2)
  layout(matrix(1:2, 2), heights = c(3.3, 1.7))
  par(mar = c(0.6, 4.6, 3, 1))
  plot(w$Position/1e6, w$Score, pch = 19, col = ld_col(w$r2), cex = 1.1, xlim = c(lo, hi)/1e6,
       ylim = c(0, max(w$Score, w$thr, na.rm = TRUE) * 1.1), xaxt = "n", ylab = expression(-log[10](italic(p))),
       main = sprintf("%s | %s | %s | lead %s", trait, md, cs, lead), cex.main = 0.95)
  abline(h = w$thr[1], lty = 2, col = "red")
  points(lead_pos/1e6, w[Marker == lead, Score][1], pch = 23, bg = "purple", cex = 1.8)
  legend("topright", c("r2 0-.2",".2-.4",".4-.6",".6-.8",".8-1","lead"), pch = c(19,19,19,19,19,23),
         col = c("grey65","#4575b4","#66bd63","#fdae61","#d73027","black"), pt.bg = c(NA,NA,NA,NA,NA,"purple"), cex = 0.7, bty = "n", ncol = 2)
  par(mar = c(4, 4.6, 0.3, 1))
  plot(NA, xlim = c(lo, hi)/1e6, ylim = c(0, 3), yaxt = "n", ylab = "", xlab = sprintf("%s position (Mb)", chrom), bty = "n")
  if (nrow(ge1)) {
    ge1 <- ge1[order(Start)]; ge1[, row := rep_len(c(2.2, 1.2, 0.2), .N)]
    for (i in seq_len(nrow(ge1))) {
      s <- max(ge1$Start[i], lo)/1e6; e <- min(ge1$End[i], hi)/1e6; y <- ge1$row[i]
      hit <- ge1$Start[i] <= lead_pos && ge1$End[i] >= lead_pos
      rect(s, y, e, y + 0.45, col = if (hit) "purple" else "grey40", border = NA)
      lab <- ge1$AT_desc[i]; lab <- if (is.na(lab)) ge1$Gene[i] else substr(lab, 1, 28)
      text((s + e)/2, y + 0.75, lab, cex = 0.45, srt = 0)
    }
  }
  dev.off()
}

## ---- loop over loci: best run per locus, plus every listed run ----
cand <- list()
for (i in seq_len(nrow(loci))) {
  L <- loci[i]; runs <- pk[Locus == L$Locus][order(-Score)]
  for (j in seq_len(min(nrow(runs), TOP_RUNS_PER_LOCUS))) {
    r <- runs[j]
    zoom_plot(r$Chrom, r$PeakMarker, r$Position, r$CovSet, r$Trait, r$Model,
              file.path(out_dir, "LocusZoom", sprintf("%s__%s_%s_%s.png", L$LocusID, r$Trait, r$Model, r$CovSet)))
  }
  ## candidate genes: genes overlapping/near the significant interval of this locus
  sm <- sig[Chrom == L$Chrom & Position >= L$MinPos - 1e6 & Position <= L$MaxPos + 1e6]
  lo <- min(L$LeadPos, sm$Position) - GENE_WIN; hi <- max(L$LeadPos, sm$Position) + GENE_WIN
  ge <- an[Chr == L$Chrom & End >= lo & Start <= hi]
  if (nrow(ge)) {
    ge <- ge[, .SD[1], by = Gene]
    ge[, `:=`(Locus = L$LocusID, LeadSNP = L$Lead, LeadPos = L$LeadPos, BestScore = L$BestScore,
              Dist_to_lead_bp = ifelse(Start <= L$LeadPos & End >= L$LeadPos, 0, pmin(abs(Start - L$LeadPos), abs(End - L$LeadPos))),
              Contains_lead = Start <= L$LeadPos & End >= L$LeadPos,
              nSigMarkersInGene = sapply(seq_len(.N), function(k) sum(sm$Position >= Start[k] & sm$Position <= End[k])),
              Runs_supporting = paste(unique(runs$Trait), collapse = ", "))]
    cand[[i]] <- ge
  }
}
cg <- rbindlist(cand, fill = TRUE)
cg <- cg[, .(Locus, Gene, Protein_ID = ID, Chrom = Chr, Start, End, Strand, Dist_to_lead_bp, Contains_lead, nSigMarkersInGene,
             LeadSNP, LeadPos, BestScore, Runs_supporting, Araport11 = AT_match, Araport11_desc = AT_desc,
             SwissProt = SP_match, SwissProt_desc = SP_desc, nr_desc = sub("<>.*", "", nr_desc), RefSeq = RS_match)]
setorder(cg, -BestScore, Locus, Dist_to_lead_bp)

## ---- top SNP table per trait x covariate set (across experiments) ----
top_snp <- pk[, .SD[which.max(Score)], by = .(CovSet, Trait)][order(-Score)]
top_snp[, GeneContainingSNP := vapply(seq_len(.N), function(k) {
  g <- an[Chr == Chrom[k] & Start <= Position[k] & End >= Position[k]]
  if (!nrow(g)) "intergenic (no gene model spans SNP)" else paste(unique(sub("\\.t[0-9]+$", "", g$ID)), collapse = "; ") }, "")]
lam <- fread(file.path(sumdir, "Genomic_inflation_and_threshold_by_trait_model.csv"))
top_snp <- merge(top_snp, lam[, .(CovSet, Trait, Model, Lambda)], by = c("CovSet","Trait","Model"), all.x = TRUE)
setorder(top_snp, -Score)

wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#305496", fontColour = "white")
add <- function(nm, x) { addWorksheet(wb, nm); writeData(wb, nm, x, headerStyle = hs); freezePane(wb, nm, firstRow = TRUE); setColWidths(wb, nm, 1:ncol(x), "auto") }
add("Top_SNP_per_run", top_snp); add("Loci", loci); add("Candidate_genes", cg)
saveWorkbook(wb, file.path(out_dir, "Candidate_genes_from_GWAS_peaks.xlsx"), overwrite = TRUE)
cat("Done. Output in", out_dir, "\n")
