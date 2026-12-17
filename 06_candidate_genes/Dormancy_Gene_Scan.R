## =====================================================================
## STANDALONE: which GWAS peaks sit near dormancy / chill-relevant genes?
## Reads the Hillquist annotation (Table S8) and your Peak_markers_all.csv, prints the results
## in the R console AND saves the full results as CSV files in Final_Output/14_Dormancy_Gene_Scan/
## (one CSV per gene class with EVERY gene-peak pair, plus the per-peak summary), so nothing is cut off by the print limit.
## Needs: data.table, readxl
## =====================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })

## ---------------- SETTINGS ----------------
work_dir   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
annot_file <- file.path(work_dir, "Annotated Reference Genome.xlsx")
peak_file  <- file.path(work_dir, "LowChillGWAS/Final_Output/08_GWAS/09_Summary_Tables/Peak_markers_all.csv")
out_dir    <- file.path(work_dir, "LowChillGWAS/Final_Output/14_Dormancy_Gene_Scan")
WINDOW     <- 500e3     # a gene counts as "near" a peak if it is within this many bp of the lead SNP
MAX_ROWS   <- 60        # rows printed per category
## -------------------------------------------

for (f in c(annot_file, peak_file)) if (!file.exists(f)) stop("File not found: ", f)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
options(width = 250, datatable.print.nrows = 1000)

## ---- annotation ----
an <- as.data.table(read_excel(annot_file, sheet = "Table S8", skip = 2, col_names = FALSE, .name_repair = "minimal"))[-1]
setnames(an, c("ID","Chr","Start","End","Strand","nr_match","nr_desc","AT_match","AT_desc","SP_match","SP_desc","TR_match","TR_desc","RS_match","RS_desc"))
an[, `:=`(Start = as.numeric(Start), End = as.numeric(End), Gene = sub("\\.t[0-9]+$", "", ID))]
an <- an[grepl("^Ra0[1-7]$", Chr)]
an[, text := do.call(paste, c(lapply(.SD, function(x) fifelse(is.na(x), "", x)), sep = " | ")), .SDcols = c("AT_desc","SP_desc","nr_desc","TR_desc","RS_desc")]
an[, Annotation := substr(fifelse(!is.na(AT_desc), AT_desc, fifelse(!is.na(nr_desc), sub("<>.*", "", nr_desc), "")), 1, 60)]

## ---- peaks ----
pk <- fread(peak_file)
pk[, PeakID := paste0(Chrom, ":", format(Position, big.mark = ",", trim = TRUE))]
cat("Peaks read:", nrow(pk), "rows |", uniqueN(pk$PeakID), "distinct lead SNPs | window = +/-", WINDOW / 1e3, "kb\n")

## ---- gene categories (regular expressions on the annotation text) ----
cats <- list(
  "DAM / SVP-like MADS-box"        = "MADS|AGAMOUS|AGL[0-9]|SHORT VEGETATIVE|(?-i:\\bSVP\\b)|(?-i:\\bDAM[0-9]?\\b)|dormancy-associated|FLOWERING LOCUS C|(?-i:\\bFLC\\b)",
  "VRN1-like / B3 domain"          = "vernalization|(?-i:\\bVRN)|AP2/B3|B3 domain|(?-i:\\bRAV)|ABI3|(?-i:\\bREM[0-9])",
  "Callose / beta-1,3-glucanase / plasmodesmata" = "glycosyl hydrolases? family 17|glucan endo-1,3|1,3-beta-glucan|beta-1,3-glucanase|callose|plasmodesmata|(?-i:\\bPDLP)|glucan synthase",
  "Cold response"                  = "cold|WCOR|(?-i:\\bCOR[0-9]+)|\\bCBF|DREB1|low temperature|temperature-induced|(?-i:\\bICE1)|(?-i:\\bLTI)",
  "ABA / GA / cytokinin"           = "abscisic|(?-i:\\bABA\\b)|NCED|CYP707A|gibberell|GA20|GA3ox|GA2ox|cytokinin|(?-i:\\bCKX)|(?-i:\\bARR[0-9])"
)

pk_j <- copy(pk)
pk_j[, `:=`(lo = Position - WINDOW, hi = Position + WINDOW)]
scan_cat <- function(nm, rx) {
  g <- unique(an[grepl(rx, text, ignore.case = TRUE, perl = TRUE)], by = "Gene")
  cat("\n", strrep("=", 100), "\n", nm, "  |  genes of this type on Ra01-Ra07:", nrow(g), "\n", strrep("=", 100), "\n", sep = "")
  if (!nrow(g)) return(invisible(NULL))
  g[, `:=`(gS = Start, gE = End)]        # separate copies: range-join columns are consumed by the join
  h <- pk_j[g, on = .(Chrom == Chr, lo <= gE, hi >= gS), nomatch = 0, allow.cartesian = TRUE]
  if (!nrow(h)) { cat("No peak within", WINDOW / 1e3, "kb of any of these genes.\n"); return(invisible(NULL)) }
  h[, Dist_bp := fifelse(Start <= Position & End >= Position, 0, pmin(abs(Position - Start), abs(Position - End)))]
  h[, TraitModel := paste0(Trait, " (", Model, ")")]
  out <- h[, .(Start = Start[1], End = End[1], Strand = Strand[1], Annotation = Annotation[1], Dist_bp = Dist_bp[1], BestScore = round(max(Score), 2),
               Threshold = round(Threshold[which.max(Score)], 2), Runs = paste(unique(TraitModel), collapse = "; ")),
           by = .(Gene, Chrom, LeadSNP = PeakMarker)]
  out[, Contains_lead := Dist_bp == 0]
  setorder(out, Dist_bp, -BestScore)
  fwrite(out, file.path(out_dir, paste0("Genes_near_peaks_", gsub("[^A-Za-z0-9]+", "_", nm), ".csv")))      # every pair, not just the printed rows
  cat("Gene-peak pairs within the window:", nrow(out), " (showing the closest", min(MAX_ROWS, nrow(out)), ")\n", sep = "")
  print(out[seq_len(min(MAX_ROWS, .N)), .(Gene, Chrom, Start, End, Strand, Annotation, LeadSNP, Dist_bp, Contains_lead, BestScore, Threshold, Runs)], row.names = FALSE)
  invisible(out)
}
res <- Map(scan_cat, names(cats), cats)

## ---- peak-by-peak summary: which lead SNPs have a candidate class nearby ----
cat("\n", strrep("=", 100), "\nPER-PEAK SUMMARY (number of genes of each class within +/-", WINDOW / 1e3, " kb of the lead SNP)\n", strrep("=", 100), "\n", sep = "")
summ <- unique(pk[, .(PeakID, Chrom, Position, Best = round(max(Score), 2), Runs = paste(unique(paste0(Trait, " (", Model, ")")), collapse = "; ")), by = PeakID])
for (nm in names(cats)) {
  g <- unique(an[grepl(cats[[nm]], text, ignore.case = TRUE, perl = TRUE)], by = "Gene")
  summ[[nm]] <- vapply(seq_len(nrow(summ)), function(i) g[Chr == summ$Chrom[i] & End >= summ$Position[i] - WINDOW & Start <= summ$Position[i] + WINDOW, .N], integer(1))
}
setorder(summ, -Best)
fwrite(summ, file.path(out_dir, "Per_peak_summary.csv"))
print(summ[, c("PeakID", "Best", names(cats)), with = FALSE], row.names = FALSE)
cat("\nReminder: matches come from annotation text only (homology-based). LD in tetraploid blackberry is long, so a gene near a peak is a candidate, not a confirmed causal gene.\n")
cat("\nFull tables saved in:", out_dir, "\n")
