## =====================================================================================================
## CH2_Verify_Duplicate_Table.R
## Re-computes every number in the duplicate-sample table straight from the raw files and prints it next to
## the value that was claimed in the table, with ok / CHECK. Nothing is saved; everything prints to the console.
## Uses ONLY: G_matrix_ARK_samples.csv, G_matrix_GS_samples.csv and the Unabridged tab of the pedigree file.
## (The H matrix is deliberately not read.)
## Run:  source("C:/Users/RhysB/OneDrive/Desktop/DeleteMe--GMATRIX/CH2_Verify_Duplicate_Table.R")
##   then copy the whole console output back.
## =====================================================================================================
DIR       <- Sys.getenv("CH2_DUP_DIR", "C:/Users/RhysB/OneDrive/Desktop/DeleteMe--GMATRIX")
F_ARK     <- file.path(DIR, "G_matrix_ARK_samples.csv")
F_GS      <- file.path(DIR, "G_matrix_GS_samples.csv")
F_PED     <- file.path(DIR, "Bk Abridged Unabridged 2025_Sept 17_2026.xlsx")
PED_SHEET <- "blkbunabridg"
for (f in c(F_ARK, F_GS, F_PED)) if (!file.exists(f)) stop("File not found: ", f)
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
options(width = 220, digits = 4)
hr <- function(txt) cat("\n", strrep("=", 110), "\n", txt, "\n", strrep("=", 110), "\n", sep = "")
cat("R:", R.version.string, "| readxl", as.character(packageVersion("readxl")), "| run:", format(Sys.time()), "\n")

## ---------- 1. what was claimed in the table ---------------------------------------------------------
PAIRS <- data.frame(
  no  = c("1", "2", "3", "4", "5*", "6*", "7*"),
  a   = c("A_2854T", "A_2825T", "APF_705T", "A_2904T", "A_2811T", "A_2785T", "APF_444TN"),
  b   = c("A_2876T", "A_2860T", "APF_664T", "APF_636T", "A_2823T", "A_2787T", "APF_450TN"),
  claimed_pct = c(97.7, 96.9, 96.8, 96.1, 97.2, 92.9, 93.5),
  real = c("A_2876T", "A_2825T", "APF_664T", "APF_636T", "A_2811T", "A_2785T", NA), stringsAsFactors = FALSE)
CLAIM <- list(   # r to recorded parents, named by the parent as written in the Unabridged tab
  A_2876T = c("A-2575TPF" = 0.42, "APF-370T" = 0.51), A_2854T = c("Ponca" = -0.15, "A-2710T" = -0.06),
  A_2825T = c("A-2587T" = 0.43),                      A_2860T = c("A-2541T" = 0.03, "Ponca" = -0.01),
  APF_664T = c("APF-472T" = 0.34, "APF-122" = 0.52),  APF_705T = c("A-2575TPF" = 0.04, "APF-406TN" = 0.07),
  APF_636T = c("APF-460" = 0.29, "APF-432T" = 0.49),  A_2904T = c("A-2547T" = -0.01, "A-2526T" = -0.03),
  A_2811T = c("A-2526T" = 0.58, "A-2547T" = 0.58),    A_2785T = c("A-2491T" = 0.44),
  A_2787T = c("A-2421" = 0.07, "A-2568T" = -0.01),
  APF_444TN = c("APF-236TN" = 0.56, "APF-298TN" = 0.52), APF_450TN = c("APF-236TN" = 0.56, "APF-298TN" = 0.52))

## ---------- 2. helpers ---------------------------------------------------------------------------------
key       <- function(x) toupper(gsub("[-_ ]", "", x))                       # A-2854T / A_2854T -> A2854T
base      <- function(x) sub("(TPF|TN|T)$", "", key(x))                      # drop the T / TN / TPF suffix
rep_strip <- function(x) sub("(?<=[TN])_[0-9]+$", "", x, perl = TRUE)        # A_2868TN_7 -> A_2868TN (replicate tag)
bad_nm    <- function(x) is.na(x) | trimws(x) %in% c("", "NA", "OP", "UNK", "Unknown", "UNKNOWN")
tol <- 0.0055
st  <- function(x, claim, t = tol) ifelse(is.na(claim), "n/a", ifelse(is.na(x), "CHECK", ifelse(abs(x - claim) <= t, "ok", "CHECK")))
read_G <- function(f) { G <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE)); G / sqrt(outer(diag(G), diag(G))) }  # scaled r
R_ARK <- read_G(F_ARK); R_GS <- read_G(F_GS)
rr <- function(Rm, a, b) if (!is.na(a) && !is.na(b) && a %in% rownames(Rm) && b %in% colnames(Rm)) Rm[a, b] else NA_real_
cat("ARK G matrix:", dim(R_ARK), "| GS G matrix:", dim(R_GS), "| row names identical to column names: ARK",
    identical(rownames(R_ARK), colnames(R_ARK)), ", GS", identical(rownames(R_GS), colnames(R_GS)), "\n")
COLS <- colnames(R_ARK); CB <- base(rep_strip(COLS))

## pedigree (Unabridged tab): find the header cell "SELECTION", then read columns relative to it
raw <- as.data.frame(readxl::read_excel(F_PED, sheet = PED_SHEET, col_names = FALSE, col_types = "text", .name_repair = "minimal"), stringsAsFactors = FALSE)
m   <- as.matrix(raw); hit <- which(matrix(trimws(m) %in% "SELECTION", nrow = nrow(m)), arr.ind = TRUE)[1, ]; hrow <- hit[1]; hcol <- hit[2]
ped <- data.frame(xl_row = seq_len(nrow(raw)) - hrow + 3,                   # header sits on Excel row 3 in this file
                  sel = trimws(raw[[hcol]]), p1 = trimws(raw[[hcol + 2]]), p2 = trimws(raw[[hcol + 4]]),
                  disc = trimws(raw[[hcol + 6]]), cultivar = trimws(raw[[hcol + 7]]), stringsAsFactors = FALSE)
ped <- ped[seq_len(nrow(ped)) > hrow & !is.na(ped$sel) & ped$sel != "", ]
ped$cross <- ifelse(bad_nm(ped$p1) | bad_nm(ped$p2), NA, mapply(function(a, b) paste(sort(c(key(a), key(b))), collapse = "|"), ped$p1, ped$p2))
cv <- ped[!is.na(ped$cultivar) & ped$cultivar != "" & ped$cultivar != "NA", ]; cv2sel <- split(base(cv$sel), key(cv$cultivar))
cat("Unabridged rows read:", nrow(ped), "| header found at sheet cell row", hrow, "col", hcol, "\n")

resolve <- function(nm) {                       # recorded parent name -> G column(s); the first is used
  if (bad_nm(nm)) return(character(0))
  out <- COLS[CB == base(nm)]
  for (s in cv2sel[[key(nm)]]) out <- union(out, COLS[CB == s])                                  # cultivar name -> its selection (Ponca -> A-2538T)
  union(out, COLS[startsWith(CB, key(nm)) & !grepl("^(A|APF)[0-9]", CB)])                       # cultivar-named column (Ponca_Ritter)
}
members <- unique(base(c(PAIRS$a, PAIRS$b)))
ped_rows <- function(lab) ped[base(ped$sel) == base(rep_strip(lab)), ]
rec_parents <- function(lab) { rw <- ped_rows(lab); p <- unique(c(rw$p1, rw$p2)); p[!bad_nm(p)] }
sibs_of <- function(lab) {
  ck <- unique(na.omit(ped_rows(lab)$cross)); sb <- setdiff(unique(base(ped$sel[ped$cross %in% ck])), c(members, base(rep_strip(lab))))
  setdiff(COLS[match(sb, CB)][!is.na(match(sb, CB))], NA)
}

## ---------- 3. recorded parentage straight from the Unabridged tab ---------------------------------------
hr("A. What the Unabridged tab says for each label (check these against the spreadsheet by eye)")
lab_tab <- do.call(rbind, lapply(unique(c(PAIRS$a, PAIRS$b)), function(l) { rw <- ped_rows(l)
  if (!nrow(rw)) return(data.frame(label = l, xl_row = NA, selection = NA, parent1 = NA, parent2 = NA, disc = NA))
  data.frame(label = l, xl_row = rw$xl_row, selection = rw$sel, parent1 = rw$p1, parent2 = rw$p2, disc = rw$disc) }))
print(lab_tab, row.names = FALSE)

## ---------- 4. pair match (r between the two duplicates) ------------------------------------------------
hr("B. Pair match: G relationship between the two duplicates, as % (claimed = table, ARK)")
pt <- data.frame(no = PAIRS$no, pair = paste(PAIRS$a, PAIRS$b, sep = " / "),
                 ARK_pct = round(100 * mapply(function(a, b) rr(R_ARK, a, b), PAIRS$a, PAIRS$b), 1),
                 GS_pct  = round(100 * mapply(function(a, b) rr(R_GS, a, b), PAIRS$a, PAIRS$b), 1), claimed_pct = PAIRS$claimed_pct)
pt$status <- st(pt$ARK_pct, pt$claimed_pct, 0.055); print(pt, row.names = FALSE)

## ---------- 5. r to each recorded parent -----------------------------------------------------------------
hr("C. r between each label and each recorded parent (claimed = table, ARK). 'G column' = which G column the parent name was matched to")
pp <- do.call(rbind, lapply(seq_len(nrow(PAIRS)), function(i) do.call(rbind, lapply(c(PAIRS$a[i], PAIRS$b[i]), function(l) {
  role <- if (is.na(PAIRS$real[i])) "undecided" else if (l == PAIRS$real[i]) "REAL" else "wrong"
  ps <- rec_parents(l); if (!length(ps)) return(NULL)
  do.call(rbind, lapply(ps, function(p) { col <- resolve(p)[1]
    cl <- if (!is.null(CLAIM[[l]]) && p %in% names(CLAIM[[l]])) CLAIM[[l]][[p]] else NA_real_      # NA = table did not list this parent
    data.frame(pair = PAIRS$no[i], label = l, role = role, parent = p, G_column = ifelse(is.na(col), "(not in G)", col),
               ARK = round(rr(R_ARK, l, col), 3), GS = round(rr(R_GS, l, col), 3), claimed = cl, stringsAsFactors = FALSE) })) }))))
pp$status <- ifelse(pp$G_column == "(not in G)", ifelse(is.na(pp$claimed), "n/a (not in G)", "CHECK"), st(pp$ARK, pp$claimed))
print(pp, row.names = FALSE)

## ---------- 6. full-sibs (used for A_2823T, whose parents are not in G) ----------------------------------
hr("D. Recorded full-sibs (same cross in the Unabridged tab, pair members excluded): r to each; claimed A_2823T mean 0.09 (n=4), A_2811T mean 0.56 (n=2)")
for (l in c("A_2823T", "A_2811T")) { sb <- sibs_of(l); v <- sapply(sb, function(s) rr(R_ARK, l, s))
  cat(sprintf("%s  cross: %s\n   sibs in G (n=%d): %s\n   mean r = %.3f\n", l, paste(unique(na.omit(ped_rows(l)$cross)), collapse = ", "), length(sb),
              paste0(sb, " ", round(v, 2), collapse = "; "), mean(v))) }

## ---------- 7. reference values --------------------------------------------------------------------------
hr("E. Reference values (claimed: parent-offspring mean 0.42, SD 0.12 (n=828); two random samples mean 0.00, SD 0.11)")
po <- c(); for (i in which(base(ped$sel) %in% CB & !(base(ped$sel) %in% members))) { child <- COLS[match(base(ped$sel[i]), CB)]
  for (p in c(ped$p1[i], ped$p2[i])) { pc <- resolve(p)[1]; if (!is.na(pc) && !(base(rep_strip(pc)) %in% members)) po <- c(po, rr(R_ARK, child, pc)) } }
ok_cols <- COLS[!(CB %in% members)]; set.seed(1); a <- sample(ok_cols, 30000, TRUE); b <- sample(ok_cols, 30000, TRUE); keep <- a != b
rnd <- R_ARK[cbind(a[keep], b[keep])]
cat(sprintf("parent-offspring (recorded pairs, pair members excluded): n=%d  mean=%.3f  sd=%.3f  | 5th-95th percentile %.2f to %.2f\n", length(po), mean(po), sd(po), quantile(po, .05), quantile(po, .95)))
cat(sprintf("two random samples: n=%d  mean=%.3f  sd=%.3f\n", length(rnd), mean(rnd), sd(rnd)))

## ---------- 8. scan of the whole matrix for other near-identical pairs -------------------------------------
hr("F. Every pair with r >= 0.75 in each matrix (claimed ARK: 14 pairs, 9 at >= 0.90, next highest 0.885)")
for (nm in c("ARK", "GS")) { Rm <- if (nm == "ARK") R_ARK else R_GS
  ut <- which(upper.tri(Rm) & Rm >= 0.75, arr.ind = TRUE)
  s <- data.frame(a = rownames(Rm)[ut[, 1]], b = colnames(Rm)[ut[, 2]], r = round(Rm[ut], 3)); s <- s[order(-s$r), ]
  cat("\n", nm, ": ", nrow(s), " pairs >= 0.75; ", sum(s$r >= 0.90), " at >= 0.90; highest below 0.90 = ", max(s$r[s$r < 0.90]), "\n", sep = ""); print(s, row.names = FALSE) }

## ---------- 9. controls and the A_2868TN replicates ------------------------------------------------------------
hr("G. Controls (deliberate replicates; claimed 0.96 and 0.91)")
cat("A_2538T / Ponca_Ritter:", round(rr(R_ARK, "A_2538T", "Ponca_Ritter"), 3), "| A_2454T / A_2454T_2:", round(rr(R_ARK, "A_2454T", "A_2454T_2"), 3), "\n")
hr("H. A_2868TN replicates (claimed: r between them 0.485; _2 parents 0.47/0.36, sib 0.39; _7 parents 0.16/0.17, sib 0.15, APF_560TN 0.62 vs -0.02)")
reps <- c("A_2868TN_2", "A_2868TN_7"); cat("r between the two replicates:", round(rr(R_ARK, reps[1], reps[2]), 3), "| in GS matrix:", paste(intersect(reps, colnames(R_GS)), collapse = ", "), "\n")
print(ped_rows("A_2868TN")[, c("xl_row", "sel", "p1", "p2", "disc")], row.names = FALSE)
for (l in reps) { ps <- rec_parents("A_2868TN"); cols <- sapply(ps, function(p) resolve(p)[1])
  sb <- sibs_of("A_2868TN"); top <- sort(R_ARK[l, setdiff(COLS, l)], decreasing = TRUE)[1:4]
  cat(sprintf("%s: parents %s | full-sibs %s | r to APF_560TN %.2f\n   top relatives: %s\n", l, paste0(ps, " ", round(sapply(cols, function(c) rr(R_ARK, l, c)), 2), collapse = ", "),
      paste0(sb, " ", round(sapply(sb, function(s) rr(R_ARK, l, s)), 2), collapse = ", "), rr(R_ARK, l, "APF_560TN"), paste0(names(top), " ", round(top, 2), collapse = "; "))) }

## ---------- 10. summary ---------------------------------------------------------------------------------------
hr("SUMMARY")
allst <- c(pt$status, pp$status); cat("Checked", sum(allst != "n/a" & allst != "n/a (not in G)"), "claimed values:", sum(allst == "ok"), "ok,", sum(allst == "CHECK"), "CHECK\n")
if (any(allst == "CHECK")) { cat("Rows marked CHECK:\n"); print(rbind(pt[pt$status == "CHECK", c("no", "pair")], setNames(pp[pp$status == "CHECK", c("pair", "label")], c("no", "pair"))), row.names = FALSE) }
cat("Done. Copy everything above back to Claude.\n")
