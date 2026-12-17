## =====================================================================
## CH2 -- correlations of OUR traits with ALEXANDER's flowering BLUEs (terminal only: no plots, no files written)
## Low-chill BLUEs come from the CURRENT master sheet (after the outlier removals / refit).
## Field traits come from the same master sheet (Raw_AllSelections). Alexander's numbers come from his Supplementary Table 1.
## Needs: readxl, data.table
## =====================================================================
suppressPackageStartupMessages({library(readxl); library(data.table)})
work_dir   <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS"
master     <- file.path(work_dir, "PHENO_MasterSheet_AllRuns.xlsx")
alex_file  <- file.path(work_dir, "Tables_GWAS_flowering_components_v3_MW .xlsx")   # note the SPACE before .xlsx (as in your file name)
alex_sheet <- 1      # sheet number or name; the script lists all sheet names so you can change this if it is not the first
## Alexander's columns: leave NULL to auto-find by name (the script prints what it found); or type the exact header text
ALEX <- list(id = NULL, fc_date = NULL, pc_date = NULL, fc_auc = NULL)
## ------------------------------------------------
for (f in c(master, alex_file)) if (!file.exists(f)) stop("File not found: ", f, "\n  Files in the folder that look similar:\n  ", paste(list.files(work_dir, pattern = "PHENO_Master|Tables_GWAS", ignore.case = TRUE), collapse = "\n  "))
cat("Sheets in Alexander's file:", paste(excel_sheets(alex_file), collapse = " | "), "\n")
find_col <- function(nm, pats) { for (p in pats) { h <- grep(p, nm, ignore.case = TRUE, value = TRUE); if (length(h)) return(h[1]) }; stop("could not find a column for: ", paste(pats, collapse = " | ")) }
rd <- function(sheet) { x <- as.data.frame(read_excel(master, sheet = sheet, col_names = FALSE)); hr <- which(!is.na(x[[1]]) & x[[1]] == "Selection")[1]; if (isTRUE(x[[1]][hr + 1] == "Selection")) hr <- hr + 1   # sheet has a group-label row then the column-name row; use the column-name row
  d <- x[(hr + 1):nrow(x), , drop = FALSE]; names(d) <- as.character(unlist(x[hr, ])); d <- d[!is.na(d$Selection) & d$Selection != "Selection", ]; as.data.table(d) }
B <- rd("BLUEs_LowChill"); Rw <- rd("Raw_AllSelections")
Araw <- as.data.frame(read_excel(alex_file, sheet = alex_sheet, col_names = FALSE, .name_repair = "minimal"))
cat("\nFirst 8 rows of Alexander's sheet (so we can see the layout):\n"); print(head(as.data.frame(lapply(Araw, function(z) substr(as.character(z), 1, 22))), 8), row.names = FALSE)
hr <- which(apply(Araw, 1, function(r) any(grepl("^(selection|genotype|name|cultivar|line|id)$", trimws(as.character(r)), ignore.case = TRUE))))[1]
if (is.na(hr)) stop("Could not find the header row in Alexander's sheet. Copy the 8 rows printed above and send them to Claude.")
hdr <- vapply(seq_len(ncol(Araw)), function(j) paste(na.omit(trimws(as.character(Araw[max(1, hr - 1):hr, j]))), collapse = " "), "")   # joins the row above (group label) with the header row
A <- as.data.table(Araw[(hr + 1):nrow(Araw), , drop = FALSE]); names(A) <- make.unique(hdr); nmA <- names(A)
cat("Header row:", hr, "\nColumns:", paste(nmA, collapse = " | "), "\n")
ida <- if (is.null(ALEX$id))      find_col(nmA, c("^selection")) else ALEX$id
fc  <- if (is.null(ALEX$fc_date)) find_col(nmA, c("Flowering date \\(FC\\)")) else ALEX$fc_date
pc  <- if (is.null(ALEX$pc_date)) find_col(nmA, c("Flowering date \\(PC\\)")) else ALEX$pc_date
auc <- if (is.null(ALEX$fc_auc))  find_col(nmA, c("^FC Flowering intensity \\(AUC\\)")) else ALEX$fc_auc
cat("Alexander columns used -> id:", ida, "| FC date:", fc, "| PC date:", pc, "| FC intensity:", auc, "\n")
A <- data.table(Selection = trimws(as.character(A[[ida]])), FC_date = as.numeric(A[[fc]]), PC_date = as.numeric(A[[pc]]), FC_AUC = as.numeric(A[[auc]]))
bcols <- grep("^BLUE (Exp|Year|all 4)", names(B), value = TRUE); bcols <- bcols[!grepl("no lug", bcols)]
fcols <- grep("budbreak.*GWAS|GWAS.*budbreak|10% budbreak|90% budbreak", names(Rw), value = TRUE, ignore.case = TRUE)
OURS <- merge(B[, c("Selection", bcols), with = FALSE], Rw[, c("Selection", fcols), with = FALSE], by = "Selection", all = TRUE)
OURS[, Selection := trimws(as.character(Selection))]
for (v in setdiff(names(OURS), "Selection")) set(OURS, j = v, value = suppressWarnings(as.numeric(OURS[[v]])))
D <- merge(OURS, A, by = "Selection")
cat(sprintf("%d selections matched between our master sheet and Alexander's table\n", nrow(D)))
res <- rbindlist(lapply(setdiff(names(OURS), "Selection"), function(v) rbindlist(lapply(c("FC_date", "PC_date", "FC_AUC"), function(a) { ok <- !is.na(D[[v]]) & !is.na(D[[a]])
  data.table(our_trait = v, alexander = a, n = sum(ok), pearson = if (sum(ok) > 3) round(cor(D[[v]][ok], D[[a]][ok]), 3) else NA_real_, spearman = if (sum(ok) > 3) round(cor(D[[v]][ok], D[[a]][ok], method = "spearman"), 3) else NA_real_) }))))
if (!nrow(res)) stop("No numeric traits found in the master sheet; names seen: ", paste(names(B), collapse = " | ")); print(res, nrows = 500)
cat("\nExpect: field budbreak vs FC/PC flowering date POSITIVE; low-chill BLUEs vs flowering date NEGATIVE (more budbreak = earlier flowering).\n")
