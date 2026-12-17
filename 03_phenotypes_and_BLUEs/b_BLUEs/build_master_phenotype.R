# ============================================================
# MASTER PHENOTYPE SPREADSHEET: Y1 + Y2 combined
# One row per genotype, with year-specific values retained
# separately AND combined-year summary columns, PF status
# included. Cultivar aliases applied BEFORE aggregation to
# avoid the duplicate-name bug found earlier.
# ============================================================

library(data.table)
library(dplyr)
library(stringr)
library(tidyr)

y1_pheno_file <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Y1_Data_GWAS/Y1_GWAS_Budbreak_Data_Sorted_ForR.csv"
y2_pheno_file <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Y2_Data_GWAS/Y2_GWAS_Budbreak_Data_Sorted_ForR.csv"
out_file      <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Master_Phenotype_Y1_Y2_Combined.csv"

# ============================================================
# COLLECTION DATES -- placeholders using the OBSERVATION dates
# embedded in your column headers. If you have a true separate
# cutting-collection date (before forcing began), replace these
# two values with the real dates.
# ============================================================
Y1_collection_date <- as.Date("2024-12-27")  # <-- placeholder: T1 observation date
Y2_collection_date <- as.Date("2026-01-01")  # <-- placeholder: T1 observation date
Y1_T1_obs_date <- as.Date("2024-12-27"); Y1_T2_obs_date <- as.Date("2025-01-08")
Y2_T1_obs_date <- as.Date("2026-01-01"); Y2_T2_obs_date <- as.Date("2026-01-30")

# ---- Corrected name-cleaning helpers (perl = TRUE fixes the earlier \\d bug) ----
get_name_y1 <- function(x) {
  x <- str_trim(x)
  x <- sub("_\\d+$", "", x, perl = TRUE)
  x <- sub("_\\d+_\\d+_[A-Da-d]$", "", x, perl = TRUE)
  x <- sub("_\\d+_[A-Da-d]$", "", x, perl = TRUE)
  x <- sub("_[A-Da-d]$", "", x, perl = TRUE)
  x <- sub("PF$", "", x, perl = TRUE)
  x
}
get_name_y2 <- function(x) {
  x <- str_trim(x)
  x <- sub("^(ANG|NOV|WSH|BEN|BSH)_+", "", x, perl = TRUE)
  x <- sub("\\s*\\([^)]*\\)", "", x, perl = TRUE)
  x <- sub("\\s*_+L\\d+[A-Da-d]_+P[\\d.]+$", "", x, perl = TRUE)
  x <- str_trim(x)
  x <- sub("[_ ]+$", "", x, perl = TRUE)
  x
}
.read_csv <- function(path) {
  # NOTE: no na.strings here -- reading raw so we can detect
  # "dead/missing" markers BEFORE they become NA
  fread(file = path, data.table = FALSE)
}
.clamp <- function(v, maxv) {
  v <- suppressWarnings(as.numeric(v)); maxv <- suppressWarnings(as.numeric(maxv))
  pmin(pmax(v, 0, na.rm = FALSE), maxv, na.rm = FALSE)
}
# ---- Detect dead/missing rep markers in the raw TotalBuds text,
#      before numeric conversion wipes them out ----
is_dead_marker <- function(x) {
  x_clean <- tolower(str_trim(as.character(x)))
  x_clean %in% c("", "na", "n/a", "no cuttings", "dead", "missing")
}

# ---- Cultivar aliases -- sourced from the single master file so
#      every script uses the same, complete, authoritative table ----
source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/cultivar_aliases_master.R")

# ============================================================
# YEAR 1
# ============================================================
y1_raw <- .read_csv(y1_pheno_file)
names(y1_raw) <- make.unique(trimws(names(y1_raw)))

y1_t1 <- y1_raw %>%
  dplyr::select(Lug = 1, TotalBuds_raw = 3, Cnt = 4) %>%
  dplyr::filter(!is.na(Lug), Lug != "") %>%
  dplyr::mutate(NAME = get_name_y1(Lug),
                Dead_T1 = is_dead_marker(TotalBuds_raw),
                TotalBuds = suppressWarnings(as.numeric(TotalBuds_raw)),
                Cnt = .clamp(Cnt, TotalBuds)) %>%
  dplyr::select(NAME, TotalBuds_T1 = TotalBuds, Cnt_T1 = Cnt, Dead_T1)

y1_t2 <- y1_raw %>%
  dplyr::select(Lug = 6, TotalBuds_raw = 8, Cnt = 9) %>%
  dplyr::filter(!is.na(Lug), Lug != "") %>%
  dplyr::mutate(NAME = get_name_y1(Lug),
                Dead_T2 = is_dead_marker(TotalBuds_raw),
                TotalBuds = suppressWarnings(as.numeric(TotalBuds_raw)),
                Cnt = .clamp(Cnt, TotalBuds)) %>%
  dplyr::select(NAME, TotalBuds_T2 = TotalBuds, Cnt_T2 = Cnt, Dead_T2)

y1_long <- dplyr::full_join(y1_t1, y1_t2, by = "NAME") %>%
  dplyr::mutate(NAME = dplyr::recode(NAME, !!!cultivar_aliases),
                BIN_T1 = as.integer(Cnt_T1 > 0), BIN_T2 = as.integer(Cnt_T2 > 0),
                Dead_T1 = tidyr::replace_na(Dead_T1, FALSE),
                Dead_T2 = tidyr::replace_na(Dead_T2, FALSE))

# ============================================================
# YEAR 2
# ============================================================
y2_raw <- .read_csv(y2_pheno_file)
names(y2_raw) <- make.unique(trimws(names(y2_raw)))

y2_t1 <- y2_raw %>%
  dplyr::select(Tag = 1, TotalBuds_raw = 2, Cnt = 4) %>%
  dplyr::filter(!is.na(Tag), Tag != "") %>%
  dplyr::mutate(NAME = get_name_y2(Tag),
                Dead_T1 = is_dead_marker(TotalBuds_raw),
                TotalBuds = suppressWarnings(as.numeric(TotalBuds_raw)),
                Cnt = .clamp(Cnt, TotalBuds)) %>%
  dplyr::select(NAME, TotalBuds_T1 = TotalBuds, Cnt_T1 = Cnt, Dead_T1)

y2_t2 <- y2_raw %>%
  dplyr::select(Tag = 6, TotalBuds_raw = 7, Cnt = 9) %>%
  dplyr::filter(!is.na(Tag), Tag != "") %>%
  dplyr::mutate(NAME = get_name_y2(Tag),
                Dead_T2 = is_dead_marker(TotalBuds_raw),
                TotalBuds = suppressWarnings(as.numeric(TotalBuds_raw)),
                Cnt = .clamp(Cnt, TotalBuds)) %>%
  dplyr::select(NAME, TotalBuds_T2 = TotalBuds, Cnt_T2 = Cnt, Dead_T2)

y2_long <- dplyr::full_join(y2_t1, y2_t2, by = "NAME") %>%
  dplyr::mutate(NAME = dplyr::recode(NAME, !!!cultivar_aliases),
                BIN_T1 = as.integer(Cnt_T1 > 0), BIN_T2 = as.integer(Cnt_T2 > 0),
                Dead_T1 = tidyr::replace_na(Dead_T1, FALSE),
                Dead_T2 = tidyr::replace_na(Dead_T2, FALSE))

cat("[Y1] Raw rows:", nrow(y1_long), "| unique genotypes:", n_distinct(y1_long$NAME), "\n")
cat("[Y2] Raw rows:", nrow(y2_long), "| unique genotypes:", n_distinct(y2_long$NAME), "\n\n")

# ============================================================
# PER-YEAR SUMMARIES (averaged across reps within each year)
# ============================================================
y1_summary <- y1_long %>%
  dplyr::group_by(NAME) %>%
  dplyr::summarise(
    Y1_PERCENT_T1 = 100 * mean(Cnt_T1, na.rm = TRUE) / mean(TotalBuds_T1, na.rm = TRUE),
    Y1_PERCENT_T2 = 100 * mean(Cnt_T2, na.rm = TRUE) / mean(TotalBuds_T2, na.rm = TRUE),
    Y1_REP_PROP_T1 = mean(BIN_T1, na.rm = TRUE),
    Y1_REP_PROP_T2 = mean(BIN_T2, na.rm = TRUE),
    Y1_N_Reps = sum(!is.na(TotalBuds_T1) | !is.na(TotalBuds_T2)),
    Y1_N_Dead_T1 = sum(Dead_T1, na.rm = TRUE),
    Y1_N_Dead_T2 = sum(Dead_T2, na.rm = TRUE),
    Y1_AnyDead_T1 = ifelse(any(Dead_T1, na.rm = TRUE), "X", ""),
    Y1_AnyDead_T2 = ifelse(any(Dead_T2, na.rm = TRUE), "X", ""),
    .groups = "drop")

y2_summary <- y2_long %>%
  dplyr::group_by(NAME) %>%
  dplyr::summarise(
    Y2_PERCENT_T1 = 100 * mean(Cnt_T1, na.rm = TRUE) / mean(TotalBuds_T1, na.rm = TRUE),
    Y2_PERCENT_T2 = 100 * mean(Cnt_T2, na.rm = TRUE) / mean(TotalBuds_T2, na.rm = TRUE),
    Y2_REP_PROP_T1 = mean(BIN_T1, na.rm = TRUE),
    Y2_REP_PROP_T2 = mean(BIN_T2, na.rm = TRUE),
    Y2_N_Reps = sum(!is.na(TotalBuds_T1) | !is.na(TotalBuds_T2)),
    Y2_N_Dead_T1 = sum(Dead_T1, na.rm = TRUE),
    Y2_N_Dead_T2 = sum(Dead_T2, na.rm = TRUE),
    Y2_AnyDead_T1 = ifelse(any(Dead_T1, na.rm = TRUE), "X", ""),
    Y2_AnyDead_T2 = ifelse(any(Dead_T2, na.rm = TRUE), "X", ""),
    .groups = "drop")

# ============================================================
# COMBINED-YEAR SUMMARY (all reps from both years pooled)
# ============================================================
combined_long <- dplyr::bind_rows(
  y1_long %>% dplyr::mutate(Year = "Y1") %>% dplyr::select(NAME, BIN_T1, BIN_T2, Year),
  y2_long %>% dplyr::mutate(Year = "Y2") %>% dplyr::select(NAME, BIN_T1, BIN_T2, Year)
)

combined_summary <- combined_long %>%
  dplyr::group_by(NAME) %>%
  dplyr::summarise(
    Combined_REP_PROP_T1 = mean(BIN_T1, na.rm = TRUE),
    Combined_REP_PROP_T2 = mean(BIN_T2, na.rm = TRUE),
    Combined_N_Reps = dplyr::n(),
    Years_Observed = paste(sort(unique(Year)), collapse = "+"),
    .groups = "drop")

# ============================================================
# PF STATUS
# ============================================================
all_names <- unique(combined_summary$NAME)
PF_tbl <- tibble::tibble(NAME = all_names) %>%
  dplyr::mutate(PF = dplyr::case_when(
    startsWith(NAME, "APF") ~ 1L,
    startsWith(NAME, "A-")  ~ 0L,
    NAME == "NC430"         ~ 0L,
    NAME %in% c("PrimeArkFreedom","PrimeArkHorizon","Superlicious",
                "APF-153T","APF-268") ~ 1L,
    NAME %in% c("Osage","Ouachita","Natchez","Apache","Ponca","Caddo",
                "Navaho","Lochness","Immaculate","Von","Tupy","Stella",
                "Thunderhead","Celestial","Twilight","A-2362T","A-1905T",
                "A-2241T","A-1798T","A-2538T","A-2428T","A-1172T",
                "A-2312","A-2718T") ~ 0L,
    TRUE ~ NA_integer_))

# ============================================================
# BUILD MASTER TABLE
# ============================================================
master <- combined_summary %>%
  dplyr::left_join(y1_summary, by = "NAME") %>%
  dplyr::left_join(y2_summary, by = "NAME") %>%
  dplyr::left_join(PF_tbl, by = "NAME") %>%
  dplyr::mutate(
    Y1_Collection_Date = Y1_collection_date,
    Y1_Days_Since_Collection_T1 = as.integer(Y1_T1_obs_date - Y1_collection_date),
    Y1_Days_Since_Collection_T2 = as.integer(Y1_T2_obs_date - Y1_collection_date),
    Y2_Collection_Date = Y2_collection_date,
    Y2_Days_Since_Collection_T1 = as.integer(Y2_T1_obs_date - Y2_collection_date),
    Y2_Days_Since_Collection_T2 = as.integer(Y2_T2_obs_date - Y2_collection_date)
  ) %>%
  dplyr::select(
    NAME, PF, Years_Observed,
    Y1_Collection_Date, Y1_Days_Since_Collection_T1, Y1_Days_Since_Collection_T2,
    Y1_PERCENT_T1, Y1_PERCENT_T2, Y1_REP_PROP_T1, Y1_REP_PROP_T2, Y1_N_Reps,
    Y1_N_Dead_T1, Y1_N_Dead_T2, Y1_AnyDead_T1, Y1_AnyDead_T2,
    Y2_Collection_Date, Y2_Days_Since_Collection_T1, Y2_Days_Since_Collection_T2,
    Y2_PERCENT_T1, Y2_PERCENT_T2, Y2_REP_PROP_T1, Y2_REP_PROP_T2, Y2_N_Reps,
    Y2_N_Dead_T1, Y2_N_Dead_T2, Y2_AnyDead_T1, Y2_AnyDead_T2,
    Combined_REP_PROP_T1, Combined_REP_PROP_T2, Combined_N_Reps
  ) %>%
  dplyr::arrange(NAME)

# ---- GWASpoly safety check: confirm exactly one row per genotype.
#      A duplicate NAME here would confuse read.GWASpoly, since it
#      expects one phenotype value per genotype-file column. ----
dupe_check <- master$NAME[duplicated(master$NAME)]
if (length(dupe_check) > 0) {
  stop("DUPLICATE GENOTYPE NAMES FOUND -- this WOULD confuse GWASpoly: ",
       paste(unique(dupe_check), collapse = ", "))
} else {
  cat("[GWASpoly-SAFE] Confirmed: every genotype appears exactly once. ",
      "Same-genotype-in-both-years is already merged into one row via the\n",
      "Combined_* columns -- safe to feed directly into read.GWASpoly().\n\n")
}

cat("========================================\n")
cat("MASTER PHENOTYPE TABLE SUMMARY\n")
cat("========================================\n")
cat("Total unique genotypes:", nrow(master), "\n")
cat("In Y1 only:", sum(master$Years_Observed == "Y1"), "\n")
cat("In Y2 only:", sum(master$Years_Observed == "Y2"), "\n")
cat("In both years:", sum(master$Years_Observed == "Y1+Y2"), "\n")
cat("PF=1:", sum(master$PF == 1, na.rm = TRUE), "| PF=0:", sum(master$PF == 0, na.rm = TRUE),
    "| PF=NA:", sum(is.na(master$PF)), "\n\n")

fwrite(master, out_file, row.names = FALSE)
cat("[SAVED]", out_file, "\n")
