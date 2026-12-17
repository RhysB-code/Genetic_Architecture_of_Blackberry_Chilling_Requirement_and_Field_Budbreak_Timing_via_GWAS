# =============================================================================
# Temperature + cumulative chill figure (Season 1 and Season 2), rebuilt from
# Chill_Map_BothYears_Supplemental.xlsx
#   A = Season 1 (2024-25), B = Season 2 (2025-26)
#   Dashed vertical lines = complement collections (W-codes), labelled with chill units.
#   Dotted vertical lines = low-chill forcing (GWAS) collections 1.1 / 1.2 / 2.1 / 2.2.
# Prints what it read to the console. Not run by the author (no R in the build
# environment) -- check the console tables before trusting the figure.
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(lubridate)
})

in_file <- "C:/Users/RhysB/OneDrive/Desktop/CH1 Complement vs Potted/Thesis Documents/Temperature&Chill_Data_ForR/Chill_Map_BothYears_Supplemental.xlsx"
out_dir <- "C:/Users/RhysB/OneDrive/Desktop/CH1 Complement vs Potted/Thesis Documents/Temperature&Chill_Data_ForR"
out_png <- file.path(out_dir, "Fig05_Composite_Temp_Chill_Collections.png")
out_pdf <- file.path(out_dir, "Fig05_Composite_Temp_Chill_Collections.pdf")
SHOW_GWAS_COLLECTIONS <- TRUE
DROP_Y2_W0 <- FALSE

raw <- read_excel(in_file, sheet = 1, col_names = FALSE, skip = 3, .name_repair = "minimal")
cat("Rows read:", nrow(raw), " cols:", ncol(raw), "\n")
num <- function(x) suppressWarnings(as.numeric(x))

# ---- hourly series ----------------------------------------------------------
# Season 1: A time, C deg C, E "what we used" (0-7 from 25 Nov), F Weinberger,
#           G Yazzetti & Clark, H Modified Richardson, I Warmund & Krumme
s1 <- tibble(t = as.POSIXct(raw[[1]], tz = "UTC"), tempC = num(raw[[3]]),
             used = num(raw[[5]]), wein = num(raw[[6]]), yaz = num(raw[[7]]),
             rich = num(raw[[8]]), warm = num(raw[[9]])) %>% filter(!is.na(t))
# Season 2: K time, M deg C, Q Modified Weinberger (0-7), R Yazzetti & Clark,
#           S Modified Richardson, T Warmund & Krumme
s2 <- tibble(t = as.POSIXct(raw[[11]], tz = "UTC"), tempC = num(raw[[13]]),
             wein = num(raw[[17]]), yaz = num(raw[[18]]),
             rich = num(raw[[19]]), warm = num(raw[[20]])) %>% filter(!is.na(t))
cat("Season 1 hours:", nrow(s1), format(range(s1$t)), "\n")
cat("Season 2 hours:", nrow(s2), format(range(s2$t)), "\n")

# ---- collection tables (cols X:Z = Season 1, AA:AC = Season 2) -----------------
# The W0 rows sit one row higher than the first hourly row (Excel row 3), so read this block from row 3.
tab <- read_excel(in_file, sheet = 1, range = cell_limits(c(3, 24), c(NA, 29)),
                  col_names = FALSE, .name_repair = "minimal")
raw_tab <- tab
grab <- function(lab, dt, val) tibble(code = as.character(raw_tab[[lab]]),
                                      date = as.Date(as.POSIXct(raw_tab[[dt]], tz = "UTC")),
                                      units = num(raw_tab[[val]])) %>%
  filter(!is.na(code), !is.na(date), !is.na(units))
col1 <- grab(1, 2, 3); col2 <- grab(4, 5, 6)
# Season 1 W3 is typed 2024-01-06 in the workbook; the season runs Nov 2024 - Mar 2025
fix_year <- function(d, season_start) ifelse(d < season_start, d + years(1), d) %>% as.Date(origin = "1970-01-01")
col1$date <- fix_year(col1$date, as.Date("2024-11-10"))
col2$date <- fix_year(col2$date, as.Date("2025-11-10"))

w1 <- col1 %>% filter(grepl("^W", code))
w2 <- col2 %>% filter(grepl("^W", code))
if (DROP_Y2_W0) {
  w2 <- w2 %>% filter(code != "W0") %>%
    mutate(code = paste0("W", as.integer(sub("W", "", code)) - 1))
}
g1 <- col1 %>% filter(grepl("^GWAS", code)); g2 <- col2 %>% filter(grepl("^GWAS", code))
# Forcing-experiment chill hours (override the workbook values; edit here if they change again)
GWAS_HOURS <- c("GWAS 1.1" = 154, "GWAS 1.2" = 226, "GWAS 2.1" = 264, "GWAS 2.2" = 416)
g1$units <- GWAS_HOURS[g1$code]; g2$units <- GWAS_HOURS[g2$code]
# Forcing-experiment collection dates (override the workbook; 16 Nov 2026: 1.1 = 6 Dec 2024, 1.2 = 18 Dec 2024, 2.1 = 11 Dec 2025, 2.2 = 5 Jan 2026)
GWAS_DATES <- as.Date(c("GWAS 1.1" = "2024-12-06", "GWAS 1.2" = "2024-12-18", "GWAS 2.1" = "2025-12-11", "GWAS 2.2" = "2026-01-05"))
g1$date_workbook <- g1$date; g2$date_workbook <- g2$date
g1$date <- as.Date(unname(GWAS_DATES[g1$code])); g2$date <- as.Date(unname(GWAS_DATES[g2$code]))
cat("\nGWAS collection dates used (workbook date shown for comparison):\n"); print(as.data.frame(bind_rows(g1, g2)))
cat("\nSeason 1 complement collections:\n"); print(as.data.frame(w1))
cat("\nSeason 2 complement collections :\n"); print(as.data.frame(w2))
cat("\nGWAS collections:\n"); print(as.data.frame(bind_rows(g1, g2)))

# ---- daily temperature ----------------------------------------------------
daily <- function(d) d %>% mutate(day = as.Date(t)) %>% group_by(day) %>%
  summarise(mean = mean(tempC, na.rm = TRUE), lo = min(tempC, na.rm = TRUE),
            hi = max(tempC, na.rm = TRUE), .groups = "drop")

# ---- colours / labels -------------------------------------------------------
SER <- c(temp = "Daily mean air temperature (left axis)",
         used = "0\u20137 \u00b0C from 25 Nov (as applied, Season 1)",
         wein = "Modified Weinberger (0\u20137 \u00b0C)",
         yaz  = "Yazzetti and Clark (\u22647.2 \u00b0C)",
         rich = "Modified Richardson",
         warm = "Warmund and Krumme")
COL <- c("black", "#CC79A7", "#0072B2", "#D55E00", "#009E73", "#E69F00"); names(COL) <- SER
LTY <- c("22", rep("solid", 5)); names(LTY) <- SER

panel <- function(h, wcol, gcol, title, tag, models) {
  d <- daily(h)
  long <- h %>% select(t, any_of(models)) %>% pivot_longer(-t, names_to = "m", values_to = "v") %>%
    mutate(Series = factor(SER[m], levels = SER), day = as.POSIXct(t))
  ymin <- floor(min(d$lo) / 5) * 5 - 0; ymax <- ceiling(max(d$hi) / 5) * 5 + 5
  rmin <- min(long$v, na.rm = TRUE); rmax <- max(long$v, na.rm = TRUE)
  b <- (ymax - ymin) / (rmax - rmin) * 0.92; a <- ymin - b * rmin + 0.02 * (ymax - ymin)
  long$y <- a + b * long$v
  d$x <- as.POSIXct(d$day) + 12 * 3600
  wl <- wcol %>% mutate(x = as.POSIXct(date, tz = "UTC"))
  gl <- gcol %>% mutate(x = as.POSIXct(date, tz = "UTC"))
  xr <- range(d$x)
  p <- ggplot() +
    annotate("rect", xmin = xr[1], xmax = xr[2], ymin = 0, ymax = 7.2, fill = "grey85", alpha = 0.6) +
    geom_ribbon(data = d, aes(x, ymin = lo, ymax = hi), fill = "grey70", alpha = 0.5) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_vline(data = wl, aes(xintercept = x), linetype = "dashed", linewidth = 0.4) +
    geom_text(data = wl, aes(x = x, y = ymax - 0.5, label = units), angle = 90, hjust = 1,
              vjust = -0.4, size = 3.2) +
    geom_line(data = long, aes(t, y, colour = Series, linetype = Series), linewidth = 0.9) +
    geom_line(data = d %>% transmute(t = x, y = mean, Series = factor(SER["temp"], levels = SER)),
              aes(t, y, colour = Series, linetype = Series), linewidth = 0.6) +
    scale_colour_manual(values = COL, breaks = SER, drop = FALSE, name = NULL) +
    scale_linetype_manual(values = LTY, breaks = SER, drop = FALSE, name = NULL) +
    scale_x_datetime(breaks = wl$x, date_labels = "%d %b", expand = expansion(mult = 0.01)) +
    scale_y_continuous(name = "Air temperature (\u00b0C)", limits = c(ymin, ymax),
                       sec.axis = sec_axis(~ (. - a) / b, name = "Cumulative chill units")) +
    labs(title = title, tag = tag, x = NULL) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 13), plot.tag = element_text(face = "bold", size = 18),
          legend.position = "bottom", axis.text.x = element_text(size = 11))
  if (SHOW_GWAS_COLLECTIONS && nrow(gl)) {
    p <- p + geom_vline(data = gl, aes(xintercept = x), linetype = "dotted", colour = "firebrick", linewidth = 0.6) +
      geom_label(data = gl, aes(x = x, y = ymin + 1.2, label = paste0(sub("GWAS ", "", code), ": ", units, " h")),
                 size = 2.9, colour = "firebrick", fill = "white", linewidth = 0, label.padding = unit(0.1, "lines"))
  }
  p
}

pA <- panel(s1, w1, g1, "Season 1 (2024\u201325)", "A", c("used", "wein", "yaz", "rich", "warm"))
pB <- panel(s2, w2, g2, "Season 2 (2025\u201326)", "B", c("wein", "yaz", "rich", "warm"))
fig <- (pA / pB) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
ggsave(out_png, fig, width = 11, height = 11, dpi = 300, bg = "white")
ggsave(out_pdf, fig, width = 11, height = 11, bg = "white")
cat("\nSaved:", out_png, "\n")
