# ==============================================================================
# CLEAN PLOT-LEVEL PHENOTYPES, 2023 AND 2025
# One row per plot for both Clayton trials, taken from the field books, with the
# corrections listed below. The raw files are never edited.
#
# Inputs:  data/CLY25-Fieldbook_B5_BZea_eval_2026-12-29.csv
#            (tab B5_BZea_eval of the Google Sheet CLY25-Fieldbook)
#          data/UPDATED_CLY23_D4_FieldBook.csv
#          data/B5_block2_predictedN.csv   (one row per scan)
#          data/B5_senesced_scan_plots.csv (copy of HypeSpec
#            output/outlier_group_plots.csv, the senesced plots)
# Outputs: data/clean_phenotypes_plots.csv
#          data/clean_phenotypes_corrections.csv (raw and corrected values)
#
# DTS and DTA for 2025 are counted from planting on 2025-04-03.
# Predicted_N is the plot mean of scans with M_Distance <= 4, non-senesced plots.
# StPi and StPu of 0 are real scores (stem not pigmented, not pubescent) and are kept,
# also in plots without other traits.
# GDD is left out: the 2025 values exist in two versions that disagree.
# Run from the repo root.
# ==============================================================================

library(dplyr)
library(readr)

PLANTED_2025 <- as.Date("2025-04-03")
M_MAX <- 4

# value = NA blanks the cell
corrections <- tribble(
  ~year, ~plot, ~trait, ~value, ~reason,
  2025,  2516,  "PH",   NA,     "10,000 in the field book; true value unknown",
  2025,  1312,  "EH",   81,     "281 in the field book, above PH (200); 81 in B5_spats_manifest.csv",
  2025,  1309,  "SPAD", 36.4,   "typed as '36.4.'",
  2025,  2367,  "SPAD", NA,     "no reading; leaf shredded",
  2025,  449,   "PH",   NA,     "297; the other plot of the line is 185",
  2025,  2080,  "PH",   NA,     "277; the other plot of the line is 192",
  2023,  3075,  "PH",   NA,     "294; the other plots of the line are 190 and 163"
)

# ear at 70% of plant height or more: one of the two was probably mistyped and it
# is not known which, so both are blanked (Hannah, 2026-12-29)
height_suspect <- tribble(
  ~year, ~plot,
  2023, 3616,  2023, 4715,  2023, 4747,  2023, 5972,  2023, 6248,  2023, 6655,
  2023, 6680,  2025, 513,   2025, 1712,  2025, 1966,  2025, 2141,  2025, 2151,
  2025, 2755
)
corrections <- bind_rows(
  corrections,
  cross_join(height_suspect, tibble(trait = c("PH", "EH"))) |>
    mutate(value = NA_real_, reason = "ear height at least 70% of plant height")
)

# plots whose field notes question their identity, left out (Hannah, 2026-12-29)
dropped <- tribble(
  ~year, ~plot, ~reason,
  2025,  754,   "B73 plot noted 'B73?'",
  2025,  1182,  "noted 'wrong purpley line'",
  2025,  2098,  "B73 plot noted 'hybrid'"
)

read_raw <- function(path) {
  read_csv(path, col_types = cols(.default = "c"), na = c("", "NA", "#N/A", "#VALUE!"))
}
num <- function(x) suppressWarnings(as.numeric(gsub(",", "", x)))


# ------------------------------------ 2025 ------------------------------------

raw25 <- read_raw("data/CLY25-Fieldbook_B5_BZea_eval_2026-12-29.csv")

p25 <- raw25 |>
  transmute(
    year = 2025, plot = as.integer(Plot),
    rep = if_else(grepl("Rep2", `Who/What`), 2L, 1L),
    line = Description, notes1, notes2,
    DTS = as.numeric(as.Date(DOS) - PLANTED_2025),
    DTA = as.numeric(as.Date(DOA) - PLANTED_2025),
    across(c(PH, EH, EN, Prolif, NBR, LAE, SPAD, StPi, StPu), num)
  )

senesced <- read_csv("data/B5_senesced_scan_plots.csv", show_col_types = FALSE)$PlotID
predn <- read_csv("data/B5_block2_predictedN.csv", show_col_types = FALSE) |>
  filter(M_Distance <= M_MAX, !Plot %in% senesced) |>
  group_by(plot = as.integer(Plot)) |>
  summarise(Predicted_N = mean(Predicted_N))
p25 <- left_join(p25, predn, by = "plot")


# ------------------------------------ 2023 ------------------------------------

raw23 <- read_raw("data/UPDATED_CLY23_D4_FieldBook.csv")

p23 <- raw23 |>
  filter(!is.na(genotype_id)) |>
  transmute(
    year = 2023, plot = as.integer(CLY23_D4), rep = as.integer(Rep),
    line = genotype_id, notes1, notes2,
    across(c(DTS, DTA, PH, EH, EN, Prolif, NBR), num),
    SPAD_20DAS = num(SPAD1), SPAD_36DAS = num(SPAD2),
    across(c(BW, BL, SL, StPi, StPu, ST, Kinki), num)
  )


# ------------------------------- combine and correct --------------------------

plots <- bind_rows(p23, p25) |>
  mutate(line = if_else(tolower(line) == "purple check", "Purple Check", line))

raw_value <- function(year, plot, trait) {
  if (year == 2025) raw25[[trait]][as.integer(raw25$Plot) == plot] else
    raw23[[trait]][as.integer(raw23$CLY23_D4) == plot]
}
corrections$raw <- mapply(raw_value, corrections$year, corrections$plot, corrections$trait)

for (i in seq_len(nrow(corrections))) {
  at <- which(plots$year == corrections$year[i] & plots$plot == corrections$plot[i])
  stopifnot(length(at) == 1)
  plots[[corrections$trait[i]]][at] <- corrections$value[i]
}

stopifnot(nrow(semi_join(plots, dropped, by = c("year", "plot"))) == nrow(dropped))
plots <- anti_join(plots, dropped, by = c("year", "plot"))

stopifnot(
  !anyDuplicated(plots[c("year", "plot")]),
  all(plots$line %in% c("B73", "Purple Check") |
        grepl("^Z[a-z]\\.\\d{4}_P\\d+_P\\d+_P\\d+\\.\\d+\\.\\d+\\.\\d+$", plots$line)),
  all(plots$PH < 350, na.rm = TRUE),
  all(plots$EH / plots$PH < 0.7, na.rm = TRUE)
)

write_csv(plots, "data/clean_phenotypes_plots.csv", na = "")
write_csv(bind_rows(corrections, mutate(dropped, trait = "whole plot dropped")),
          "data/clean_phenotypes_corrections.csv", na = "")

message(nrow(plots), " plots: ", sum(plots$year == 2023), " in 2023, ",
        sum(plots$year == 2025), " in 2025; ",
        n_distinct(plots$line), " genotypes including checks")
