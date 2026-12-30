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
# SPAD is SPAD2 of the 2023 field book and SPAD of 2025, the same measurement;
# SPAD_20DAS is SPAD1 of 2023.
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
  2025,  2367,  "SPAD", NA,     "no reading; leaf shredded"
)

# Rules for plant height (PH) and ear height (EH), applied to each season on its own.
# A robust SD is the median absolute deviation x 1.4826 (R's mad()).
#   1. EH/PH more than Z_MAX robust SDs from the season median: PH and EH both blanked,
#      because the ratio does not show which of the two is wrong.
#   2. After rule 1, a height whose difference from the mean of the line's other plots
#      is more than Z_MAX robust SDs from the median difference: that height is blanked.
#      Only the most deviant plot of a line is tested; of two plots, the one farther
#      from the season median. Checks are not tested.
# Other traits are not filtered. In particular, no flowering date is removed: lines that
# flower very late in all of their plots are real.
Z_MAX <- 5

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

# nine plots have no genotype_id in the field book; their line names and seed origins are in
# D4_spats_manifest.csv and corr_D4.csv, and the same lines were grown in 2025.
# Plots 3478, 5077, and 6392 (Mesa-JACV-T-018_P2_P1_P5_P1.2.1.1) have no name anywhere and stay out.
named <- tribble(
  ~old_genotype,                          ~name,
  "Bals-RMM-11_P2_P1_P3_P1.2.1.1",        "Zv.0410_P2_P1_P1.2.1.1",
  "Zlux-G1_P1_P1_P2_P3.3.1.1",            "Zl.0010_P1_P2_P3.3.1.1",
  "Mesa-JSG-427_P2_P1_P3_P2.2.1.1",       "Zx.0470_P2_P3_P2.2.1.1"
)

p23 <- raw23 |>
  left_join(named, by = "old_genotype") |>
  mutate(genotype_id = coalesce(genotype_id, name)) |>
  filter(!is.na(genotype_id)) |>
  transmute(
    year = 2023, plot = as.integer(CLY23_D4), rep = as.integer(Rep),
    line = genotype_id, notes1, notes2,
    across(c(DTS, DTA, PH, EH, EN, Prolif, NBR), num),
    SPAD_20DAS = num(SPAD1), SPAD = num(SPAD2),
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


# -------------------------------- height rules --------------------------------

robust_z <- function(x) (x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE)
blank <- function(d, flagged) {
  for (i in seq_len(nrow(flagged)))
    d[[flagged$trait[i]]][d$year == flagged$year[i] & d$plot == flagged$plot[i]] <- NA
  d
}

ratio <- plots |>
  mutate(z = robust_z(EH / PH), .by = year) |>
  filter(abs(z) > Z_MAX) |>
  tidyr::pivot_longer(c(PH, EH), names_to = "trait", values_to = "raw") |>
  transmute(year, plot, trait, raw, z, reason = "rule 1: EH/PH ratio")

replicates <- blank(plots, ratio) |>
  filter(!line %in% c("B73", "Purple Check")) |>
  select(year, plot, line, PH, EH) |>
  tidyr::pivot_longer(c(PH, EH), names_to = "trait", values_to = "raw", values_drop_na = TRUE) |>
  mutate(from_season = abs(raw - median(raw)), .by = c(year, trait)) |>
  mutate(n = n(), diff = raw - (sum(raw) - raw) / (n - 1), .by = c(year, trait, line)) |>
  filter(n > 1) |>
  mutate(z = robust_z(diff), .by = c(year, trait)) |>
  arrange(desc(round(abs(diff), 6)), desc(from_season)) |>
  slice_head(n = 1, by = c(year, trait, line)) |>
  filter(abs(z) > Z_MAX) |>
  transmute(year, plot, trait, raw, z, reason = "rule 2: differs from the line's other plots")

flagged <- bind_rows(ratio, replicates) |> arrange(reason, year, plot)
plots <- blank(plots, flagged)
message("height rules: ", nrow(flagged), " values in ", nrow(distinct(flagged, year, plot)),
        " plots blanked")

stopifnot(
  !anyDuplicated(plots[c("year", "plot")]),
  all(plots$line %in% c("B73", "Purple Check") |
        grepl("^Z[a-z]\\.\\d{4}_P\\d+_P\\d+_P\\d+\\.\\d+\\.\\d+\\.\\d+$", plots$line)),
  all(plots$PH < 350, na.rm = TRUE),
  all(plots$EH < plots$PH, na.rm = TRUE)
)

write_csv(plots, "data/clean_phenotypes_plots.csv", na = "")
write_csv(bind_rows(corrections,
                    mutate(flagged, raw = as.character(raw), z = round(z, 1)),
                    mutate(dropped, trait = "whole plot dropped")),
          "data/clean_phenotypes_corrections.csv", na = "")

message(nrow(plots), " plots: ", sum(plots$year == 2023), " in 2023, ",
        sum(plots$year == 2025), " in 2025; ",
        n_distinct(plots$line), " genotypes including checks")
