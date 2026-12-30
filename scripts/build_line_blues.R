# ==============================================================================
# ONE VALUE PER LINE FOR THE MEASURED TRAITS, FROM THE CLEAN PLOT TABLE
# For each trait and season, one SpATS model over the whole field with genotype
# fixed gives a BLUE per line, corrected for position. For traits measured in
# both seasons, the two BLUEs are averaged after removing the season difference.
#
# Counts (EN, Prolif, NBR, LAE, Kinki) and yes/no scores (StPi, StPu, ST) are left
# out: a fitted 1.7 nodes is not a value a plant can have. Use their plot records.
#
# Inputs:  data/clean_phenotypes_plots.csv (scripts/build_clean_phenotypes.R)
#          data/D4_spats_manifest.csv, data/B5_spats_manifest.csv (Row and Range)
# Output:  data/clean_phenotypes_line_blues.csv: line, <trait>_2023, <trait>_2025,
#          and <trait>_both for the traits measured in both seasons
#
# No outlier filter: the upper fence of zeal_spats_blues.R (ZeaL_QTL) removes the
# lines that flower latest in all of their plots.
# Run from the repo root.
# ==============================================================================

library(dplyr)
library(readr)
library(SpATS)

TRAITS <- list(
  "2023" = c("DTS", "DTA", "PH", "EH", "SPAD_20DAS", "SPAD_36DAS", "BW", "BL", "SL"),
  "2025" = c("DTS", "DTA", "PH", "EH", "SPAD", "Predicted_N")
)

position <- bind_rows(
  read_csv("data/D4_spats_manifest.csv", col_select = c(Plot_id, Row, Range), show_col_types = FALSE) |>
    transmute(year = 2023, plot = Plot_id, Row, Range),
  read_csv("data/B5_spats_manifest.csv", col_select = c(Plot_id, Row, Range), show_col_types = FALSE) |>
    transmute(year = 2025, plot = Plot_id, Row, Range)
)
plots <- read_csv("data/clean_phenotypes_plots.csv", show_col_types = FALSE, guess_max = Inf) |>
  left_join(position, by = c("year", "plot"))
stopifnot(!anyNA(plots$Row), !anyNA(plots$Range))


# ------------------------------- fit one trait --------------------------------

fit_blues <- function(yr, trait) {
  d <- plots |>
    filter(year == yr, !is.na(.data[[trait]])) |>
    transmute(line = factor(line), y = .data[[trait]], Row, Range,
              row_f = factor(Row), range_f = factor(Range)) |>
    as.data.frame()
  fit <- SpATS(
    response = "y", genotype = "line", genotype.as.random = FALSE,
    spatial = ~ PSANOVA(Row, Range), random = ~ row_f + range_f,
    data = d, control = list(monitoring = 0, maxit = 100)
  )
  p <- predict(fit, which = "line")
  # one line falls just below 0 for SPAD 36 DAS; none of these traits can be negative
  tibble(line = as.character(p$line), blue = pmax(p$predicted.values, 0)) |>
    rename("{trait}_{yr}" := blue)
}

jobs <- bind_rows(lapply(names(TRAITS), \(yr) tibble(trait = TRAITS[[yr]], yr = as.integer(yr))))
cl <- parallel::makeCluster(min(4, parallel::detectCores() - 1))
invisible(parallel::clusterEvalQ(cl, { library(dplyr); library(SpATS) }))
parallel::clusterExport(cl, "plots")
fits <- parallel::clusterMap(cl, fit_blues, jobs$yr, jobs$trait, .scheduling = "dynamic")
parallel::stopCluster(cl)
for (f in fits) message(names(f)[2], ": ", nrow(f), " genotypes")
blues <- Reduce(function(a, b) full_join(a, b, by = "line"), fits) |> arrange(line)


# ------------------------------ combine seasons -------------------------------
# A line grown in one season is moved by half the mean difference between seasons,
# taken from the lines grown in both.

for (t in intersect(TRAITS[["2023"]], TRAITS[["2025"]])) {
  a <- blues[[paste0(t, "_2023")]]
  b <- blues[[paste0(t, "_2025")]]
  gap <- mean(a - b, na.rm = TRUE)
  blues[[paste0(t, "_both")]] <- coalesce((a + b) / 2, a - gap / 2, b + gap / 2)
  message(t, ": 2023 minus 2025 = ", round(gap, 2), " (", sum(!is.na(a - b)), " in both seasons)")
}

write_csv(mutate(blues, across(-line, \(x) round(x, 3))), "data/clean_phenotypes_line_blues.csv", na = "")
message(nrow(blues), " genotypes including checks")
