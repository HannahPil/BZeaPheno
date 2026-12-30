# ==============================================================================
# BROAD-SENSE HERITABILITY FROM THE CLEAN PLOT TABLE
# For each trait and season:
#   1. plot values are corrected for field position with the SpATS model of
#      build_line_blues.R (genotype fixed): corrected value = BLUE of the line + residual
#   2. lme4: corrected value ~ (1 | line) + (1 | rep), checks left out
#   3. H2 = Vg / (Vg + Ve), on a plot basis
#
# Inputs:  data/clean_phenotypes_plots.csv (scripts/build_clean_phenotypes.R)
#          data/D4_spats_manifest.csv, data/B5_spats_manifest.csv (Row and Range)
# Outputs: output/heritability_lme4.csv, output/heritability_B5_D4_panels.png
#
# Left out: EN and Prolif of 2023 (the two counts contradict each other), and
# predicted nitrogen (one plot per line, so Vg and Ve cannot be separated).
# StPi and StPu are 0/1 scores fitted with the same linear model.
# Run from the repo root.
# ==============================================================================

library(dplyr)
library(readr)
library(ggplot2)

TRAITS <- list(
  "2023" = c("DTS", "DTA", "PH", "EH", "NBR", "SPAD", "SPAD_20DAS", "BW", "BL", "SL", "StPi", "StPu"),
  "2025" = c("DTS", "DTA", "PH", "EH", "NBR", "SPAD", "EN", "Prolif", "LAE", "StPi", "StPu")
)
LABELS <- c(
  DTS = "Days to silking", DTA = "Days to anthesis", PH = "Plant height", EH = "Ear height",
  NBR = "Nodes with brace roots", SPAD = "SPAD leaf greenness", SPAD_20DAS = "SPAD leaf greenness 20 DAS",
  BW = "Blade width", BL = "Blade length", SL = "Sheath length", EN = "Nodes with ears",
  Prolif = "Ears per plant", LAE = "Leaves above the ear", StPi = "Stem pigmentation", StPu = "Stem pubescence"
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

fit_h2 <- function(yr, trait) {
  d <- plots |>
    filter(year == yr, !is.na(.data[[trait]])) |>
    transmute(line = factor(line), rep = factor(rep), y = as.numeric(.data[[trait]]), Row, Range,
              row_f = factor(Row), range_f = factor(Range)) |>
    as.data.frame()
  fit <- SpATS(
    response = "y", genotype = "line", genotype.as.random = FALSE,
    spatial = ~ PSANOVA(Row, Range), random = ~ row_f + range_f,
    data = d, control = list(monitoring = 0, maxit = 100)
  )
  p <- predict(fit, which = "line")
  d$y_corr <- p$predicted.values[match(d$line, p$line)] + as.numeric(fit$residuals)
  d <- filter(d, !line %in% c("B73", "Purple Check"))
  m <- lmer(y_corr ~ (1 | line) + (1 | rep), data = d, REML = TRUE)
  v <- as.data.frame(VarCorr(m))
  Vg <- v$vcov[v$grp == "line"]
  Ve <- v$vcov[v$grp == "Residual"]
  tibble(year = yr, trait = trait, H2 = round(Vg / (Vg + Ve), 3), Vg = Vg, Ve = Ve,
         n_plots = nrow(d), n_lines = n_distinct(d$line), n_reps = n_distinct(d$rep),
         singular = isSingular(m))
}

jobs <- bind_rows(lapply(names(TRAITS), \(yr) tibble(trait = TRAITS[[yr]], yr = as.integer(yr))))
cl <- parallel::makeCluster(min(4, parallel::detectCores() - 1))
invisible(parallel::clusterEvalQ(cl, { library(dplyr); library(SpATS); library(lme4) }))
parallel::clusterExport(cl, "plots")
h2 <- bind_rows(parallel::clusterMap(cl, fit_h2, jobs$yr, jobs$trait, .scheduling = "dynamic"))
parallel::stopCluster(cl)

dir.create("output", showWarnings = FALSE)
write_csv(mutate(h2, across(c(Vg, Ve), \(x) signif(x, 5))), "output/heritability_lme4.csv")
print(h2, n = Inf)


# ----------------------------------- figure -----------------------------------

p <- h2 |>
  mutate(label = reorder(LABELS[trait], H2, max), year = factor(year)) |>
  ggplot(aes(H2, label, color = year, shape = year)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("2023" = "#0072B2", "2025" = "#E69F00")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Broad-sense heritability of ZEAL field traits",
    subtitle = "Plot basis, Vg / (Vg + Ve); lme4 with line and replicate random,\non SpATS-corrected plot values; B73 and Purple Check excluded",
    x = expression(H^2), y = NULL, color = "Field trial", shape = "Field trial"
  ) +
  theme_bw(base_size = 17) +
  theme(plot.title.position = "plot")
print(p)
ggsave("output/heritability_B5_D4_panels.png", p, width = 10, height = 8, dpi = 200, bg = "white")
