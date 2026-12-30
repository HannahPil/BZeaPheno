# BZeaPheno
For plotting and analyzing phenotype data taken on the BZea population. Phenotypes were taken at Central Crops Research Station in Clayton, NC in years 2023 and 2025.

## Project structure

```
data/                 # field books, manifests, and tables made by the scripts (gitignored)
output/               # plots and result tables (gitignored)
scripts/              # current scripts
scripts/exploratory/  # early distribution plots, kept for reference
```

Run every script from the repo root.

## Trait descriptions

Written during the 2025 season. EN and Prolif do not follow these definitions together in 2023: Prolif is lower than EN in 1,263 of the 1,379 plots with both, and never in 2025. Do not use EN or Prolif of 2023.

DOS:	Date of silking; on which 50% of plants had visible silks.

DOA:	Date of anthesis; on which 50% of plants began shedding pollen on both central and lateral tassel spikes.

PH:	Plant height; measured from base of plant to tip of highest tassel.

EH:	Ear height; measured from base of plant to primary ear bearing node.

EN:	Ear number; number of nodes with ears per plant.

Prolif:	Prolificacy; total number of ears per plant.

NBR:	Number of nodes with brace roots per plant.

SPAD:	Leaf greenness index taken by SPAD meter on one leaf above primary ear bearing node. Called SPAD2 in the 2023 field book.

LAE:	Number of leaves above primary ear.

StPi:	Stem pigmentation; 1 = pigmented, 0 = not pigmented. A 0 is a score, not a missing value.

StPu:	Stem pubescence; 1 = pubescent, 0 = not pubescent. A 0 is a score, not a missing value.

## Data flow

1. Field books (2023 and 2025) and predicted N scans → `build_clean_phenotypes.R` → `data/clean_phenotypes_plots.csv`, one row per plot, with every correction in `data/clean_phenotypes_corrections.csv`. Plant and ear heights are filtered by two fixed rules, described in the script; no other trait is filtered.
2. Clean plot table → `build_line_blues.R` → `data/clean_phenotypes_line_blues.csv`, one value per line.
3. Clean plot table → `broad_sense_heritability.R` → `output/heritability_lme4.csv`.
4. Both tables go to the ZEAL Introgression Explorer (`sawers-rellan-labs/ZEAL_Introgression_Finder`, `prep/extdata/`).

The inv4m and exploratory scripts use older tables, `data/corr_B5.csv` (2025) and `data/corr_D4.csv` (2023), which hold one spatially corrected value per plot. `SpATS_analyze.R` makes the corrected values from the SpATS manifests, but the two `corr_` tables were put together by hand (pedigree, notes, and inv4m columns added), so no script remakes them. Known differences from the clean table:

- DTS and DTA for 2025 are 1 day low in every plot, so comparisons between lines are not affected.
- They do not have the corrections of the clean table.
- In `corr_B5.csv`, the values of plot 2898 from GDDTA onward were one column to the left. Corrected 2026-12-29; the earlier file is `data/corr_B5_before_plot2898_fix.csv`.

## Scripts

Clean tables

| Script | Description |
|--------|-------------|
| `build_clean_phenotypes.R` | Clean plot-level table of the 2023 and 2025 trials from the field books, with a log of corrections |
| `build_line_blues.R` | One BLUE per line for the measured traits, per season and for both seasons, from the clean plot table |

Spatial correction and heritability

| Script | Description |
|--------|-------------|
| `SpATS_analyze.R` | Spatially corrected value per plot for each trait, and spatial plots |
| `broad_sense_heritability.R` | Broad-sense heritability on a plot basis from lme4 variance components, Vg / (Vg + Ve), from the clean plot table; the method to report |

Inv4m and flowering time (2025)

| Script | Description |
|--------|-------------|
| `inv4m_flowering_lmm.R` | Mixed models with pedigree random effects, and within-family permutation tests |
| `inv4m_flowering_emmeans.R` | Marginal means and the inv4m contrast |
| `inv4m_flowering_effect_size.R` | Effect sizes against sister lines without the inversion (dabestr) |

Plant height

| Script | Description |
|--------|-------------|
| `height_sister_jitter.R` | Height of introgression carriers and their sister lines at a focus gene, and height against expression |
| `drone_vs_fieldbook_height.R` | Drone height (8/24/2023) against height measured by hand |

Nitrogen experiment

| Script | Description |
|--------|-------------|
| `octexp_analysis.R` | Nitrogen experiment on lines derived from *Zea diploperennis* |
| `N_actual_v_predicted.R` | Actual against predicted leaf N, 2025 calibration curve |

Exploratory plots (`scripts/exploratory/`), all from the `corr_` tables or earlier files

| Script | Description |
|--------|-------------|
| `histograms.R` | Histograms of the corrected traits |
| `ridges.R`, `violin.R`, `beeswarms.R` | Trait distributions by taxon, 2023 and 2025 |
| `SPAD_density.R` | SPAD distributions |
| `jitter.R` | SPAD and predicted N by taxon, with a test of the upper tail |
| `N_jitter.R`, `beeswarm_N.R` | Predicted N by taxon |
| `correlation_curves.R` | Correlation of each trait between 2023 and 2025 |
