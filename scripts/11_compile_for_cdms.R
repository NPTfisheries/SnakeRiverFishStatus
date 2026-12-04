# COMPILE SNAKERIVERFISHSTATUS RESULTS FOR PUSH TO CDMS
#
# Author(s): Mike Ackerman
# Purpose: Compile various SnakeRiverFishStatus outputs in a format to upload to CDMS
#   and eventually to data dashboards
#
# Created Date: October 30, 2026
#   Last Modified: October 30, 2026
#
# Notes:

# clear environment
rm(list = ls())

# load necessary libraries
library(here)
library(tidyverse)
library(readxl)

# ------------------------
# IDENTIFY SYNTHESIS FILES
synth_files = list.files(
  path       = here("output", "syntheses"),
  pattern    = "^LGR_(Chinook|Coho|Steelhead)_all_summaries_.*\\.xlsx$",
  full.names = TRUE
)

# expect only one file per species in path
synth_species = str_match(basename(synth_files), "^LGR_(Chinook|Coho|Steelhead)_")[, 2]
if (length(synth_files) != 3L || anyDuplicated(synth_species) > 0L || !setequal(synth_species, c("Chinook", "Coho", "Steelhead"))) {
  stop("Expected exactly one Chinook, one Coho, and one Steelhead summaries file in directory.")
}

# --------------------------------------
# DEFINE POPULATION ESCAPEMENT VARIABLES

# define escapement category for each sheet name
sheet_categories = c(
  Pop_Tot_Esc  = "Total",
  Pop_Sex_Esc  = "Sex",
  Pop_Age_Esc  = "Age",
  Pop_Size_Esc = "Size"
)

# columns containing escapement estimates
estimate_cols = c(
  "median", "lower95ci", "upper95ci",
  "median_exp", "lower95ci_exp", "upper95ci_exp"
)

# columns to output for upload to CDMS
output_cols = c(
  "species", "spawn_yr", "mpg", "popid", "pop_sites",
  "category", "param",
  "median", "lower95ci", "upper95ci", "p_qrf",
  "median_exp", "lower95ci_exp", "upper95ci_exp", "notes"
)

# -----------------
# SOURCE FUNCTIONS
source(here("R", "readSynthFile.R"))
source(here("R", "readSynthLgrSheet.R"))
source(here("R", "readSynthEscSheet.R"))

# -------------------------------
# POPULATION ESCAPEMENT ESTIMATES

# combine population-level escapement estimates
pop_esc_df = map_dfr(
  synth_files,
  ~ readSynthFile(.x, type = "pop")
) |>
  # do some rounding and add run designation
  mutate(
    across(all_of(estimate_cols), ~ round(.x, digits = 0)),
    p_qrf = round(p_qrf, digits = 3),
    run = case_when(
      species == "Chinook"   ~ "Spring-Summer",
      species == "Steelhead" ~ "Summer",
      species == "Coho"      ~ "Unknown"
    ),
    .after = species
  ) |>
  # and some sorting
  arrange(
    species, mpg, popid, spawn_yr,
    factor(category, levels = c("Total", "Sex", "Age", "Size")),
    param
  ) |>
  # remove Tucannon and multiple population estimates
  filter(
    !str_detect(popid, "/|SNTUC")
  )

# write to file
write_csv(
  pop_esc_df,
  file = here("output", "for_cdms", "iptds_pop_esc.csv"),
  na = ""
)

# ------------------------
# LGR ESCAPEMENT ESTIMATES

# combine LGR-level escapement estimates from all three files
lgr_esc_all = map_dfr(synth_files, ~ readSynthFile(.x, type = "lgr"))

# exclude coho for now, round estimates in the reader and sort records
lgr_esc_df = lgr_esc_all |>
  mutate(run = case_when(
    species == "Chinook"   ~ "Spring-Summer",
    species == "Steelhead" ~ "Summer",
    species == "Coho"      ~ "Unknown",
  ),
  .after = species
  ) |>
  filter(species != "Coho") |>
  arrange(species, spawn_yr, origin)

# write to file
write_csv(
  lgr_esc_df,
  file = here("output", "for_cdms", "lgr_esc.csv"),
  na = ""
)

# ------------
# QC SUMMARIES

# population escapement records by species and category
pop_esc_df |>
  count(species, category, name = "n_records") |>
  print()

# LGR escapement records by species and origin
lgr_esc_df |>
  count(species, origin, name = "n_records") |>
  print()

# -----------------
# COMPILE LOCATIONS

### END SCRIPT