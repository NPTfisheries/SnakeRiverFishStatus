# COMPILE SNAKERIVERFISHSTATUS RESULTS FOR PUSH TO CDMS
#
# Author(s): Mike Ackerman
# Purpose: Compile various SnakeRiverFishStatus outputs in a format to upload to CMDS
#   and eventually to data dashboards
# 
# Created Date: October 30, 2026
#   Last Modified: July 22, 2026
#
# Notes: 

# clear environment
rm(list = ls())

# load necessary libraries
library(here)
library(tidyverse)
library(readxl)

# -------------------------------
# POPULATION ESCAPEMENT ESTIMATES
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

# source function to read synthesis files and its pop escapement sheets
source(here("R", "readSynthEscSheet.R"))
source(here("R", "readSynthFile.R"))

# combine and write one CDMS-ready .csv
pop_esc_df = map_dfr(synth_files, readSynthFile) |>
  # do some rounding
  mutate(
    across(all_of(estimate_cols), ~ round(.x, digits = 0)),
    p_qrf = round(p_qrf, digits = 3)
  ) |>
  # and some sorting
  arrange(
    species, mpg, popid, spawn_yr, factor(category, levels = c("Total", "Sex", "Age", "Size")), param
  )

# write to file
write_csv(
  pop_esc_df,
  file = here("output", "for_cdms", "iptds_pop_esc.csv")
)

### END SCRIPT