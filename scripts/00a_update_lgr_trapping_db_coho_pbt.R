# ------------------------
# Author(s): Mike Ackerman
#
# Purpose: Update LGTrappingDB .csv based on Coho genetic and PBT results
#   and save master table to a .csv
# 
# Created Date: October 26, 2026
#   Last Modified: October 27, 2026
#
# NOTES: This script is intended to be temporary and shouldn't be needed if/when coho PBT results
#   are uploaded directly to the LGTrappingDB. In the meantime, this script just performs an update
#   of a .csv copy of the main table from LGTrappingDB for coho individuals based on PBT results.
#   Currently, updates SY2023 - 2025 coho.

# clear environment
rm(list = ls())

# load packages
library(here)
library(tidyverse)
library(readxl)

# -------------------------------
# READ IN & PREP COHO PBT RESULTS
coho_pbt_file = here("data", "coho", "NPT_LowerGraniteDam-Coho_PBTResults2023-2025.xlsx")

# results sheets to be imported
results_sheets = paste0(2023:2025, " PBT RESULTS")

pbt_df = map_dfr(results_sheets, function(s) {
  read_xlsx(
    coho_pbt_file,
    sheet = s,
  ) %>%
    mutate(source_sheet = s)
}) |>
  transmute(
    SampleYear,
    CollectionName,
    IndividualName,
    LGDNumPIT = PITTagNumber,
    FieldID1,
    CollectionDate = SampleDate,
    ADClipName,
    CWTNumber,
    LengthFork_mm,
    PhenotypicSex,
    GeneticSex,
    Pa,
    Ma,
    PopName,
    BroodYear = SpawnYear,  # SpawnYear in PBT results is spawn year of parents, brood year of offspring
    source_sheet
  ) |>
  mutate(
    SpawnYear = paste0("SY", SampleYear),
    .before = 1
  ) |>
  select(-SampleYear)
glimpse(pbt_df)

# individuals that failed genotyping (available for further review)
not_genotyped_inds = read_xlsx(
  coho_pbt_file,
  sheet = "Failed Genotyping"
) |>
  select(CollectionName, IndividualName)

# duplicate i.e., re-sampled individuals with matching genotypes (typically re-ascenders; avaialble for further review)
dup_inds = read_xlsx(
  coho_pbt_file,
  sheet = "Duplicates"
) |>
  select(IndividualName_1, IndividualName_2)

# ----------------------------
# READ IN .CSV OF LGTRAPPINGDB
lgd_trap_file = here("data", "LGTrappingDB","LGTrappingDB_2026-10-26.csv")

lgd_trap_db = read_csv(
  lgd_trap_file, 
  show_col_types = FALSE
)
glimpse(lgd_trap_db)

# save some objects from untampered db that will be useful for QCs later
original_n         = nrow(lgd_trap_db)
original_master_id = lgd_trap_db$MasterID
lgd_trap_db        = lgd_trap_db |> 
  mutate(.row_id = row_number())

# -----------------------------------------
# SEPARATE COHO FROM OTHER TRAPPING RECORDS
lgd_coho = lgd_trap_db |>
  filter(SpawnYear %in% paste0("SY", 2023:2025), 
         str_starts(SRR, "2"))

lgd_other = lgd_trap_db |>
  filter(!.row_id %in% lgd_coho$.row_id)

cat("Coho rows selected:", nrow(lgd_coho), "\n")

# ------------------------------------
# JOIN PBT RESULTS TO LGR COHO RECORDS
# these are exact sampling-event matches, BEFORE carrying results to re-encounters
lgd_coho_joined = lgd_coho |>
  left_join(
    pbt_df,
    by = join_by(SpawnYear, LGDNumPIT, CollectionDate),
    na_matches = "never",
    relationship = "many-to-one"
  ) |>
  mutate(
    # use
    matched_pbt = !is.na(source_sheet)
  )

stopifnot(nrow(lgd_coho_joined) == nrow(lgd_coho))

# ---------------------
# UPDATE GENETIC FIELDS
lgd_coho_updated = lgd_coho_joined |>
  mutate(
    # store initial call of SRR
    SRR_before = SRR,
    GenSpecies = if_else(matched_pbt, "2", GenSpecies),
    GenSex     = if_else(matched_pbt & GeneticSex %in% c("M", "F", "U"), GeneticSex, GenSex),
    GenRear    = case_when(
      matched_pbt & !is.na(Ma) & Ma != "---" & Ma != "" ~ "H",
      matched_pbt ~ "U",
      TRUE ~ GenRear
    ),
    GenPBT_ByHat = if_else(matched_pbt, na_if(PopName, "---"), GenPBT_ByHat),
    # recalculate SRR
    species_final = coalesce(GenSpecies, as.character(LGDSpecies), as.character(PtagisSpecies)),
    run_final     = 5,
    rear_final    = case_when(
      GenRear == "H" ~ "H",
      TRUE ~ coalesce(LGDRear, PtagisRear) 
    ),
    SRR = if_else(
      matched_pbt & !is.na(rear_final),
      paste0("25", rear_final),
      SRR
    )
  )
  
# ------------------------------------
# QC CONFLICTING REPEAT PBT ASSIGNMENTS
pbt_conflicts = lgd_coho_updated |>
  filter(matched_pbt, !is.na(LGDNumPIT), LGDNumPIT != "") |>
  group_by(SpawnYear, LGDNumPIT) |>
  filter(n() > 1) |>
  filter(
    n_distinct(Pa, na.rm = TRUE) > 1 |
      n_distinct(Ma, na.rm = TRUE) > 1 |
      n_distinct(PopName, na.rm = TRUE) > 1 |
      n_distinct(GeneticSex, na.rm = TRUE) > 1
  ) |>
  ungroup() |>
  arrange(SpawnYear, LGDNumPIT, CollectionDate)
print(pbt_conflicts)

# --------------------------------------------------------
# APPLY FIRST GENETIC RESULT TO ALL ENCOUNTERS OF SAME PIT
lgd_coho_updated = lgd_coho_updated |>
  group_by(SpawnYear, LGDNumPIT) |>
  arrange(CollectionDate, .row_id, .by_group = TRUE) |>
  mutate(
    # identify records eligible to receive PBT results
    pbt_applied = !is.na(LGDNumPIT) & LGDNumPIT != "" &
      any(matched_pbt),
    
    # apply genetic fields from first PBT-matched encounter
    across(
      c(GenSpecies, GenSex, GenRear, GenPBT_ByHat),
      ~ if_else(pbt_applied, first(.x[matched_pbt]), .x)
    )
  ) |>
  ungroup() |>
  arrange(.row_id)

# -----------------------
# RECALCULATE SRR (AGAIN)
lgd_coho_updated = lgd_coho_updated |>
  mutate(
    rear_final = case_when(
      GenRear == "H" ~ "H",
      TRUE ~ coalesce(LGDRear, PtagisRear)
    ),
    SRR = if_else(
      pbt_applied & rear_final %in% c("H", "W"),
      paste0("25", rear_final),
      SRR
    )
  )

# ---------------
# QUALITY CONTROL

# PBT match versus inherited genetic information
lgd_coho_updated |>
  mutate(match_type = case_when(
    matched_pbt ~ "Exact PBT - LGR join",
    pbt_applied ~ "Inherited PBT from other LGR encounter",
    TRUE        ~ "No PBT - LGR DB match"
  )) |>
  count(SpawnYear, match_type)

# examine changes in SRR
lgd_coho_updated |>
  count(SpawnYear, SRR_before, SRR)

# number of PIT tags with conflicting PBT results
pbt_conflicts |>
  distinct(SpawnYear, LGDNumPIT) |>
  count(SpawnYear)

# examine repeated PIT records
lgd_reascenders = lgd_coho_updated |>
  filter(!is.na(LGDNumPIT), LGDNumPIT != "") |>
  group_by(SpawnYear, LGDNumPIT) |>
  filter(n() > 1) |>
  ungroup() |>
  arrange(SpawnYear, LGDNumPIT, CollectionDate)

# -------------------------------
# REASSEMBLE FULL LGR TRAPPING DB
lgd_trap_db_updated = bind_rows(
  lgd_other,
  lgd_coho_updated |>
    select(all_of(names(lgd_trap_db)))
) |>
  arrange(.row_id) |>
  select(-.row_id)


stopifnot(
  nrow(lgd_trap_db_updated) == original_n,
  identical(lgd_trap_db_updated$MasterID, original_master_id),
  identical(names(lgd_trap_db_updated), setdiff(names(lgd_trap_db), ".row_id"))
)

# save a NEW temporary copy; do not overwrite the source database
output_file = here("data", "LGTrappingDB", "LGTrappingDB_2026-10-26_cohoPBT_TEMP.csv")
write_csv(lgd_trap_db_updated, output_file)

# save conflicting PBT assignments for later review
# qc_file = here("data", "LGTrappingDB", "LGTrappingDB_cohoPBT_discrepancies.csv")
# write_csv(pbt_discrepancies, qc_file)

cat("Original LGD Trap DB Records:", original_n, "\n")
cat("Revised LGD Trap DB Records:", nrow(lgd_trap_db_updated), "\n")
cat("Saved Updated Database To:", output_file, "\n")

### END SCRIPT
