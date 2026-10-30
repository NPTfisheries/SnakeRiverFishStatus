
# read LGR escapement sheet and standardize
readSynthLgrSheet = function(file) {
  
  sheet = "LGR_Esc"
  
  dat = read_xlsx(file, sheet = sheet)
  
  # columns to retain
  lgr_cols = c(
    "species", "spawn_yr", "origin",
    "estimate", "lower95ci", "upper95ci"
  )
  
  # check for required columns
  missing_required = setdiff(lgr_cols, names(dat))
  
  if (length(missing_required) > 0L) {
    stop(
      basename(file), " / ", sheet,
      " missing required fields: ",
      paste(missing_required, collapse = ", ")
    )
  }
  
  # select columns and standardize data types
  dat |>
    select(all_of(lgr_cols)) |>
    mutate(
      species = as.character(species),
      spawn_yr = as.integer(spawn_yr),
      origin = as.character(origin),
      across(
        all_of(c("estimate", "lower95ci", "upper95ci")),
        ~ as.integer(round(as.numeric(.x), digits = 0))
      )
    )
  
}
