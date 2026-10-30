# read one sheet and standardize
readSynthEscSheet = function(file, sheet) {
  
  dat = read_xlsx(file, sheet = sheet)
  
  required_cols = c(
    "species", "spawn_yr", "mpg", "popid", "pop_sites",
    "median", "lower95ci", "upper95ci"
  )
  if (sheet != "Pop_Tot_Esc") required_cols = c(required_cols, "param")
  
  missing_required = setdiff(required_cols, names(dat))
  if (length(missing_required) > 0L) {
    stop(basename(file), " / ", sheet, " missing required fields: ", paste(missing_required, collapse = ", "))
  }
  
  # assign category based using sheet categories
  dat$category = unname(sheet_categories[[sheet]])
  
  # Pop_Tot_Esc tab does not contain param column; assign it
  if (sheet == "Pop_Tot_Esc") dat$param = "N_Total"
  
  # coho does not have p_qrf or the expanded-estimate columns; Add missing fields as NA, NOT zero, so that all sheets bind consistently
  missing_output = setdiff(output_cols, names(dat))
  for (nm in missing_output) {
    dat[[nm]] = if (nm %in% c(estimate_cols, "p_qrf")) NA_real_ else NA_character_
  }
  
  dat |>
    select(all_of(output_cols)) |>
    mutate(
      spawn_yr = as.integer(spawn_yr),
      across(all_of(c(estimate_cols, "p_qrf")), as.numeric),
      across(all_of(c(
        "species", "mpg", "popid", "pop_sites", "category", "param", "notes"
      )), as.character)
    )
}