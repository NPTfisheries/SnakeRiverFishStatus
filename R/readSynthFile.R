
# read in a synthesis .xlsx file
readSynthFile = function(file, type = c("pop", "lgr")) {
  
  type = match.arg(type)
  
  available_sheets = excel_sheets(file)
  
  # -------------------------------
  # LGR ESCAPEMENT ESTIMATES
  if (type == "lgr") {
    
    if (!"LGR_Esc" %in% available_sheets) {
      stop(basename(file), " is missing required LGR_Esc tab.")
    }
    
    return(readSynthLgrSheet(file))
    
  }
  
  # -------------------------------
  # POPULATION ESCAPEMENT ESTIMATES
  required_sheets = c("Pop_Tot_Esc", "Pop_Sex_Esc", "Pop_Age_Esc")
  
  if (!all(required_sheets %in% available_sheets)) {
    stop(basename(file), " is missing one or more required Pop_*_Esc tabs.")
  }
  
  selected_sheets = intersect(names(sheet_categories), available_sheets)
  
  # only steelhead contributes population size-category escapement estimates
  if (!str_detect(basename(file), "Steelhead")) {
    selected_sheets = setdiff(selected_sheets, "Pop_Size_Esc")
  }
  
  map_dfr(selected_sheets, ~ readSynthEscSheet(file, .x))
  
}
