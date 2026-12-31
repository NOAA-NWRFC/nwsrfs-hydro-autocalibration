cat("\n=== test-run-settings.R ===\n")

test_settings_run <- function() {
  list(dt_hours = 3, localflow_logic = TRUE, upflow_logic = TRUE, chanloss_logic = TRUE,
       consuse_logic = TRUE, snow17_logic = TRUE, ptps_logic = TRUE, area_elev_logic = FALSE,
       shared_uh_logic = TRUE, uh_type = "gamma", zone_names = c("TEST1-1", "TEST1-2"),
       uh_zone_names = "TEST1", upflow_names = c("UP2", "UP1"))
}

test_that("Run option normalization preserves the requested forcing selection", {
  expect_identical(normalize_shift_sf(), FALSE)
  expect_identical(normalize_shift_sf(TRUE), TRUE)
  expect_identical(normalize_shift_sf(" TrUe "), TRUE)
  expect_identical(normalize_shift_sf("FaLsE"), FALSE)
  for (value in list(NA, "yes", "T", 1L, c(TRUE, FALSE), "")) {
    expect_error(normalize_shift_sf(value), "shift_sf.*TRUE or FALSE")
  }

  expect_identical(normalize_forcing_adj(), "all")
  expect_identical(normalize_forcing_adj(" PeT, MAP ,MAT"), "map,mat,pet")
  expect_identical(normalize_forcing_adj("PTPS,pet,mat,map"), "map,mat,pet,ptps")
  expect_identical(forcing_adj_argument(), TRUE)
  expect_identical(forcing_adj_argument(" ALL "), TRUE)
  expect_identical(forcing_adj_argument("NoNe"), FALSE)
  expect_identical(forcing_adj_argument("PET"), "pet")
  expect_identical(forcing_adj_argument("Ptps,MAP,MAP"), c("map", "ptps"))
  for (value in list("", " ", "map,", ",map", "map, ,pet", "all,pet", "All,none",
                     "none,map", "map,unknown", c("map", "pet"), NA_character_, TRUE)) {
    expect_error(normalize_forcing_adj(value), "forcing_adj.*comma-separated")
  }
})

test_that("New settings round trip with the existing header and parameter limits", {
  tmp <- tempfile("settings_round_trip_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file <- file.path(tmp, "run_settings.txt")
  header <- c("Basin: TEST1", "Input Directory: C:\\basins\\TEST1:archive",
              "Objective Function: kge_NULL", "Optimizer: edds", "Iterations: 100",
              "Cores Utilized for Parallelization: 2", "Seed: 123", "Cross-Validation: TRUE",
              "CV fold: 2", "Run Time: 3.4min")
  limits <- data.frame(name = c("uztwm_TEST1-2", "uztwm_TEST1-1"), zone = c("TEST1-2", "TEST1-1"),
                       lower = c(5, 10), upper = c(15, 20))
  run <- test_settings_run()
  settings <- run_settings_from_run(run, "kge_NULL", shift_sf = TRUE, forcing_adj = "PtPs, MAP")
  write_run_settings(file, settings, paste0(paste(header, collapse = "\n"), "\n"), limits)

  lines <- readLines(file)
  saved <- read_run_settings(file)
  expect_identical(head(lines, length(header)), header)
  expect_identical(sum(startsWith(lines, "Objective Function:")), 1L)
  expect_identical(saved[names(settings)], settings)
  expect_identical(saved$header$input_directory, "C:\\basins\\TEST1:archive")
  expect_identical(saved$header$cv_fold, "2")
  expect_identical(saved$header$seed, "123")
  expect_identical(saved$parameter_limits,
                   utils::capture.output(print(as.matrix(limits[2:1, , drop = FALSE]))))
  expect_identical(saved$nwsrfsr_version, as.character(utils::packageVersion("nwsrfsr")))
  expect_true(all(c("dt_hours: 3", "shift_sf: TRUE", "forcing_adj: map,ptps",
                    "forcing_adj_effective: map,ptps", "--PARAMETER LIMITS--") %in% lines))
  expect_error(format_run_settings(settings, "Objective Function: another_obj"), "does not match")
  expect_error(format_run_settings(settings, "DT_HOURS: 6"), "Duplicate setting: dt_hours")

  por <- run_settings_from_run(run, "nse_NULL")
  write_run_settings(file, por, "Period of Record Run: TRUE")
  saved <- read_run_settings(file)
  expect_identical(saved[names(por)], por)
  expect_identical(saved$header$period_of_record_run, "TRUE")
  expect_identical(saved$shift_sf, FALSE)
  expect_identical(saved$forcing_adj, "all")
})

test_that("Forcing metadata distinguishes requested and effective adjustments by configuration", {
  tmp <- tempfile("forcing_settings_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file <- file.path(tmp, "run_settings.txt")
  rain_only <- modifyList(test_settings_run(), list(snow17_logic = FALSE, ptps_logic = FALSE,
                                                     uh_type = "ordinate"))
  rain <- run_settings_from_run(rain_only, "kge_NULL")
  expect_identical(rain$forcing_adj, "all")
  expect_identical(rain$forcing_adj_effective, c("map", "mat", "pet"))
  r_snw_elev <- modifyList(test_settings_run(), list(ptps_logic = FALSE, area_elev_logic = TRUE))
  derived <- run_settings_from_run(r_snw_elev, "kge_NULL", forcing_adj = "PTPS,pet")
  expect_identical(derived$forcing_adj, "pet,ptps")
  expect_identical(derived$forcing_adj_effective, "pet")
  disabled <- run_settings_from_run(r_snw_elev, "kge_NULL", forcing_adj = "none")
  expect_identical(disabled$forcing_adj_effective, character())
  expect_true(disabled$area_elev_logic)
  expect_true(disabled$snow17_logic)

  routing_only <- list(dt_hours = 6L, localflow_logic = FALSE, upflow_logic = TRUE,
                       chanloss_logic = TRUE, consuse_logic = FALSE, ptps_logic = FALSE,
                       area_elev_logic = FALSE, upflow_names = "UP1")
  route <- run_settings_from_run(routing_only, "kge_NULL", shift_sf = TRUE)
  expect_identical(route$forcing_adj, "all")
  expect_identical(route$forcing_adj_effective, character())
  expect_identical(route$uh_type, "none")
  expect_identical(route$zone_names, character())
  expect_identical(route$uh_zone_names, character())
  expect_identical(route$snow17_logic, FALSE)
  expect_identical(route$shared_uh_logic, FALSE)
  write_run_settings(file, route)
  saved <- read_run_settings(file)
  expect_identical(saved[names(route)], route)
  expect_true(all(c("forcing_adj_effective: none", "zone_names: []", "uh_zone_names: []") %in%
                    readLines(file)))
})

test_that("Reading historical settings applies only the documented defaults", {
  tmp <- tempfile("historic_settings_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file <- file.path(tmp, "run_settings.txt")
  writeLines(c("Objective Function: kge_NULL", "Previous Tool: old:1.2",
               "", "--PARAMETER LIMITS--", '  [1,] "test" "6"', "shift_sf: FALSE"), file)
  warnings <- character()
  saved <- withCallingHandlers(read_run_settings(file), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(length(warnings), 1L)
  expect_true(grepl(file, warnings, fixed = TRUE))
  expect_true(grepl("missing shift_sf; using TRUE", warnings, fixed = TRUE))
  expect_identical(saved$shift_sf, TRUE)
  expect_identical(saved$dt_hours, 6L)
  expect_identical(saved$forcing_adj, "all")
  expect_identical(saved$objective_function, "kge_NULL")
  expect_identical(saved$header$previous_tool, "old:1.2")
  expect_identical(saved$forcing_adj_effective, NA_character_)
  expect_identical(saved$nwsrfsr_version, NA_character_)
  expect_identical(saved$uh_type, NA_character_)
  expect_true(all(vapply(saved[c(RUN_COMPONENT_FLAGS, RUN_IDENTIFIER_FIELDS)], anyNA, logical(1L))))
  expect_identical(saved$parameter_limits, c('  [1,] "test" "6"', "shift_sf: FALSE"))
  expect_false(any(startsWith(format_run_settings(saved), "nwsrfsr_version:")))

  writeLines(c("shift_sf: FALSE", "forcing_adj_effective: none", "nwsrfsr_version_note: unknown"), file)
  partial <- read_run_settings(file)
  expect_identical(partial$objective_function, NA_character_)
  expect_identical(partial$forcing_adj, "all")
  expect_identical(partial$forcing_adj_effective, character())
  expect_identical(partial$nwsrfsr_version, NA_character_)
  expect_identical(partial$header$nwsrfsr_version_note, "unknown")
})

test_that("Settings keys are order- and case-insensitive and report invalid entries with paths", {
  tmp <- tempfile("invalid_settings_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file <- file.path(tmp, "run_settings.txt")
  writeLines(c("FORCING_ADJ: PTPS, Pet, MAP", "SHARED_UH_LOGIC: fAlSe",
               "Zone_Names: TEST1-2, TEST1-1", " Shift_Sf : FALSE ",
               "objective   function: kge_NULL", "DT_HOURS: 6",
               "Forcing_Adj_Effective: Pet,Map", "UH_TYPE: ORDINATE",
               "nwsrfsr_version: 1.0.3"), file)
  saved <- read_run_settings(file)
  expect_identical(saved$objective_function, "kge_NULL")
  expect_identical(saved$forcing_adj, "map,pet,ptps")
  expect_identical(saved$forcing_adj_effective, c("map", "pet"))
  expect_identical(saved$zone_names, c("TEST1-2", "TEST1-1"))
  expect_identical(saved$uh_type, "ordinate")
  expect_identical(saved$shared_uh_logic, FALSE)
  expect_identical(saved$nwsrfsr_version, "1.0.3")

  bad_entries <- list(
    list(c("shift_sf: FALSE", " SHIFT_SF : TRUE"), "Duplicate setting: shift_sf"),
    list(c("dt_hours: 3", "DT_HOURS: 6"), "Duplicate setting: dt_hours"),
    list(c("Objective Function: nse", "objective  function: kge"), "Duplicate setting: objective_function"),
    list("shift_sf FALSE", "Malformed setting line"),
    list(": FALSE", "Malformed setting line"),
    list("shift_sf:", "Missing value for shift_sf"),
    list("shift_sf: yes", "shift_sf must be TRUE or FALSE"),
    list("dt_hours: 3.5", "dt_hours must be one of"),
    list("dt_hours: 5", "dt_hours must be one of"),
    list("forcing_adj: map,none", "forcing_adj must be"),
    list("forcing_adj_effective: ptps,", "Invalid forcing_adj_effective"),
    list("consuse_logic: yes", "consuse_logic must be TRUE or FALSE"),
    list("uh_type: triangular", "uh_type must be"),
    list("zone_names: Z1,Z1", "zone_names must contain unique"),
    list("nwsrfsr_version: latest", "Invalid nwsrfsr_version")
  )
  for (entry in bad_entries) {
    writeLines(entry[[1L]], file)
    error <- tryCatch(read_run_settings(file), error = conditionMessage)
    expect_true(is.character(error) && grepl(file, error, fixed = TRUE))
    expect_true(grepl(entry[[2L]], error, fixed = TRUE), error)
  }
})

test_that("Flow and state filenames use the exact saved timestep", {
  three <- c(optimal_inst = "optimal_3hr_inst.csv", optimal_states = "optimal_states_3hr.csv",
             validation_inst = "validation_3hr_inst.csv", validation_states = "validation_states_3hr.csv")
  six <- c(optimal_inst = "optimal_6hr_inst.csv", optimal_states = "optimal_states_6hr.csv",
           validation_inst = "validation_6hr_inst.csv", validation_states = "validation_states_6hr.csv")
  expect_identical(run_output_filenames(3L), three)
  expect_identical(run_output_filenames("6"), six)
  expect_error(run_output_filenames(0), "dt_hours")
  expect_error(run_output_filenames(NA_integer_), "dt_hours")
  expect_error(run_output_filenames(c(3, 6)), "dt_hours")
  file <- tempfile("legacy_filenames_")
  on.exit(unlink(file), add = TRUE)
  writeLines("Objective Function: kge_NULL", file)
  expect_identical(run_output_filenames(suppressWarnings(read_run_settings(file))$dt_hours), six)
})
