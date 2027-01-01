cat("\n=== test-reports.R ===\n")

# Create a saved winner on a disposable basin using the same parameter table
# and metadata the controller publishes. Use the model's midpoint as the winner.
save_report_test_run <- function(basin, run_dir, mapping = test_model_mapping(basin),
                                 shift_sf = FALSE, forcing_adj = "all", header = character()) {
  model <- with_model_test_stage(basin, function(stage) {
    initialize_model_run(basin, stage, mapping, shift_sf, forcing_adj)
  })
  path <- file.path(basin, run_dir)
  stopifnot(dir.create(path))
  write_csv_df(parameter_table(model$mapping), file.path(path, "pars_optimal.csv"))
  settings <- run_settings_from_run(model$run, "kge_NULL", shift_sf, forcing_adj)
  write_run_settings(file.path(path, "run_settings.txt"), settings, header,
                     model$mapping$reported_limits)
}

expect_replay_outlet <- function(report, direct) {
  daily <- nwsrfsr::sim_to_daily(direct, obs = FALSE, spinup_years = 0L)
  expect_identical(report$daily_dates, daily$date)
  expect_identical(report$daily[c("year", "month", "day")], daily[c("year", "month", "day")])
  expect_identical(report$daily$sim_flow_cfs, daily$sim_cfs)
  expect_identical(report$instantaneous$sim_flow_cfs, direct$sim)
  expect_identical(names(report$daily), c("year", "month", "day", "sim_flow_cfs", "flow_cfs", "imputed"))
  expect_identical(names(report$instantaneous), c("year", "month", "day", "hour", "sim_flow_cfs", "flow_cfs"))
}

test_that("Replay opens each saved winner with its own timing and forcing selection", {
  tmp <- tempfile("replay_settings_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  bounds <- read_csv_df(file.path(basin, "pars_limits.csv"))
  pet_bounds <- bounds[!grepl("^(map|mat)_", bounds$name), , drop = FALSE]
  save_report_test_run(basin, "results_por_01")
  save_report_test_run(basin, "results_por_02", test_model_mapping(basin, pet_bounds),
                        shift_sf = TRUE, forcing_adj = "pet")
  first <- prepare_outlet_replay(basin, "results_por_01")
  second <- prepare_outlet_replay(basin, "results_por_02")
  expect_identical(first$settings$forcing_adj, "all")
  expect_identical(second$settings$forcing_adj, "pet")
  expect_identical(second$dt_hours, 6L)
  expect_false(first$settings$shift_sf)
  expect_true(second$settings$shift_sf)
  expect_false(identical(first$instantaneous$sim_flow_cfs, second$instantaneous$sim_flow_cfs))
  expect_replay_outlet(first, nwsrfsr::nwsrfs_run(basin, "results_por_01", shift_sf = FALSE))
  expect_replay_outlet(second, nwsrfsr::nwsrfs_run(basin, "results_por_02", shift_sf = TRUE,
                                                  forcing_adj = "pet", return_inst = TRUE))
  expect_false(any(second$masks$daily$validation))
  expect_identical(second$masks$daily$eligible, second$masks$daily$calibration)

  path <- file.path(basin, "results_por_02", "run_settings.txt")
  lines <- readLines(path)
  writeLines(sub("^dt_hours: 6$", "dt_hours: 3", lines), path)
  expect_error(prepare_outlet_replay(basin, "results_por_02"),
               "FSSO3.*results_por_02.*saved dt_hours 3.*inferred dt_hours 6")
  expect_identical(sort(list.files(dirname(path))), c("pars_optimal.csv", "run_settings.txt"))
})

test_that("DSBT2 replay retains boundary timestamps and cleans observations on the complete dates", {
  tmp <- tempfile("replay_dsbt2_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  save_report_test_run(basin, "results_por_01", forcing_adj = "none")
  path <- file.path(basin, "flow_daily_DSBT2.csv")
  obs <- read_csv_df(path)
  # Mark the known negative observation as imputed. Its flag should survive
  # while the negative flow becomes missing and other rows stay aligned.
  affected <- make_date_key(obs) == 20170307
  obs$Source[affected] <- "Data_Ranger"
  write_csv_df(obs, path)
  warnings <- character()
  report <- withCallingHandlers(prepare_outlet_replay(basin, "results_por_01"), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("flow_daily_DSBT2.csv.*2017-03-07", warnings)))
  expect_identical(range(report$daily_dates), as.Date(c("2000-10-01", "2025-09-29")))
  keys <- make_date_key(report$instantaneous, c("year", "month", "day", "hour"))
  expect_identical(range(keys), c(2000093012, 2025093021))
  expect_identical(keys[which(report$masks$instantaneous$eligible)[1L]], 2001093012)
  expect_identical(report$daily_dates[which(report$masks$daily$eligible)[1L]], as.Date("2001-10-01"))
  affected <- report$daily_dates == as.Date("2017-03-07")
  expect_true(is.na(report$daily$flow_cfs[affected]))
  expect_true(report$daily$imputed[affected])
  expect_false(report$masks$daily$observed[affected])
  expect_true(report$masks$daily$eligible[affected])
  expect_replay_outlet(report, nwsrfsr::nwsrfs_run(basin, "results_por_01", forcing_adj = FALSE))
})

test_that("Legacy routing replay uses upstream timestamps, a named CV fold and missing observation slots", {
  tmp <- tempfile("replay_snai1_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  run_dir <- "results_cv_1_01"
  save_report_test_run(basin, run_dir)
  path <- file.path(basin, run_dir, "run_settings.txt")
  writeLines("Objective Function: kge_NULL", path)
  unlink(file.path(basin, c("flow_instantaneous_SNAI1.csv", "flow_daily_SNAI1.csv")))
  warnings <- character()
  report <- withCallingHandlers(prepare_outlet_replay(basin, run_dir), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(length(warnings), 1L)
  expect_true(grepl("missing shift_sf", warnings, fixed = TRUE))
  expect_true(report$settings$shift_sf)
  expect_identical(report$settings$nwsrfsr_version, NA_character_)
  expect_identical(report$settings$forcing_adj, "all")
  expect_identical(report$dt_hours, 6L)
  expect_identical(report$fold, 1L)
  expect_false(report$run$localflow_logic)
  expect_true(all(is.na(report$instantaneous$flow_cfs)))
  expect_true(all(is.na(report$daily$flow_cfs) & is.na(report$daily$imputed)))
  expect_true(report$masks$instantaneous$validation[1L])
  expect_false(report$masks$instantaneous$eligible[1L])
  expect_identical(min(report$daily_dates[report$masks$daily$validation & report$masks$daily$eligible]),
                   as.Date("1980-09-30"))
  expect_identical(min(report$daily_dates[report$masks$daily$calibration]), as.Date("1990-10-01"))
  expect_replay_outlet(report, nwsrfsr::nwsrfs_run(basin, run_dir, shift_sf = TRUE))
  grid <- read_csv_df(file.path(basin, "upflow_SHYI1.csv"))[c("year", "month", "day", "hour")]
  expect_identical(report$instantaneous[names(grid)], grid)

  writeLines(c("shift_sf: TRUE", "CV fold: 2"), path)
  expect_error(prepare_outlet_replay(basin, run_dir), "CV fold.*run_settings.txt.*disagrees")
})

test_that("SFLN2 replay takes the post-CONSUSE outlet directly and refuses disabled CU", {
  tmp <- tempfile("replay_sfln2_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  save_report_test_run(basin, "results_cv_2_01", header = "CV fold: 2")
  report <- prepare_outlet_replay(basin, "results_cv_2_01")
  expect_true(report$run$consuse_logic && report$run$chanloss_logic)
  expect_replay_outlet(report, nwsrfsr::nwsrfs_run(basin, "results_cv_2_01"))
  expect_true(any(report$masks$daily$validation))
  expect_true(any(report$masks$daily$calibration))

  # The pinned package does not activate CONSUSE for numbered -CU1 zones.
  # Provide the corresponding forcing so the shared CU compatibility check fires.
  path <- file.path(basin, "results_cv_2_01", "pars_optimal.csv")
  pars <- read_csv_df(path)
  pars$zone[pars$zone == "SFLN2-CU"] <- "SFLN2-CU1"
  pars$p_name <- paste0(pars$name, "_", pars$zone)
  write_csv_df(pars, path)
  stopifnot(file.rename(file.path(basin, "forcing_por_SFLN2-CU.csv"),
                         file.path(basin, "forcing_por_SFLN2-CU1.csv")))
  expect_error(prepare_outlet_replay(basin, "results_cv_2_01"),
               "SFLN2.*CONSUSE is disabled.*SFLN2-CU1")
})

test_that("DSBT2 keeps the unsplit SAC record and omits snow outputs", {
  tmp <- tempfile("reports_dsbt2_states_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  save_report_test_run(basin, "results_cv_1_01", forcing_adj = "none")
  replay <- suppressWarnings(prepare_outlet_replay(basin, "results_cv_1_01"))
  local <- prepare_local_diagnostics(replay)
  fields <- c("uztwc", "uzfwc", "lztwc", "lzfsc", "lzfpc", "adimc")
  zone_columns <- paste0(fields, "_DSBT2-1")
  expect_true(all(zone_columns %in% names(local)))
  expect_true(replay$masks$instantaneous$validation[2921L])
  expect_false(any(grepl("^(ptps|swe|aesc|neghs|liqw|raim|psfall|prain)_", names(local))))
  expect_identical(local[names(replay$grid)], replay$grid)
  expect_identical(local[["flow_DSBT2-1"]], replay$run$sacsnow_sf)
  expect_true(is.null(prepare_routed_diagnostics(replay)))
})

test_that("FSSO3 retains SWE in the full local record", {
  tmp <- tempfile("reports_fsso3_swe_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  save_report_test_run(basin, "results_por_01", shift_sf = TRUE)
  replay <- prepare_outlet_replay(basin, "results_por_01")
  local <- prepare_local_diagnostics(replay)
  run <- replay$run
  direct <- nwsrfsr::sac_snow_states(run$dt_hours, run$forcings, run$pars)
  expect_identical(local[["swe_FSSO3-1"]], direct$swe_1)
  expect_true(any(direct$swe_1 > 0))
  expect_identical(local[["flow_FSSO3-1"]], run$sacsnow_sf)
})

test_that("WCHW1 keeps two sets of soil states and one shared UH flow at both timings", {
  tmp <- tempfile("reports_shared_uh_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "WCHW1", tmp)
  results <- lapply(c(FALSE, TRUE), function(shift_sf) {
    run_dir <- sprintf("results_por_%02d", 1L + shift_sf)
    save_report_test_run(basin, run_dir, shift_sf = shift_sf)
    replay <- prepare_outlet_replay(basin, run_dir)
    run <- replay$run
    local <- prepare_local_diagnostics(replay)
    expect_true(run$shared_uh_logic)
    expect_identical(grep("^uztwc_", names(local), value = TRUE),
                     c("uztwc_WCHW1-1", "uztwc_WCHW1-2"))
    expect_identical(grep("^flow_", names(local), value = TRUE), "flow_WCHW1")
    expect_identical(local$flow_WCHW1, run$sacsnow_sf)
    local
  })
  expect_identical(results[[2L]]$flow_WCHW1,
                   c(results[[1L]]$flow_WCHW1[1L], head(results[[1L]]$flow_WCHW1, -1L)))
  expect_identical(results[[1L]]$uztwc_WCHW1-2, results[[2L]]$uztwc_WCHW1-2)
})

test_that("NRKW1 local flows use UH identifiers and LAG-K states follow all three reaches", {
  tmp <- tempfile("reports_nrkw1_routes_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "NRKW1", tmp)
  results <- lapply(c(FALSE, TRUE), function(shift_sf) {
    run_dir <- sprintf("results_por_%02d", 1L + shift_sf)
    save_report_test_run(basin, run_dir, shift_sf = shift_sf)
    replay <- prepare_outlet_replay(basin, run_dir)
    run <- replay$run
    local <- prepare_local_diagnostics(replay)
    flow_columns <- grep("^flow_", names(local), value = TRUE)
    expect_identical(flow_columns, paste0("flow_", run$uh_zone_names))
    expect_equal(rowSums(local[flow_columns]), run$sacsnow_sf, tolerance = 1e-12)
    tci_columns <- paste0("tci_", run$zone_names)
    expect_equal(as.matrix(local[tci_columns]), run$sacsnow_tci, tolerance = 1e-12)

    reaches <- c("MFNW1", "NFNW1", "NSSW1")
    # The helper must use the explicit model reach order even when the list
    # itself is in a different order.
    replay$run$upflow <- rev(run$upflow)
    routed <- prepare_routed_diagnostics(replay)
    expect_identical(names(routed$flow), c(names(replay$grid), reaches))
    expect_identical(grep("^routed_", names(routed$states), value = TRUE), paste0("routed_", reaches))
    expect_identical(grep("^k_storage_", names(routed$states), value = TRUE), paste0("k_storage_", reaches))
    expect_identical(routed$flow[names(replay$grid)], replay$grid)
    expect_equal(rowSums(routed$flow[reaches]), run$lagk_route, tolerance = 1e-12)
    direct <- nwsrfsr::lagk(run$dt_hours, run$upflow[reaches], run$pars, sum_routes = FALSE)
    expect_equal(as.matrix(routed$flow[reaches]), direct, tolerance = 1e-12)
    list(local = local[flow_columns], routed = routed)
  })
  expect_false(identical(results[[1L]]$local, results[[2L]]$local))
  expect_identical(results[[1L]]$routed, results[[2L]]$routed)
})

test_that("SNAI1 emits only routing diagnostics and checks the winning routed sum", {
  tmp <- tempfile("reports_snai1_routes_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  save_report_test_run(basin, "results_por_01", shift_sf = TRUE)
  replay <- prepare_outlet_replay(basin, "results_por_01")
  expect_true(is.null(prepare_local_diagnostics(replay)))
  expect_true(is.null(prepare_consuse_diagnostics(replay)))
  routed <- prepare_routed_diagnostics(replay)
  expect_identical(names(routed$flow), c(names(replay$grid), "SHYI1"))
  expect_identical(names(routed$states), c(names(replay$grid), "routed_SHYI1", "lag_time_SHYI1",
                                          "k_inflow_SHYI1", "k_storage_SHYI1"))
  expect_identical(routed$flow$SHYI1, replay$run$lagk_route)
  expect_false(identical(routed$flow$SHYI1, replay$instantaneous$sim_flow_cfs))
  replay$run$lagk_route <- replay$run$lagk_route + 1
  expect_error(prepare_routed_diagnostics(replay), "Routed flows do not sum.*SHYI1")
})

# Use explicit per-zone calls as the reference. Build their PET inputs from
# UTC timestamps and verify the derived net diversion against the saved outlet.
expect_consuse_replay <- function(replay, zones) {
  run <- replay$run
  outlet <- serialize(list(run$sim, replay$instantaneous, replay$daily), NULL)
  states <- prepare_consuse_diagnostics(replay)
  flow <- run$sacsnow_sf + if (run$upflow_logic) run$lagk_route else 0
  if (run$chanloss_logic) {
    flow <- nwsrfsr::chanloss(flow, run$forcings[1L], run$dt_hours, run$pars)
  }
  grid <- replay$grid
  daily <- nwsrfsr::sim_to_daily(flow, obs = FALSE, ts = grid, spinup_years = 0L)
  date_cols <- c("year", "month", "day")
  expect_identical(states[date_cols], daily[date_cols])

  timestamp <- ISOdatetime(grid$year, grid$month, grid$day, grid$hour, 0L, 0L, tz = "UTC")
  pet_dates <- as.Date(c(timestamp - 3600, tail(timestamp, 1L)), tz = "UTC")
  groups <- split(seq_along(pet_dates), format(pet_dates))
  groups <- groups[format(daily$date)]
  cu_vars <- c("qnat", "qadj", "qdiv", "qrfin", "qrfout", "qol", "qcd", "ce", "rfstor")
  labels <- as.vector(outer(zones, cu_vars, function(z, v) paste0(v, "_", z)))
  expect_identical(names(states), c(date_cols, labels))
  diversions <- lapply(zones, function(zone) {
    pet <- run$forcings[[zone]]$pet_mm
    samples <- c(pet, tail(pet, 1L))
    input <- daily[date_cols]
    input$flow <- daily$sim_cfs
    input$pet <- vapply(groups, function(rows) sum(samples[rows]), numeric(1L))
    pars <- run$pars[run$pars$zone == zone, ]
    expected <- nwsrfsr::consuse(input, pars, cfs = TRUE)
    for (name in cu_vars) {
      expect_equal(states[[paste0(name, "_", zone)]], expected[[name]],
                   tolerance = 1e-12, info = paste(zone, name))
    }
    expect_true(any(expected$qdiv > 0), zone)
    expected$qdiv - expected$qrfout
  })

  # The pinned package applies the daily net diversion to instantaneous flow
  # at the next day boundary, with midnight assigned to the previous interval.
  index <- pmin(findInterval(as.numeric(timestamp) - 1, as.numeric(daily$date + 1L) * 86400) + 1L,
                nrow(daily))
  expected_outlet <- pmax(flow - Reduce(`+`, diversions)[index], 0)
  expect_equal(expected_outlet, run$sim, tolerance = 1e-12)
  expect_identical(serialize(list(replay$run$sim, replay$instantaneous, replay$daily), NULL), outlet)
  states
}

test_that("SFLN2 CONSUSE states match explicit calls on the post-loss daily input", {
  tmp <- tempfile("reports_sfln2_cu_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  save_report_test_run(basin, "results_por_01")
  replay <- prepare_outlet_replay(basin, "results_por_01")
  expect_true(replay$run$chanloss_logic && replay$run$consuse_logic)
  states <- expect_consuse_replay(replay, "SFLN2-CU")
  expect_identical(make_date_key(states), make_date_key(replay$daily))
  expect_true(any(abs(states[["qadj_SFLN2-CU"]] - replay$daily$sim_flow_cfs) > 1e-6))
})

test_that("Two recognized CU zones retain separate states with routed inflow", {
  tmp <- tempfile("reports_two_cu_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  upstream <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  mapping <- test_model_mapping(basin)
  base <- parameter_table(mapping)
  cu <- base[base$zone == "SFLN2-CU", ]
  cu_file <- file.path(basin, "forcing_por_SFLN2-CU.csv")
  forcing <- read_csv_df(cu_file)
  unlink(cu_file)
  zones <- c("SFLN2-1-CU", "SFLN2-2-CU")
  cu_rows <- lapply(seq_along(zones), function(i) {
    write_csv_df(forcing, file.path(basin, paste0("forcing_por_", zones[i], ".csv")))
    rows <- transform(cu, zone = zones[i])
    area <- rows$name %in% c("zone_area", "area_km2")
    rows$value[area] <- rows$value[area] * c(0.35, 0.65)[i]
    rows
  })
  route <- parameter_table(test_model_mapping(upstream))
  route <- route[route$type == "lagk", ]
  limits <- mapping$limits[mapping$limits$zone != "SFLN2-CU", ]
  map <- build_parameter_map(rbind(base[base$zone != "SFLN2-CU", ], route, do.call(rbind, cu_rows)),
                             limits)

  # SNAI1's upstream record shares SFLN2's timestamps. Include it to exercise
  # pre-CU reconstruction with both local runoff and routed flow.
  stopifnot(file.copy(file.path(upstream, "upflow_SHYI1.csv"), basin))
  save_report_test_run(basin, "results_por_01", map, shift_sf = TRUE)
  replay <- prepare_outlet_replay(basin, "results_por_01")
  expect_true(replay$run$upflow_logic && replay$run$consuse_logic)
  states <- expect_consuse_replay(replay, zones)
  expect_identical(make_date_key(states), make_date_key(replay$daily))
  expect_false(identical(states[["qdiv_SFLN2-1-CU"]], states[["qdiv_SFLN2-2-CU"]]))
})

test_that("Native UH filenames and values follow the model timestep and UH sharing", {
  tmp <- tempfile("reports_native_uh_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  cases <- list(
    DSBT2 = list("1zone", 3L, "DSBT2-1", "ordinate"),
    WCHW1 = list("2zone", 6L, "WCHW1", "gamma"),
    WGCM8 = list("2zone", 6L, "WGCM8", "ordinate"),
    NRKW1 = list("2zone", 6L, c("NRKW1-1", "NRKW1-2"), "gamma"),
    FSSO3 = list("1zone", 6L, "FSSO3-1", "gamma")
  )

  for (name in names(cases)) {
    spec <- cases[[name]]
    basin <- copy_basin_inputs(REPO_ROOT, spec[[1L]], name, tmp)
    if (name == "DSBT2") {
      # A rain-only basin can run with monthly adjustment off and no FA rows.
      default_path <- file.path(basin, "pars_default.csv")
      defaults <- read_csv_df(default_path)
      write_csv_df(defaults[!defaults$type %in% c("fa", "fa_limit"), ], default_path)
    }
    limits <- read_csv_df(file.path(basin, "pars_limits.csv"))
    limits <- limits[!grepl("^(map|mat|pet|ptps)_", limits$name), ]
    save_report_test_run(basin, "results_por_01", test_model_mapping(basin, limits),
                         forcing_adj = "none")
    replay <- prepare_outlet_replay(basin, "results_por_01")
    run <- replay$run
    tables <- prepare_native_report_tables(replay)
    expect_identical(run$dt_hours, spec[[2L]])
    expect_identical(run$uh_type, spec[[4L]])
    files <- sprintf("uh_%dhr_%s.csv", spec[[2L]], spec[[3L]])
    expect_identical(grep("^uh_", names(tables), value = TRUE), files)
    expect_false("fa_factors.csv" %in% names(tables))

    for (i in seq_along(files)) {
      zone <- spec[[3L]][i]
      expect_identical(tables[[files[i]]], data.frame(y = run$uh[[zone]]))
      if (run$uh_type == "ordinate") {
        supplied <- run$pars[run$pars$type == "uh" & run$pars$zone == zone &
                              grepl("^uh_[0-9]+$", run$pars$name), ]
        index <- as.integer(sub("^uh_", "", supplied$name))
        expect_equal(tables[[files[i]]]$y, supplied$value[order(index)])
      }
    }
    if (name == "DSBT2") expect_identical(names(tables), files)

    if (name == "NRKW1") {
      # Build a synthetic one-hour run with real gamma ordinates for two UHs.
      # Each native column should be exported once, without changing its values.
      hourly <- structure(list(localflow_logic = TRUE, dt_hours = 1L,
                               uh_zone_names = run$uh_zone_names,
                               uh = nwsrfsr::uh_ordinates(run$pars, dt_hours = 1L)),
                          class = class(run))
      hourly_tables <- prepare_native_report_tables(list(run = hourly, settings = replay$settings))
      expect_identical(names(hourly_tables), c("uh_1hr_NRKW1-1.csv", "uh_1hr_NRKW1-2.csv"))
      for (i in seq_along(run$uh_zone_names)) {
        expect_identical(hourly_tables[[i]], data.frame(y = hourly$uh[[run$uh_zone_names[i]]]))
      }
    }
  }
})

test_that("FSSO3 monthly factors follow the saved selection and ADC uses the inverse curve", {
  tmp <- tempfile("reports_fsso3_tables_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  bounds <- read_csv_df(file.path(basin, "pars_limits.csv"))
  settings <- c("all", "pet", "none")
  for (i in seq_along(settings)) {
    selection <- settings[[i]]
    excluded <- c("^$", "^(map|mat)_", "^(map|mat|pet|ptps)_")[i]
    mapping <- test_model_mapping(basin, bounds[!grepl(excluded, bounds$name), ])
    run_dir <- sprintf("results_por_%02d", i)
    if (i == 1L) {
      save_report_test_run(basin, run_dir, mapping)
    } else {
      save_report_test_run(basin, run_dir, mapping, forcing_adj = selection)
    }
    replay <- prepare_outlet_replay(basin, run_dir)
    run <- replay$run
    tables <- prepare_native_report_tables(replay)
    expect_false("ptps" %in% names(run$forcing_raw[["FSSO3-1"]]))
    raw <- nwsrfsr::rsnwelev(run$forcing_raw["FSSO3-1"], run$pars, run$area_elev)
    expect_true(any(raw[["FSSO3-1"]]$ptps > 0))
    expect_identical(raw[["FSSO3-1"]]$ptps, run$forcings[["FSSO3-1"]]$ptps)

    # RSnwElev derives PTPS for all three runs. In the factors table PTPS
    # stays neutral, as do unselected MAP and MAT in the PET-only run.
    files <- c("uh_6hr_FSSO3-1.csv", "adc_FSSO3-1.csv")
    if (selection == "none") {
      expect_identical(sort(names(tables)), sort(files))
    } else {
      expect_identical(sort(names(tables)), sort(c(files, "fa_factors.csv")))
      types <- if (selection == "all") c("map", "mat", "pet") else "pet"
      direct <- nwsrfsr::fa_adj_nwrfc(6L, raw, run$pars, adjust = types)
      factors <- tables[["fa_factors.csv"]]
      expect_identical(names(factors), c("month", "map_fac", "mat_fac", "pet_fac", "ptps_fac"))
      expect_identical(factors$month, seq_len(12L))
      for (type in types) {
        expect_identical(factors[[paste0(type, "_fac")]], round(direct[[paste0(type, "_adj")]], 4L))
      }
      expect_identical(factors$ptps_fac, rep(1, 12L))
      if (selection == "pet") {
        expect_identical(factors$map_fac, rep(1, 12L))
        expect_identical(factors$mat_fac, rep(0, 12L))
      }
    }

    # Legacy inverse table values for the FSSO3 midpoint coefficients.
    adc <- tables[["adc_FSSO3-1.csv"]]
    expect_identical(names(adc), c("We_Ai", "As"))
    expect_identical(adc$We_Ai, seq(0, 1, by = 0.1))
    expect_equal(adc$As, c(0.6940, 0.9127, 0.9382, 0.9533, 0.9643, 0.9728,
                           0.9799, 0.9859, 0.9911, 0.9958, 1))
  }

  # For a linear snow curve the zero target would reach zero without the floor.
  expect_identical(round(inverse_adc_table(c(0.5, 1, 1))$As[1L], 4L), 0.05)
})

test_that("NRKW1 reports selected forcing factors and bounded LAG-K values in reach order", {
  tmp <- tempfile("reports_nrkw1_tables_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "NRKW1", tmp)
  limits <- read_csv_df(file.path(basin, "pars_limits.csv"))
  limits <- limits[!grepl("^(mat|pet)_", limits$name), ]
  save_report_test_run(basin, "results_por_01", test_model_mapping(basin, limits),
                       forcing_adj = "ptps,map")
  replay <- prepare_outlet_replay(basin, "results_por_01")
  run <- replay$run
  # Reversing the input list should not change the model's zone order.
  replay$run$forcing_raw <- rev(run$forcing_raw)
  tables <- prepare_native_report_tables(replay)
  direct <- nwsrfsr::fa_adj_nwrfc(6L, run$forcing_raw[run$zone_names], run$pars,
                                 adjust = c("map", "ptps"))
  expect_identical(tables[["fa_factors.csv"]],
                   data.frame(month = 1:12, map_fac = round(direct$map_adj, 4L), mat_fac = 0, pet_fac = 1,
                              ptps_fac = round(direct$ptps_adj, 4L)))

  reaches <- c("MFNW1", "NFNW1", "NSSW1")
  table <- tables[["lagk_tables.csv"]]
  expect_identical(names(table), unlist(lapply(reaches, paste0, "_", c("Q", "lag", "k"))))
  expect_identical(nrow(table), 11L)
  ndq <- (0:10) / 10
  for (reach in reaches) {
    pars <- run$pars[run$pars$type == "lagk" & run$pars$zone == reach, ]
    p <- setNames(pars$value, pars$name)
    # At the midpoint the lag curve is 0.55 - 0.5 x - 0.5 x^2 and the K
    # curve is constant at 0.5, before bounding and scaling to hours.
    lag_fraction <- pmax(0, 0.55 - 0.5 * ndq - 0.5 * ndq^2)
    expect_equal(table[[paste0(reach, "_Q")]], seq(p[["lagk_qmin"]], p[["lagk_qmax"]],
                                                 length.out = 11L))
    expect_equal(table[[paste0(reach, "_lag")]],
                 p[["lagk_lagmin"]] + lag_fraction * (p[["lagk_lagmax"]] - p[["lagk_lagmin"]]))
    expect_equal(table[[paste0(reach, "_k")]], rep(mean(p[c("lagk_kmin", "lagk_kmax")]), 11L))
  }

  # A steeper K curve exercises both clipping limits exactly at the endpoints.
  pars <- run$pars[run$pars$type == "lagk" & run$pars$zone == "MFNW1", ]
  pars$value[match(paste0("ktbl_", letters[1:4]), pars$name)] <- c(1, 1, -0.2, 0)
  k <- lagk_report_table(pars, "MFNW1")$MFNW1_k
  expect_identical(k[c(1L, 11L)], pars$value[match(c("lagk_kmin", "lagk_kmax"), pars$name)])
})

test_that("SNAI1 native tables omit local outputs", {
  tmp <- tempfile("reports_snai1_tables_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  save_report_test_run(basin, "results_por_01")
  tables <- prepare_native_report_tables(prepare_outlet_replay(basin, "results_por_01"))
  expect_identical(names(tables), "lagk_tables.csv")
  expect_identical(names(tables[["lagk_tables.csv"]]), c("SHYI1_Q", "SHYI1_lag", "SHYI1_k"))
})
