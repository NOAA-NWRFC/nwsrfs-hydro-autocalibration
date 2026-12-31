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
  routed <- prepare_routed_diagnostics(replay)
  expect_identical(names(routed$flow), c(names(replay$grid), "SHYI1"))
  expect_identical(names(routed$states), c(names(replay$grid), "routed_SHYI1", "lag_time_SHYI1",
                                          "k_inflow_SHYI1", "k_storage_SHYI1"))
  expect_identical(routed$flow$SHYI1, replay$run$lagk_route)
  expect_false(identical(routed$flow$SHYI1, replay$instantaneous$sim_flow_cfs))
  replay$run$lagk_route <- replay$run$lagk_route + 1
  expect_error(prepare_routed_diagnostics(replay), "Routed flows do not sum.*SHYI1")
})
