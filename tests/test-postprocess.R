# Exercise saved-winner replay through the CLI with disposable example basins.
cat("\n=== test-postprocess.R ===\n")

# Compare the exported keys and flows with the public model calls. Read each
# fold directly from the fixture so the reference does not use the report splitter.
expect_postprocessed_outlet <- function(basin, run_dir, shift_sf, forcing_adj, fold_grid = NULL) {
  run <- nwsrfsr::nwsrfs_run(basin, run_dir, shift_sf = shift_sf, forcing_adj = forcing_adj,
                             return_inst = TRUE)
  time_cols <- c("year", "month", "day", "hour")
  date_cols <- head(time_cols, -1L)
  series <- if (run$localflow_logic) run$forcings else run$upflow
  grid <- series[[1L]][time_cols]
  daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
  expected <- list(daily = daily[date_cols], inst = grid)
  expected$daily$sim_flow_cfs <- daily$sim_cfs
  expected$inst$sim_flow_cfs <- run$sim
  for (type in names(expected)) {
    ref <- expected[[type]]
    cols <- setdiff(names(ref), "sim_flow_cfs")
    in_fold <- rep(FALSE, nrow(ref))
    if (!is.null(fold_grid)) in_fold <- make_date_key(ref, cols) %in% make_date_key(fold_grid, cols)
    periods <- list(optimal = !in_fold)
    if (!is.null(fold_grid)) periods$validation <- in_fold
    suffix <- if (type == "daily") "daily.csv" else sprintf("%dhr_inst.csv", run$dt_hours)
    for (period in names(periods)) {
      file <- paste0(period, "_", suffix)
      exported <- read_csv_df(file.path(basin, run_dir, file))
      expected_cols <- c(names(ref), "flow_cfs", if (type == "daily") "imputed")
      expect_identical(names(exported), expected_cols, file)
      keep <- periods[[period]]
      expect_identical(make_date_key(exported, cols), make_date_key(ref[keep, ], cols), file)
      expect_equal(exported$sim_flow_cfs, ref$sim_flow_cfs[keep], info = file)
    }
  }
  run
}

expect_report_inventory <- function(path, expected, before) {
  expect_identical(sort(setdiff(list.files(path, recursive = TRUE), before)), sort(expected))
}

test_that("postprocess.R replays mixed timesteps, timing and forcing settings in one invocation", {
  tmp <- tempfile("pp_test_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  fsso <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  dsbt <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  snai <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  por <- "results_por_01"
  cv <- "results_cv_1_01"

  # FSSO3 uses actual controller winners with opposite timing and monthly
  # forcing selections. Keep the second basin's three-hour ordinates fixed.
  rc <- c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp, "--basin", "FSSO3",
          "--objfun", "kge_NULL", "--iterations", "5", "--num_cores", "2", "--overwrite")
  for (args in list(c("--seed", "11"),
                    c("--cvfold", "1", "--seed", "12", "--shift_sf", "--forcing_adj", "pet"))) {
    result <- run_rscript(c(rc, args))
    expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))
  }
  save_report_test_run(dsbt, por, forcing_adj = "none")
  save_report_test_run(dsbt, cv, shift_sf = TRUE, forcing_adj = "none")
  save_report_test_run(snai, cv, shift_sf = TRUE)
  dirs <- c(file.path(fsso, c(por, cv)), file.path(dsbt, c(por, cv)), file.path(snai, cv))
  inventories <- lapply(dirs, list.files, recursive = TRUE)

  # A single invocation must use each directory's settings and handle a run
  # name absent from one basin without skipping the basin's other run.
  result <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp,
                          "--basins", "FSSO3", "DSBT2", "SNAI1", "--run", por, cv))
  expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))

  pdfs <- c("scatter.pdf", "annual_hydrographs.pdf", "daily_cyclical.pdf", "monthly.pdf")
  plots <- file.path("plots", pdfs)
  cv_plots <- c(plots, file.path("plots_valid", pdfs))
  fsso_tables <- c("optimal_daily.csv", "optimal_6hr_inst.csv", "optimal_states_6hr.csv",
                   "adc_FSSO3-1.csv", "uh_6hr_FSSO3-1.csv", "fa_factors.csv")
  dsbt_tables <- c("optimal_daily.csv", "optimal_3hr_inst.csv", "optimal_states_3hr.csv",
                   "uh_3hr_DSBT2-1.csv")
  snai_tables <- c("optimal_daily.csv", "optimal_6hr_inst.csv", "optimal_routed_flow.csv",
                   "optimal_routed_states.csv", "lagk_tables.csv")
  expected <- list(c(fsso_tables, plots),
                   c(fsso_tables, cv_plots, "validation_daily.csv", "validation_6hr_inst.csv",
                     "validation_states_6hr.csv"),
                   c(dsbt_tables, plots),
                   c(dsbt_tables, cv_plots, "validation_daily.csv", "validation_3hr_inst.csv",
                     "validation_states_3hr.csv"),
                   c(snai_tables, cv_plots, "validation_daily.csv", "validation_6hr_inst.csv",
                     "validation_routed_flow.csv", "validation_routed_states.csv"))
  for (i in seq_along(dirs)) {
    expect_report_inventory(dirs[i], expected[[i]], inventories[[i]])
    expect_true(all(file.size(file.path(dirs[i], grep("\\.pdf$", expected[[i]], value = TRUE))) > 500))
  }
  expect_false(dir.exists(file.path(fsso, por, "plots_valid")))

  fsso_fold <- read_csv_df(file.path(fsso, "forcing_validation_cv_1_FSSO3-1.csv"))
  fsso_por <- expect_postprocessed_outlet(fsso, por, FALSE, TRUE)
  fsso_cv <- expect_postprocessed_outlet(fsso, cv, TRUE, "pet", fsso_fold)
  for (i in 1:2) {
    run <- list(fsso_por, fsso_cv)[[i]]
    raw <- nwsrfsr::rsnwelev(run$forcing_raw[run$zone_names], run$pars, run$area_elev)
    types <- if (i == 1L) c("map", "mat", "pet") else "pet"
    factors <- nwsrfsr::fa_adj_nwrfc(6L, raw, run$pars, adjust = types)
    exported <- read_csv_df(file.path(dirs[i], "fa_factors.csv"))
    expect_identical(names(exported), c("month", "map_fac", "mat_fac", "pet_fac", "ptps_fac"))
    expect_identical(exported$month, 1:12)
    expect_equal(exported[-1L], round(factors, 4L))
    expect_true(all(exported$ptps_fac == 1))
    if (i == 2L) expect_true(all(exported$map_fac == 1 & exported$mat_fac == 0))
    expect_equal(read_csv_df(file.path(dirs[i], "uh_6hr_FSSO3-1.csv"))$y,
                 run$uh[["FSSO3-1"]])
  }

  dsbt_fold <- read_csv_df(file.path(dsbt, "forcing_validation_cv_1_DSBT2-1.csv"))
  dsbt_por <- expect_postprocessed_outlet(dsbt, por, FALSE, FALSE)
  dsbt_cv <- expect_postprocessed_outlet(dsbt, cv, TRUE, FALSE, dsbt_fold)
  for (i in 3:4) {
    run <- list(dsbt_por, dsbt_cv)[[i - 2L]]
    expect_equal(read_csv_df(file.path(dirs[i], "uh_3hr_DSBT2-1.csv"))$y,
                 run$uh[["DSBT2-1"]])
    # Rain-only output retains soil states and uses the winning local UH flow.
    periods <- if (i == 3L) "optimal" else c("optimal", "validation")
    for (period in periods) {
      states <- read_csv_df(file.path(dirs[i], paste0(period, "_states_3hr.csv")))
      inst <- read_csv_df(file.path(dirs[i], paste0(period, "_3hr_inst.csv")))
      cols <- c("year", "month", "day", "hour")
      expect_identical(states[cols], inst[cols])
      expect_equal(states[["flow_DSBT2-1"]], inst$sim_flow_cfs)
      expect_true("uztwc_DSBT2-1" %in% names(states))
      expect_false(any(grepl("^(swe|ptps|aesc)_", names(states))))
    }
  }
  dsbt_daily <- read_csv_df(file.path(dirs[3L], "optimal_daily.csv"))
  expect_identical(head(make_date_key(dsbt_daily), 1L), 20001001)
  expect_identical(tail(make_date_key(dsbt_daily), 1L), 20250929)
  expect_true(is.na(dsbt_daily$flow_cfs[make_date_key(dsbt_daily) == 20170307]))

  snai_fold <- read_csv_df(file.path(snai, "validation_cv_1.csv"))
  routed <- expect_postprocessed_outlet(snai, cv, TRUE, TRUE, snai_fold)
  valid_flow <- read_csv_df(file.path(dirs[5L], "validation_routed_flow.csv"))
  valid_states <- read_csv_df(file.path(dirs[5L], "validation_routed_states.csv"))
  cols <- c("year", "month", "day", "hour")
  keys <- make_date_key(routed$upflow[[1L]], cols)
  index <- keys %in% make_date_key(snai_fold, cols)
  expect_identical(make_date_key(valid_flow, cols), keys[index])
  expect_identical(valid_flow[cols], valid_states[cols])
  expect_equal(valid_flow$SHYI1, routed$lagk_route[index])
})

test_that("postprocess.R validates saved settings before writing any reports", {
  tmp <- tempfile("pp_bad_step_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  run_dir <- "results_por_01"
  save_report_test_run(basin, run_dir, forcing_adj = "none")
  settings <- file.path(basin, run_dir, "run_settings.txt")
  writeLines(sub("^dt_hours: 3$", "dt_hours: 6", readLines(settings)), settings)
  result <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "DSBT2"))
  expect_identical(result$status, 1L)
  expect_true(any(grepl("DSBT2.*results_por_01.*saved dt_hours 6.*inferred dt_hours 3", result$output)))
  expect_identical(list.files(file.path(basin, run_dir)), c("pars_optimal.csv", "run_settings.txt"))
})

test_that("postprocess.R rejects numbered CU names that the model does not recognize", {
  tmp <- tempfile("pp_bad_cu_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  run_dir <- "results_por_01"
  save_report_test_run(basin, run_dir)
  # Rename both the parameters and forcing so the public API gets far enough
  # to disable CU. Replay must diagnose it before publishing outlet reports.
  path <- file.path(basin, run_dir, "pars_optimal.csv")
  pars <- read_csv_df(path)
  pars$zone[pars$zone == "SFLN2-CU"] <- "SFLN2-CU1"
  pars$p_name <- paste0(pars$name, "_", pars$zone)
  write_csv_df(pars, path)
  stopifnot(file.rename(file.path(basin, "forcing_por_SFLN2-CU.csv"),
                        file.path(basin, "forcing_por_SFLN2-CU1.csv")))
  result <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "SFLN2"))
  expect_identical(result$status, 1L)
  expect_true(any(grepl("SFLN2.*CONSUSE is disabled.*SFLN2-CU1", result$output)))
  expect_identical(list.files(file.path(basin, run_dir)), c("pars_optimal.csv", "run_settings.txt"))
})

test_that("postprocess.R preserves the winning outlet and splits both recognized CU state histories", {
  tmp <- tempfile("pp_2cu_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  mapping <- test_model_mapping(basin)
  base <- parameter_table(mapping)
  original <- file.path(basin, "forcing_por_SFLN2-CU.csv")
  pet_forcing <- read_csv_df(original)
  unlink(original)
  zones <- c("SFLN2-1-CU", "SFLN2-2-CU")
  cu_rows <- lapply(seq_along(zones), function(i) {
    write_csv_df(pet_forcing, file.path(basin, paste0("forcing_por_", zones[i], ".csv")))
    rows <- transform(base[base$zone == "SFLN2-CU", ], zone = zones[i])
    area <- rows$name %in% c("zone_area", "area_km2")
    rows$value[area] <- rows$value[area] * c(0.35, 0.65)[i]
    rows
  })
  mapping <- build_parameter_map(rbind(base[base$zone != "SFLN2-CU", ], do.call(rbind, cu_rows)),
                                 mapping$limits[mapping$limits$zone != "SFLN2-CU", ])
  run_dir <- "results_cv_1_01"
  save_report_test_run(basin, run_dir, mapping, shift_sf = TRUE)
  output <- file.path(basin, run_dir)
  before <- list.files(output, recursive = TRUE)
  result <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "SFLN2"))
  expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))
  reports <- c("optimal_6hr_inst.csv", "optimal_daily.csv", "optimal_states_6hr.csv",
               "optimal_consuse_states.csv", "validation_6hr_inst.csv", "validation_daily.csv",
               "validation_states_6hr.csv", "validation_consuse_states.csv", "fa_factors.csv")
  # Both CU zones also run SNOW-17 and local runoff in this fixture, so each
  # has its own ADC and UH export as well as its daily CU state columns.
  local_zones <- c("SFLN2-1", "SFLN2-2", zones)
  reports <- c(reports, sprintf("adc_%s.csv", local_zones), sprintf("uh_6hr_%s.csv", local_zones))
  pdfs <- c("scatter.pdf", "annual_hydrographs.pdf", "daily_cyclical.pdf", "monthly.pdf")
  expect_report_inventory(output, c(reports, file.path("plots", pdfs), file.path("plots_valid", pdfs)),
                          before)

  fold <- read_csv_df(file.path(basin, "forcing_validation_cv_1_SFLN2-1.csv"))
  run <- expect_postprocessed_outlet(basin, run_dir, TRUE, TRUE, fold)
  expect_true(run$consuse_logic && run$chanloss_logic)

  # Independently reconstruct each CU state table from the pre-diversion flow.
  # The outlet comparison above uses sim_to_daily() on the post-CU package run.
  grid <- run$forcings[[1L]][c("year", "month", "day", "hour")]
  pre_cu <- nwsrfsr::chanloss(run$sacsnow_sf, run$forcings[1L], run$dt_hours, run$pars)
  daily <- nwsrfsr::sim_to_daily(pre_cu, ts = grid, obs = FALSE, spinup_years = 0L)
  time <- ISOdatetime(grid$year, grid$month, grid$day, grid$hour, 0, 0, tz = "UTC")
  pet_day <- format(c(time - 3600, tail(time, 1L)), "%Y-%m-%d", tz = "UTC")
  groups <- split(seq_along(pet_day), pet_day)[format(daily$date)]
  days <- daily[c("year", "month", "day")]
  expected <- lapply(zones, function(zone) {
    pet <- run$forcings[[zone]]$pet_mm
    samples <- c(pet, tail(pet, 1L))
    input <- cbind(days, flow = daily$sim_cfs, pet = vapply(groups, function(i) sum(samples[i]), 0))
    nwsrfsr::consuse(input, run$pars[run$pars$zone == zone, ], cfs = TRUE)
  })
  expect_true(all(vapply(expected, function(x) any(x$qdiv > 0), logical(1L))))
  expect_false(identical(expected[[1L]]$qdiv, expected[[2L]]$qdiv))
  in_fold <- make_date_key(days) %in% make_date_key(fold)
  for (period in c("optimal", "validation")) {
    states <- read_csv_df(file.path(output, paste0(period, "_consuse_states.csv")))
    vars <- setdiff(names(expected[[1L]]), names(days))
    labels <- as.vector(outer(zones, vars, function(z, v) paste0(v, "_", z)))
    expect_identical(names(states), c(names(days), labels))
    keep <- in_fold == (period == "validation")
    expect_identical(make_date_key(states), make_date_key(days[keep, ]))
    for (i in seq_along(zones)) {
      for (var in vars) {
        expect_equal(states[[paste0(var, "_", zones[i])]], expected[[i]][[var]][keep])
      }
    }
  }
})

test_that("postprocess.R skips plots when a fold has no eligible daily pairs", {
  tmp <- tempfile("pp_empty_val_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)

  # Leave actual observations in the warmup only. The CSV must retain those
  # pairs while the performance plots require finite post-warmup pairs.
  fold <- read_csv_df(file.path(basin, "forcing_validation_cv_1_FSSO3-1.csv"))
  obs_path <- file.path(basin, "flow_daily_FSSO3.csv")
  obs <- read_csv_df(obs_path)
  keys <- make_date_key(obs)
  warmup_days <- head(unique(make_date_key(fold)), 365L)
  obs$flow_cfs[keys %in% make_date_key(fold) & !keys %in% warmup_days] <- NA_real_
  write_csv_df(obs, obs_path)

  run_dir <- "results_cv_1_01"
  cv <- file.path(basin, run_dir)
  save_report_test_run(basin, run_dir)
  # Historical six-hour settings default to shift_sf = TRUE and all adjustments.
  writeLines("Objective Function: kge_NULL", file.path(cv, "run_settings.txt"))

  result <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "FSSO3"))
  expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))
  expect_true(any(grepl("skipping plots", result$output, fixed = TRUE)))
  expect_true(any(grepl("shift_sf", result$output, fixed = TRUE)))
  expect_postprocessed_outlet(basin, run_dir, TRUE, TRUE, fold)
  valid <- read_csv_df(file.path(cv, "validation_daily.csv"))
  expect_true(any(is.finite(valid$flow_cfs)))
  expect_true(all(make_date_key(valid[is.finite(valid$flow_cfs), ]) %in% warmup_days))
  expect_true(dir.exists(file.path(cv, "plots_valid")))
  expect_identical(list.files(file.path(cv, "plots_valid")), character())
  expect_true(file.size(file.path(cv, "plots", "scatter.pdf")) > 500)
})
