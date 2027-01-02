# Full-record verification matrix for the eight shipped configurations.
# Each stage uses disposable basin inputs and reports failures by basin.
# Enable with NWSRFS_TEST_CONFIGURATIONS=1 Rscript tests/run-tests.R.

cat("\n=== test-configurations.R ===\n")

configuration_cases <- list(
  DSBT2 = list(folder = "1zone", dt = 3L, steps = 73052L, folds = 3L, forcing = "none",
               flags = "localflow_logic", zones = "DSBT2-1", uh = "DSBT2-1", type = "ordinate"),
  FSSO3 = list(folder = "1zone", dt = 6L, steps = 62820L, folds = 4L, forcing = "all",
               flags = c("localflow_logic", "snow17_logic", "area_elev_logic"),
               zones = "FSSO3-1", uh = "FSSO3-1", type = "gamma"),
  NRKW1 = list(folder = "2zone", dt = 6L, steps = 62820L, folds = 4L, forcing = "pet,ptps",
               flags = c("localflow_logic", "upflow_logic", "snow17_logic", "ptps_logic"),
               zones = c("NRKW1-1", "NRKW1-2"), uh = c("NRKW1-1", "NRKW1-2"), type = "gamma",
               reaches = c("MFNW1", "NFNW1", "NSSW1")),
  SAKW1 = list(folder = "2zone", dt = 6L, steps = 62820L, folds = 4L, forcing = "all",
               flags = c("localflow_logic", "upflow_logic", "snow17_logic", "area_elev_logic"),
               zones = c("SAKW1-1", "SAKW1-2"), uh = c("SAKW1-1", "SAKW1-2"), type = "gamma",
               reaches = "WCHW1"),
  SFLN2 = list(folder = "2zone", dt = 6L, steps = 62828L, folds = 4L, forcing = "all",
               flags = c("localflow_logic", "chanloss_logic", "consuse_logic", "snow17_logic", "ptps_logic"),
               zones = c("SFLN2-1", "SFLN2-2", "SFLN2-CU"), uh = c("SFLN2-1", "SFLN2-2", "SFLN2-CU"),
               type = "gamma"),
  WCHW1 = list(folder = "2zone", dt = 6L, steps = 62820L, folds = 4L, forcing = "all",
               flags = c("localflow_logic", "snow17_logic", "ptps_logic", "shared_uh_logic"),
               zones = c("WCHW1-1", "WCHW1-2"), uh = "WCHW1", type = "gamma"),
  WGCM8 = list(folder = "2zone", dt = 6L, steps = 62820L, folds = 4L, forcing = "all",
               flags = c("localflow_logic", "snow17_logic", "ptps_logic", "shared_uh_logic"),
               zones = c("WGCM8-1", "WGCM8-2"), uh = "WGCM8", type = "ordinate"),
  SNAI1 = list(folder = "routing_reach", dt = 6L, steps = 62828L, folds = 4L, forcing = "all",
               flags = c("upflow_logic", "chanloss_logic"), reaches = "SHYI1")
)

configuration_inst_cols <- c("year", "month", "day", "hour")
# CSV decimal serialization and Fortran calculations can differ in the final
# digits. Use a relative tolerance for numeric model values, with exact tests
# for missing positions, identifiers, timestamps, masks and repeated updates.
expect_configuration_numeric <- function(actual, expected, info = "") {
  expect_identical(unname(is.na(actual)), unname(is.na(expected)), info)
  expect_equal(actual, expected, tolerance = 1e-10, info = info)
}

# Preserve the stage label even when the model or CLI itself raises an error.
configuration_stage <- function(stage, code) {
  tryCatch(force(code), error = function(e) {
    stop(stage, ": ", conditionMessage(e), call. = FALSE)
  })
}

configuration_grid <- function(basin, case) {
  sources <- list.files(basin, "^(forcing_por_|upflow_).*\\.csv$", full.names = TRUE)
  grid <- read_csv_df(sources[1L])[configuration_inst_cols]
  expect_identical(nrow(grid), case$steps)
  for (source in sources[-1L]) {
    expect_identical(read_csv_df(source)[configuration_inst_cols], grid, basename(source))
  }
  grid
}

configuration_folds <- function(basin, case, grid) {
  paths <- list.files(basin, "^(forcing_)?validation_cv_[0-9]+([_.])", full.names = TRUE)
  found <- sort(unique(as.integer(sub("^.*validation_cv_([0-9]+)[_.].*$", "\\1", basename(paths)))))
  expect_identical(found, seq_len(case$folds))
  folds <- lapply(found, function(i) {
    files <- paths[grepl(paste0("validation_cv_", i, "[_.]"), basename(paths))]
    expected <- read_csv_df(files[1L])
    got <- read_cv_fold(basin, i, grid)
    for (path in files) {
      raw <- read_csv_df(path)
      # Some inputs supply one file per local zone. Each supplied file must
      # identify exactly the same fold and contain no repeated timestamps.
      expect_identical(anyDuplicated(make_date_key(raw, configuration_inst_cols)), 0L, basename(path))
      if (basename(basin) == "SNAI1") expect_identical(names(raw), configuration_inst_cols)
      expect_identical(sort(make_date_key(raw, configuration_inst_cols)), sort(got$inst), basename(path))
    }
    expect_identical(sort(got$daily), sort(unique(make_date_key(expected))))
    got
  })
  keys <- unlist(lapply(folds, `[[`, "inst"), use.names = FALSE)
  expect_identical(sort(keys), sort(make_date_key(grid, configuration_inst_cols)))
  folds
}

expect_configuration_model <- function(run, case, grid) {
  expect_identical(run$dt_hours, case$dt)
  flags <- RUN_COMPONENT_FLAGS[vapply(RUN_COMPONENT_FLAGS, function(key) isTRUE(run[[key]]), logical(1L))]
  expect_identical(sort(flags), sort(case$flags))
  expect_identical(as.character(run$zone_names), as.character(case$zones))
  expect_identical(as.character(run$uh_zone_names), as.character(case$uh))
  expect_identical(as.character(run$upflow_names), as.character(case$reaches))
  expect_identical(run$uh_type, case$type)
  for (source in c(run$forcings, run$upflow)) {
    expect_identical(source[configuration_inst_cols], grid)
  }
}

# Independently select scoring rows using the reference cutoff dates from the
# design and the supplied fold keys. Use the shared observation cleaner for
# invalid or duplicate observations, but do the joins and score here.
configuration_scoring_reference <- function(run, grid, basin, withheld, objective) {
  daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
  name <- basename(basin)
  series <- list(daily = daily[c("year", "month", "day")], instantaneous = grid)
  masks <- list()
  for (kind in names(series)) {
    df <- series[[kind]]
    inst <- kind == "instantaneous"
    cols <- names(df)
    keys <- make_date_key(df, cols)
    cutoff <- if (name == "DSBT2") {
      if (inst) 2001093012 else 20011001
    } else {
      if (inst) 1980093000 else 19800930
    }
    observations <- if (inst) run$inst_flow else run$daily_flow
    observations <- suppressWarnings(clean_observed_outlet(
      observations, name, file.path(basin, paste0("flow_", kind, "_", name, ".csv"))
    ))
    obs_index <- if (is.null(observations)) rep(NA_integer_, length(keys)) else
      match(keys, make_date_key(observations, cols))
    observed <- as.numeric(observations$flow_cfs[obs_index])
    if (is.null(observations)) observed <- rep(NA_real_, length(keys))
    fold_keys <- if (inst) withheld$inst else withheld$daily
    mask <- list(obs_index = obs_index, observed = is.finite(observed), eligible = keys >= cutoff,
                 validation = keys %in% fold_keys)
    mask$calibration <- mask$eligible & !mask$validation
    masks[[kind]] <- mask
    df$flow_cfs <- observed
    df$sim_flow_cfs <- if (inst) run$sim else daily$sim_cfs
    series[[kind]] <- df
  }
  masks$daily$start_index <- match(make_date_key(daily), make_date_key(grid))
  score <- objective(series$daily[masks$daily$calibration, ],
                     if (!is.null(run$inst_flow)) series$instantaneous[masks$instantaneous$calibration, ])
  list(masks = masks, score = as.numeric(score), series = series)
}

# Compare complete simulations against fresh parameter CSVs using both timing
# options. A replayed update of A after B must exactly reproduce the first A.
configuration_update_parity <- function(basin, case, grid, withheld, shift_sf) {
  model <- with_model_test_stage(basin, function(stage) {
    suppressWarnings(initialize_model_run(basin, stage, test_model_mapping(basin),
                                          shift_sf, case$forcing))
  })
  expect_configuration_model(model$run, case, grid)
  snapshot <- serialize(model$run, NULL)
  ctx <- suppressWarnings(prepare_candidate_context(model, basin, "kge_NULL", obj_funs, fold = 1L))
  plan_snapshot <- serialize(ctx$plan, NULL)
  candidates <- lapply(c(0.4, 0.6), function(frac) candidate_at_fraction(ctx$mapping, frac))
  previous <- NULL
  first <- NULL
  scores <- numeric(3L)
  for (i in 1:3) {
    candidate <- candidates[[c(1L, 2L, 1L)[i]]]
    configuration_stage(paste("candidate", c("A", "B", "A again")[i]), {
      updated <- nwsrfsr::update_pars(ctx$baseline, parameter_updates(ctx$mapping, candidate))
      evaluated_sim <- nwsrfsr::nwsrfs_eval(ctx$plan, parameter_update_values(ctx$mapping, candidate))
      expect_identical(evaluated_sim, updated$sim, "prepared plan vs update_pars")
      fresh <- fresh_candidate_run(basin, ctx$mapping, candidate, shift_sf, case$forcing)
      expect_configuration_model(updated, case, grid)
      expect_configuration_model(fresh, case, grid)
      expect_configuration_numeric(updated$sim, fresh$sim, "instantaneous outlet")
      expect_identical(updated$daily_flow, fresh$daily_flow)
      expect_identical(updated$inst_flow, fresh$inst_flow)
      daily_up <- nwsrfsr::sim_to_daily(updated, obs = FALSE, spinup_years = 0L)
      daily_fresh <- nwsrfsr::sim_to_daily(fresh, obs = FALSE, spinup_years = 0L)
      expect_identical(daily_up$date, daily_fresh$date)
      expect_configuration_numeric(daily_up$sim_cfs, daily_fresh$sim_cfs, "daily outlet")
      reference <- configuration_scoring_reference(fresh, grid, basin, withheld, ctx$objective)
      for (key in names(reference$masks)) {
        expect_identical(ctx$masks[[key]], reference$masks[[key]], key)
      }
      scores[i] <- evaluate_candidate(candidate, ctx)[["obj_fun"]]
      expect_true(is.finite(scores[i]))
      expect_configuration_numeric(scores[i], reference$score, "candidate score")

      if (isTRUE(updated$area_elev_logic)) {
        ptps <- lapply(updated$forcings, `[[`, "ptps")
        expect_configuration_numeric(ptps, lapply(fresh$forcings, `[[`, "ptps"), "derived PTPS")
        if (i == 2L) {
          # Both pxtemp and talr move between candidates. SAKW1's two weather
          # records must each be retyped using their own snow-line parameters.
          for (zone in case$zones) expect_false(identical(ptps[[zone]], previous[[zone]]), zone)
        }
        previous <- ptps
      }
      if (isTRUE(updated$consuse_logic)) {
        expect_identical(updated$pars$value[match("uztwm_SFLN2-CU", updated$pars$p_name)],
                         updated$pars$value[match("uztwm_SFLN2-1", updated$pars$p_name)])
        expect_configuration_numeric(updated$chanloss_table, fresh$chanloss_table)
      }
      if (i == 1L) first <- updated$sim
      if (i == 3L) expect_identical(updated$sim, first)
    })
  }
  expect_identical(scores[1L], scores[3L])
  expect_false(identical(scores[1L], scores[2L]))
  expect_identical(serialize(ctx$baseline, NULL), snapshot)
  expect_identical(serialize(ctx$plan, NULL), plan_snapshot)
  first
}

configuration_cli <- function(script, args, env = character()) {
  result <- run_rscript(c(file.path(REPO_ROOT, script), args), env = env)
  expect_identical(result$status, 0L, paste(tail(result$output, 16L), collapse = "\n"))
  result$output
}

# Execute the actual controller with a small fixed budget. Use one worker for
# POR and two for CV, keeping the recorded timing and forcing choices compatible.
configuration_calibrate <- function(basin, case, fold, shift_sf, backend) {
  workers <- if (fold == 0L) "1" else "2"
  name <- if (fold == 0L) "results_por_01" else sprintf("results_cv_%d_01", fold)
  configuration_cli("run-controller.R",
    c("--dir", dirname(basin), "--basin", basename(basin), "--objfun", "kge_NULL",
      "--iterations", "5", "--seed", "229", "--num_cores", workers, "--forcing_adj", case$forcing,
      if (shift_sf) "--shift_sf", if (fold != 0L) c("--cvfold", fold)),
    env = c(NWSRFS_CLUSTER_TYPE = backend)
  )
  name
}

# Check the saved winner against its last unrounded trace score and the CSV
# reports. Use explicit reference masks for every split, including warmup rows
# in exports but excluding them in the score calculation.
expect_configuration_winner <- function(basin, case, grid, run_dir, withheld, shift_sf) {
  path <- file.path(basin, run_dir)
  replay <- suppressWarnings(prepare_outlet_replay(basin, run_dir))
  run <- replay$run
  settings <- replay$settings
  expect_identical(settings$shift_sf, shift_sf)
  expect_identical(settings$dt_hours, case$dt)
  expect_identical(settings$forcing_adj, case$forcing)
  expect_identical(settings$objective_function, "kge_NULL")
  expect_identical(settings$nwsrfsr_version, "1.1.2")
  expect_identical(settings$header$iterations, "5")
  expect_identical(settings$header$cores_utilized_for_parallelization,
                   if (is.null(withheld)) "1" else "2")
  expect_configuration_model(run, case, grid)
  expect_identical(replay$grid, grid)
  saved <- read_csv_df(file.path(path, "pars_optimal.csv"))
  expect_identical(anyDuplicated(saved$p_name), 0L)
  expect_identical(saved$p_name, paste0(saved$name, "_", saved$zone))
  defaults <- read_csv_df(file.path(basin, "pars_default.csv"))
  # The bookkeeping row belongs in the winner CSV even when its zero value
  # disables CHANLOSS. The high-level run consumes it during setup.
  expect_identical(as.numeric(saved$value[saved$name == "n_clmods"]),
                   as.numeric(defaults$value[defaults$name == "n_clmods"]))
  if (isTRUE(run$consuse_logic)) {
    expect_identical(saved$value[match("uztwm_SFLN2-CU", saved$p_name)],
                     saved$value[match("uztwm_SFLN2-1", saved$p_name)])
  }

  ref <- configuration_scoring_reference(run, grid, basin, withheld, obj_funs$kge_NULL_obj)
  for (key in names(ref$masks)) expect_identical(replay$masks[[key]], ref$masks[[key]], key)
  trace <- read_csv_df(file.path(path, "objfun_trace.csv"))
  # The first row records the seeded incumbent. Rejected initial draws consume
  # budget before there is a finite score to add to the trace.
  expect_true(nrow(trace) > 1L && nrow(trace) <= 6L)
  expect_identical(trace$iter, seq_len(nrow(trace)))
  expect_configuration_numeric(ref$score, tail(trace$obj_fun, 1L), "winner score after CSV reload")

  # Build expectations from the model configuration instead of deriving the
  # intended file inventory from the code that writes it.
  has_local <- "localflow_logic" %in% case$flags
  has_routing <- "upflow_logic" %in% case$flags
  has_snow <- "snow17_logic" %in% case$flags
  has_cu <- "consuse_logic" %in% case$flags
  adjustment <- if (has_local) forcing_adj_types(case$forcing) else character()
  if (!"ptps_logic" %in% case$flags) adjustment <- setdiff(adjustment, "ptps")
  expect_identical(settings$forcing_adj_effective, adjustment)
  native <- c(
    if (has_local) sprintf("uh_%dhr_%s.csv", case$dt, case$uh),
    if (has_snow) paste0("adc_", case$zones, ".csv"),
    if (length(adjustment)) "fa_factors.csv",
    if (has_routing) "lagk_tables.csv"
  )
  suffixes <- c("daily.csv", sprintf("%dhr_inst.csv", case$dt),
                if (has_local) sprintf("states_%dhr.csv", case$dt),
                if (has_routing) c("routed_flow.csv", "routed_states.csv"),
                if (has_cu) "consuse_states.csv")
  periods <- c("optimal", if (!is.null(withheld)) "validation")
  expected_files <- c(native, unlist(lapply(periods, paste0, "_", suffixes)))
  files <- list.files(path, "\\.csv$")
  expect_identical(sort(setdiff(files, c("pars_optimal.csv", "pars_trace.csv", "objfun_trace.csv"))),
                   sort(expected_files))

  if (has_local) {
    for (zone in case$uh) {
      uh <- read_csv_df(file.path(path, sprintf("uh_%dhr_%s.csv", case$dt, zone)))
      expect_configuration_numeric(uh$y, run$uh[[zone]], zone)
      if (case$type == "ordinate") {
        fixed <- defaults[defaults$type == "uh" & defaults$zone == zone &
                            grepl("^uh_[0-9]+$", defaults$name), ]
        order <- order(as.integer(sub("^uh_", "", fixed$name)))
        expect_configuration_numeric(uh$y, fixed$value[order], "supplied UH ordinates")
        indices <- match(paste0(fixed$name, "_", zone), saved$p_name)
        expect_identical(as.numeric(saved$value[indices]), as.numeric(fixed$value))
      }
    }
    if (has_snow) {
      for (zone in case$zones) {
        adc <- read_csv_df(file.path(path, paste0("adc_", zone, ".csv")))
        expect_equal(adc$We_Ai, seq(0, 1, by = 0.1))
        expect_true(all(is.finite(adc$As)))
      }
    }
  }
  if (length(adjustment)) {
    factors <- read_csv_df(file.path(path, "fa_factors.csv"))
    expect_identical(names(factors), c("month", "map_fac", "mat_fac", "pet_fac", "ptps_fac"))
    expect_identical(factors$month, 1:12)
    neutral <- c(map = 1, mat = 0, pet = 1, ptps = 1)
    for (type in setdiff(names(neutral), adjustment)) {
      expect_true(all(factors[[paste0(type, "_fac")]] == neutral[[type]]), type)
    }
  }
  if (has_routing) {
    # The public routing call returns a vector for a single reach.
    routes <- as.matrix(nwsrfsr::lagk(case$dt, run$upflow[case$reaches], run$pars, sum_routes = FALSE))
    expect_configuration_numeric(rowSums(routes), run$lagk_route)
    lagk <- read_csv_df(file.path(path, "lagk_tables.csv"))
    expect_identical(nrow(lagk), 11L)
    expect_identical(names(lagk), unlist(lapply(case$reaches, paste0, "_", c("Q", "lag", "k"))))
  }
  # The reference helper checks each CU state against a direct public consuse
  # call and the net diversion against the high-level instantaneous outlet.
  if (has_cu) cu <- expect_consuse_replay(replay, "SFLN2-CU")

  for (period in periods) {
    drows <- ref$masks$daily$validation == (period == "validation")
    irows <- ref$masks$instantaneous$validation == (period == "validation")
    optimal_daily <- read_csv_df(file.path(path, paste0(period, "_daily.csv")))
    optimal_inst <- read_csv_df(file.path(path, sprintf("%s_%dhr_inst.csv", period, case$dt)))
    for (kind in names(ref$series)) {
      inst <- kind == "instantaneous"
      table <- if (inst) optimal_inst else optimal_daily
      rows <- if (inst) irows else drows
      cols <- if (inst) configuration_inst_cols else head(configuration_inst_cols, -1L)
      expected <- ref$series[[kind]][rows, ]
      expect_identical(make_date_key(table, cols), make_date_key(expected, cols), paste(period, kind))
      for (column in c("sim_flow_cfs", "flow_cfs")) {
        # Base R reads a CSV column of entirely missing observations as
        # logical. Keep the exact missing mask and compare the numeric flows.
        expect_configuration_numeric(as.numeric(table[[column]]), expected[[column]],
                                     paste(period, kind, column))
      }
    }
    if (has_local) {
      states <- read_csv_df(file.path(path, sprintf("%s_states_%dhr.csv", period, case$dt)))
      expect_identical(states[configuration_inst_cols], optimal_inst[configuration_inst_cols])
      expect_identical(grep("^flow_", names(states), value = TRUE), paste0("flow_", case$uh))
      expect_identical(grep("^uztwc_", names(states), value = TRUE), paste0("uztwc_", case$zones))
      swe <- if (has_snow) paste0("swe_", case$zones) else character()
      expect_identical(grep("^swe_", names(states), value = TRUE), swe)
      expect_configuration_numeric(rowSums(states[paste0("flow_", case$uh)]), run$sacsnow_sf[irows])
    }
    if (has_routing) {
      flow <- read_csv_df(file.path(path, paste0(period, "_routed_flow.csv")))
      states <- read_csv_df(file.path(path, paste0(period, "_routed_states.csv")))
      expect_identical(flow[configuration_inst_cols], optimal_inst[configuration_inst_cols])
      expect_identical(states[configuration_inst_cols], flow[configuration_inst_cols])
      expect_identical(names(flow), c(configuration_inst_cols, case$reaches))
      expect_identical(grep("^routed_", names(states), value = TRUE), paste0("routed_", case$reaches))
      expect_configuration_numeric(as.matrix(flow[case$reaches]), routes[irows, , drop = FALSE],
                                   paste(period, "per-reach flows"))
    }
    if (has_cu) {
      states <- read_csv_df(file.path(path, paste0(period, "_consuse_states.csv")))
      expect_identical(make_date_key(states), make_date_key(optimal_daily))
      expect_identical(names(states), names(cu))
      expect_configuration_numeric(states, cu[drows, ], paste(period, "CU states"))
    }
  }
}

for (basin_name in names(configuration_cases)) {
  case <- configuration_cases[[basin_name]]

  test_that(sprintf("%s supplied folds partition the grid and A/B/A matches fresh runs", basin_name), {
    tmp <- tempfile("configuration_updates_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    basin <- copy_basin_inputs(REPO_ROOT, case$folder, basin_name, tmp)
    grid <- configuration_grid(basin, case)
    folds <- configuration_stage("fold partition", configuration_folds(basin, case, grid))
    unshifted <- configuration_stage("unshifted updates", configuration_update_parity(
      basin, case, grid, folds[[1L]], FALSE))
    shifted <- configuration_stage("shifted updates", configuration_update_parity(
      basin, case, grid, folds[[1L]], TRUE))
    if (basin_name == "SNAI1") expect_identical(unshifted, shifted)
  })

  test_that(sprintf("%s short DDS winners reproduce their scores, reports and CV comparison", basin_name), {
    tmp <- tempfile("configuration_cli_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    basin <- copy_basin_inputs(REPO_ROOT, case$folder, basin_name, tmp)
    grid <- configuration_grid(basin, case)
    folds <- configuration_folds(basin, case, grid)
    # Each basin must have internally compatible metadata for cv-plots.R.
    # Across configurations exercise both timing choices and both worker modes.
    shift_sf <- basin_name %in% c("FSSO3", "SAKW1", "SFLN2", "WGCM8")
    backend <- if (.Platform$OS.type == "windows") "PSOCK" else "FORK"
    fold_numbers <- c(0L, if (basin_name == "SNAI1") seq_len(case$folds) else 1L)
    runs <- vapply(fold_numbers, function(fold) {
      configuration_stage(paste("controller, fold", fold),
                          configuration_calibrate(basin, case, fold, shift_sf, backend))
    }, character(1L))

    if (basin_name %in% c("DSBT2", "NRKW1")) {
      # Replay the same two-worker CV search under PSOCK. In Windows this is
      # a seeded PSOCK repeat. Compare traces and winners byte for byte and
      # avoid comparing runs that use different worker counts.
      configuration_stage("fixed two-worker backend parity", {
        configuration_calibrate(basin, case, 1L, shift_sf, "PSOCK")
        repeated <- "results_cv_1_02"
        paths <- c("pars_optimal.csv", "objfun_trace.csv", "pars_trace.csv")
        original_md5 <- tools::md5sum(file.path(basin, runs[2L], paths))
        repeated_md5 <- tools::md5sum(file.path(basin, repeated, paths))
        expect_identical(unname(original_md5), unname(repeated_md5))
        runs <- c(runs, repeated)
        fold_numbers <- c(fold_numbers, 1L)
      })
    }

    configuration_stage("postprocess CLI", configuration_cli("postprocess.R",
      c("--dir", tmp, "--basins", basin_name, "--run", runs)))
    for (i in seq_along(runs)) {
      fold <- fold_numbers[i]
      withheld <- if (fold != 0L) folds[[fold]]
      configuration_stage(paste("winner replay and exports", runs[i]),
                          expect_configuration_winner(basin, case, grid, runs[i], withheld, shift_sf))
    }
    configuration_stage("CV analysis CLI", {
      output <- configuration_cli("cv-plots.R",
        c("--dir", tmp, "--basins", basin_name, "--num_cores", "1", "--n_boot", "10", "--seed", "229"))
      winner_line <- grep("Using the following CV best runs", output, value = TRUE)
      expect_identical(length(winner_line), 1L)
      expect_identical(strsplit(trimws(sub(".*CV best runs:", "", winner_line)), ", ", fixed = TRUE)[[1L]],
                       runs[seq.int(2L, length(unique(fold_numbers)))])
      expect_true(file.size(file.path(tmp, "cv_plots", paste0(basin_name, "_CV_Plot.png"))) > 5000)
    })
  })
}
