cat("\n=== test-model-run.R ===\n")

test_model_mapping <- function(basin, limits = read_csv_df(file.path(basin, "pars_limits.csv"))) {
  build_parameter_map(read_csv_df(file.path(basin, "pars_default.csv")), limits)
}

# Mirror the controller's ownership of the stage, including cleanup on errors.
with_model_test_stage <- function(basin, run) {
  stage <- tempfile(".tmp_results_por_01_", tmpdir = basin)
  stopifnot(dir.create(stage))
  on.exit(unlink(stage, recursive = TRUE, expand = FALSE), add = TRUE)
  run(stage)
}

test_that("Model initialization reuses independent controller stages and updates after cleanup", {
  tmp <- tempfile("model_stages_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  mapping <- test_model_mapping(basin)

  baseline <- with_model_test_stage(basin, function(first) {
    initial <- initialize_model_run(basin, first, mapping, forcing_adj = "none")
    first_csv <- file.path(first, "pars_optimal.csv")
    written <- read_csv_df(first_csv)
    expect_identical(written$p_name, mapping$midpoint$p_name)
    expect_identical(anyDuplicated(written$p_name), 0L)
    expect_equal(written$value, mapping$midpoint$value)
    expect_identical(initial$dt_hours, 3L)
    expect_identical(initial$grid, initial$run$forcings[[1L]][names(initial$grid)])
    expect_error(initialize_model_run(basin, first, mapping), "staging parameter path already exists")

    # Keep both stages live at once, as if two controller runs overlapped.
    second <- with_model_test_stage(basin, function(second) {
      expect_false(identical(first, second))
      other <- initialize_model_run(basin, second, mapping, shift_sf = TRUE, forcing_adj = "none")
      expect_true(file.exists(first_csv))
      expect_true(file.exists(file.path(second, "pars_optimal.csv")))
      expect_false(identical(initial$run$sim, other$run$sim))
      second
    })
    expect_false(dir.exists(second))
    expect_identical(read_csv_df(first_csv), written)
    initial$run
  })
  expect_identical(list.files(basin, pattern = "^\\.tmp_", all.files = TRUE), character())
  candidate <- mapping$limits$lower + 0.6 * (mapping$limits$upper - mapping$limits$lower)
  updated <- nwsrfsr::update_pars(baseline, parameter_updates(mapping, candidate))
  expect_true(all(is.finite(updated$sim)))
  expect_false(identical(baseline$sim, updated$sim))
})

test_that("Replay opens the explicit routing-only winner and checks its saved timestep", {
  tmp <- tempfile("reopen_model_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  mapping <- test_model_mapping(basin)
  for (i in 1:2) {
    winner <- file.path(basin, sprintf("results_por_%02d", i))
    dir.create(winner)
    values <- if (i == 1L) mapping$limits$lower else mapping$limits$upper
    write_csv_df(parameter_table(mapping, values), file.path(winner, "pars_optimal.csv"))
  }
  unlink(file.path(basin, "pars_limits.csv"))
  settings <- list(dt_hours = 6L, shift_sf = FALSE, forcing_adj = "all")
  first <- reopen_model_run(basin, "results_por_01", settings)
  second <- reopen_model_run(basin, "results_por_02", settings)
  direct <- nwsrfsr::nwsrfs_run(basin, "results_por_02", return_inst = TRUE)
  expect_identical(second$run$sim, direct$sim)
  expect_false(identical(first$run$sim, second$run$sim))
  expect_identical(second$grid, second$run$upflow[[1L]][names(second$grid)])
  expect_identical(second$dt_hours, 6L)
  expect_error(reopen_model_run(basin, "results_por_02", modifyList(settings, list(dt_hours = 3L))),
               "SNAI1.*results_por_02.*saved dt_hours 3.*inferred dt_hours 6")
  expect_error(reopen_model_run(basin, "../SNAI1", settings), "explicit run directory name")
})

test_that("Controller stage cleanup handles midpoint write and model validation errors", {
  tmp <- tempfile("model_stage_failure_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "NRKW1", tmp)
  mapping <- test_model_mapping(basin)
  winner <- file.path(basin, "results_por_01")
  dir.create(winner)
  sentinel <- file.path(winner, "pars_optimal.csv")
  writeLines("prior results", sentinel)

  # Inject a partial write failure locally so the test works even as a privileged user.
  failing_initializer <- initialize_model_run
  environment(failing_initializer) <- list2env(list(write_csv_df = function(df, path) {
    writeLines("partial write", path)
    stop("simulated write failure")
  }), parent = environment(initialize_model_run))
  expect_error(with_model_test_stage(basin, function(stage) failing_initializer(basin, stage, mapping)),
               "NRKW1.*cannot write midpoint parameters.*simulated write failure")
  expect_identical(list.files(basin, pattern = "^\\.tmp_", all.files = TRUE), character())
  expect_error(initialize_model_run(basin, winner, mapping), "existing .tmp_ staging directory")

  flow_file <- file.path(basin, "upflow_MFNW1.csv")
  original <- read_csv_df(flow_file)
  # A missing value and a shortened upstream series must reach the package unchanged.
  missing <- original
  missing$flow_cfs[1L] <- NA_real_
  for (case in list(missing, original[-1L, , drop = FALSE])) {
    write_csv_df(case, flow_file)
    files <- list.files(basin, pattern = "\\.csv$", full.names = TRUE)
    before <- tools::md5sum(files)
    expect_error(with_model_test_stage(basin, function(stage) initialize_model_run(basin, stage, mapping)),
                 "NRKW1.*(MFNW1|upstream|upflow)")
    expect_identical(tools::md5sum(files), before)
    expect_identical(list.files(basin, pattern = "^\\.tmp_", all.files = TRUE), character())
    expect_identical(readLines(sentinel), "prior results")
  }
})

test_that("Disabled forcing parameters export neutral values while active parameters can be tuned", {
  tmp <- tempfile("model_forcing_limits_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  mapping <- test_model_mapping(basin)
  warnings <- character()
  model <- withCallingHandlers(with_model_test_stage(basin, function(stage) {
    initialized <- initialize_model_run(basin, stage, mapping, forcing_adj = "pet")
    staged <- read_csv_df(file.path(stage, "pars_optimal.csv"))
    expect_equal(staged$value, initialized$mapping$midpoint$value)
    expect_equal(initialized$run$pars$value,
                 staged$value[match(initialized$run$pars$p_name, staged$p_name)])
    # Re-enabling the neutralized adjustments on replay produces the same
    # simulation as explicitly disabling them at initialization.
    enabled <- nwsrfsr::nwsrfs_run(basin, basename(stage), forcing_adj = TRUE)
    expect_identical(enabled$sim, initialized$run$sim)
    initialized
  }), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(length(warnings), 1L)
  expect_true(grepl("FSSO3.*optimization suppressed.*pars_limits.csv.*--forcing_adj pet.*map_scale_FSSO3.*mat_scale_FSSO3",
                    warnings))
  expect_identical(list.files(basin, pattern = "^\\.tmp_", all.files = TRUE), character())

  disabled <- grepl("^(map|mat)_", mapping$limits$name)
  filtered <- model$mapping
  expect_identical(filtered$limits, mapping$limits[!disabled, , drop = FALSE])
  expect_identical(filtered$reported_limits, filtered$limits)
  expect_identical(read_csv_df(file.path(basin, "pars_limits.csv")), mapping$limits)
  candidate <- filtered$limits$upper
  updates <- parameter_updates(filtered, candidate)
  expect_identical(updates$p_name, filtered$limits$name)
  expect_true("pet_scale_FSSO3" %in% updates$p_name)
  winner <- parameter_table(filtered, candidate)
  for (forcing in c("map", "mat")) {
    names <- paste0(forcing, "_", c("scale", "p_redist", "std", "shift"))
    expect_identical(winner$value[match(names, winner$name)], c(1, 0, 10, 0))
  }
  monthly <- winner$type == "fa_limit" & grepl("^(map|mat)_", winner$name)
  expect_true(any(monthly))
  expect_true(all(winner$value[monthly] == -999))
  updated <- nwsrfsr::update_pars(model$run, updates)
  expect_true(all(is.finite(updated$sim)))
  expect_true(model$run$area_elev_logic)
  expect_false(model$run$ptps_logic)
  expect_true(all(c("pxtemp_FSSO3-1", "talr_FSSO3-1") %in% updates$p_name))
})

test_that("Numbered CU names produce a basin and zone error when CONSUSE is inactive", {
  tmp <- tempfile("model_cu_zones_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  mapping <- test_model_mapping(basin)
  recognized <- with_model_test_stage(basin, function(stage) initialize_model_run(basin, stage, mapping))
  expect_true(recognized$run$consuse_logic)

  defaults <- read_csv_df(file.path(basin, "pars_default.csv"))
  cu <- defaults[defaults$zone == "SFLN2-CU", ]
  defaults <- rbind(defaults[defaults$zone != "SFLN2-CU", ],
                    transform(cu, zone = "SFLN2-CU1"), transform(cu, zone = "SFLN2-CU2"))
  limits <- mapping$limits[mapping$limits$zone != "SFLN2-CU", ]
  numbered <- build_parameter_map(defaults, limits)
  original <- file.path(basin, "forcing_por_SFLN2-CU.csv")
  stopifnot(file.copy(original, file.path(basin, "forcing_por_SFLN2-CU1.csv")),
            file.rename(original, file.path(basin, "forcing_por_SFLN2-CU2.csv")))
  expect_error(with_model_test_stage(basin, function(stage) initialize_model_run(basin, stage, numbered)),
               "SFLN2.*CONSUSE is disabled.*SFLN2-CU1.*SFLN2-CU2")
  expect_identical(list.files(basin, pattern = "^\\.tmp_", all.files = TRUE), character())
})
