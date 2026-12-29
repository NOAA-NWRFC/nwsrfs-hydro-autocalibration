cat("\n=== test-inputs.R ===\n")

test_that("Timestamp-only and legacy CV files select the same dates and hours", {
  tmp <- tempfile("cv_files_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  grid <- data.frame(year = 2000L, month = 2L, day = rep(28:29, each = 4L), hour = seq(0, 18, 6))
  selected <- grid[c(1, 2, 7), ]
  path <- file.path(tmp, "validation_cv_1.csv")
  legacy <- file.path(tmp, "forcing_validation_cv_1_TEST-1.csv")
  write_csv_df(grid, file.path(tmp, "validation_cv_10.csv"))
  expect_error(read_cv_fold(tmp, 1, grid), "Missing validation_cv_1")
  write_csv_df(selected, path)
  fold <- read_cv_fold(tmp, 1, grid)
  expect_identical(fold$inst, c(2000022800, 2000022806, 2000022912))
  expect_identical(fold$daily, c(20000228, 20000229))

  write_csv_df(transform(selected, map_mm = 0), legacy)
  write_csv_df(selected[3:1, ], path)
  expect_identical(read_cv_fold(tmp, 1, grid), fold)
  write_csv_df(grid, path)
  expect_error(read_cv_fold(tmp, 1, grid), "Conflicting validation timestamps")
  unlink(path)
  expect_identical(read_cv_fold(tmp, 1, grid), fold)
  write_csv_df(grid, file.path(tmp, "forcing_validation_cv_1_TEST-2.csv"))
  expect_error(read_cv_fold(tmp, 1, grid), "Conflicting validation timestamps")
})

test_that("Invalid validation periods fail before calibration", {
  tmp <- tempfile("bad_cv_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  grid <- data.frame(year = 2000, month = 10, day = 1, hour = seq(0, 21, 3))
  path <- file.path(tmp, "validation_cv_2.csv")
  write_csv_df(grid[0, ], path)
  expect_error(read_cv_fold(tmp, 2, grid), "Expected validation rows")
  write_csv_df(grid[1:3], path)
  expect_error(read_cv_fold(tmp, 2, grid), "year,month,day,hour")
  write_csv_df(transform(grid, hour = NA), path)
  expect_error(read_cv_fold(tmp, 2, grid), "Invalid validation timestamp")
  write_csv_df(transform(grid, hour = hour + 1), path)
  expect_error(read_cv_fold(tmp, 2, grid), "outside the simulation grid")
})

test_that("SNAI1 folds partition the upstream grid and work without local forcing", {
  tmp <- tempfile("cv_routing_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  grid <- read_csv_df(file.path(basin, "upflow_SHYI1.csv"))[c("year", "month", "day", "hour")]
  folds <- lapply(1:4, function(i) read_csv_df(file.path(basin, sprintf("validation_cv_%d.csv", i))))
  expect_identical(do.call(rbind, folds), grid)

  cal <- run_rscript(c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp,
                       "--basin", "SNAI1", "--cvfold", "2", "--objfun", "lognse_kge",
                       "--iterations", "4", "--num_cores", "1", "--seed", "42"))
  expect_identical(cal$status, 0L, paste(tail(cal$output, 10), collapse = "\n"))
  pp <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "SNAI1"))
  expect_identical(pp$status, 0L, paste(tail(pp$output, 10), collapse = "\n"))

  out <- file.path(basin, "results_cv_2_01")
  for (name in c("validation_6hr_inst.csv", "validation_routed_flow.csv", "validation_routed_states.csv")) {
    expect_identical(read_csv_df(file.path(out, name))[names(grid)], folds[[2L]])
  }
  days <- unique(make_date_key(folds[[2L]]))
  expect_identical(make_date_key(read_csv_df(file.path(out, "validation_daily.csv"))), days)
  expect_false(any(make_date_key(read_csv_df(file.path(out, "optimal_daily.csv"))) %in% days))
})
