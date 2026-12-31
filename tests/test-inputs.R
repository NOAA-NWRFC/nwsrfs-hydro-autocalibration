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

capture_outlet_cleaning <- function(observations, basin, path) {
  warnings <- character()
  cleaned <- withCallingHandlers(clean_observed_outlet(observations, basin, path),
                                  warning = function(condition) {
    warnings <<- c(warnings, conditionMessage(condition))
    invokeRestart("muffleWarning")
  })
  list(cleaned = cleaned, warnings = warnings)
}

test_that("DSBT2 March 7, 2017 becomes missing without changing the source observations", {
  tmp <- tempfile("dsbt2_observed_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  path <- file.path(basin, "flow_daily_DSBT2.csv")
  original <- read_csv_df(path)
  snapshot <- serialize(original, NULL)
  row <- original$year == 2017L & original$month == 3L & original$day == 7L
  expect_equal(original$flow_cfs[row], -999)

  result <- capture_outlet_cleaning(original, "DSBT2", path)
  # Changing only this value also checks that the Source field stays with the row.
  expected <- original
  expected$flow_cfs[row] <- NA
  expect_identical(result$cleaned, expected)
  expect_identical(serialize(original, NULL), snapshot)
  expect_identical(read_csv_df(path), original)
  expect_identical(length(result$warnings), 1L)
  for (detail in c("DSBT2", path, "negative flows converted to NA: 1",
                   "duplicate rows removed: 0", "2017-03-07")) {
    expect_true(grepl(detail, result$warnings, fixed = TRUE), detail)
  }
})

test_that("Daily cleaning keeps the first usable row and counts all removed duplicates", {
  path <- file.path("input", "flow_daily_TEST.csv")
  original <- data.frame(
    year = 2017L, month = 3L, day = c(1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L, 5L, 2L, 6L),
    flow_cfs = c(-2, 4, 8, NA, 0, 9, 8, -9999, NA, 4, 12),
    Source = letters[1:11], imputed = seq_len(11L) %% 2L == 1L
  )
  snapshot <- serialize(original, NULL)
  result <- capture_outlet_cleaning(original, "TEST", path)

  # Day 1 takes the later zero. Days 2 and 3 keep the first valid row despite
  # conflicting and identical duplicates. Day 4 retains its first missing row.
  retained <- c(2L, 3L, 4L, 5L, 9L, 11L)
  expect_identical(result$cleaned, original[retained, , drop = FALSE])
  expect_identical(anyDuplicated(make_date_key(result$cleaned)), 0L)
  expect_identical(serialize(original, NULL), snapshot)
  expect_identical(length(result$warnings), 1L)
  for (detail in c("basin TEST", path, "negative flows converted to NA: 2",
                   "duplicate rows removed: 5", "conflicting keys: 1",
                   "2017-03-01", "2017-03-02 [4, 9]")) {
    expect_true(grepl(detail, result$warnings, fixed = TRUE), detail)
  }
})

test_that("Instantaneous cleaning resolves duplicates separately at each hour", {
  original <- data.frame(
    year = 2020L, month = 2L, day = 29L, hour = c(6L, 0L, 6L, 3L, 0L),
    flow_cfs = c(NA_integer_, 0L, 13L, -999L, 5L),
    Source = c("missing", "zero", "six", "negative", "later")
  )
  result <- capture_outlet_cleaning(original, "TEST", "flow_instantaneous_TEST.csv")
  # The valid 06:00 and 00:00 rows survive on the same date. The single 03:00
  # row stays in place as missing and retains its source label.
  expected <- original[c(2L, 3L, 4L), , drop = FALSE]
  expected$flow_cfs[3L] <- NA_integer_
  expect_identical(result$cleaned, expected)
  expect_identical(result$cleaned$hour, c(0L, 6L, 3L))
  expect_identical(length(result$warnings), 1L)
  for (detail in c("negative flows converted to NA: 1", "duplicate rows removed: 2",
                   "conflicting keys: 1", "2020-02-29 03:00", "2020-02-29 00:00 [0, 5]")) {
    expect_true(grepl(detail, result$warnings, fixed = TRUE), detail)
  }
})

test_that("Clean, empty, and absent outlet observations produce no warning", {
  clean <- data.frame(year = 2020L, month = 2L, day = 29L, hour = c(0L, 3L, 6L),
                      flow_cfs = c(0, NA, 4))
  all_missing <- transform(clean, flow_cfs = NA)  # Type used by read.csv for an all-empty column.
  for (input in list(clean, all_missing, clean[0L, ], NULL)) {
    result <- capture_outlet_cleaning(input, "TEST", "flow_instantaneous_TEST.csv")
    expect_identical(result$cleaned, input)
    expect_identical(result$warnings, character())
  }
})
