# Tests for working-directory independence and pure base-R plotting.

cat("\n=== test-cwd-and-plots.R ===\n")

test_that("All CLI scripts work when invoked from outside the repository root", {
  outside_wd <- tempfile("outside_cwd_")
  dir.create(outside_wd, recursive = TRUE)
  on.exit(unlink(outside_wd, recursive = TRUE, force = TRUE), add = TRUE)

  # Parallel backend smoke test from outside the repository root
  r_par <- run_rscript(c(file.path(REPO_ROOT, "tests", "test-parallel.R"), "PSOCK"), wd = outside_wd)
  expect_identical(r_par$status, 0L, paste(tail(r_par$output, 10), collapse = "\n"))

  # run-controller.R + postprocess.R from outside repo root
  runs_tmp <- file.path(outside_wd, "my runs")
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", runs_tmp)

  r_rc <- run_rscript(c(
    file.path(REPO_ROOT, "run-controller.R"),
    "--dir", runs_tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "5", "--num_cores", "2", "--seed", "55",
    "--overwrite", "--shift_sf", "--forcing_adj", "pet"
  ), wd = outside_wd)
  expect_identical(r_rc$status, 0L, paste(tail(r_rc$output, 10), collapse = "\n"))

  r_pp <- run_rscript(c(
    file.path(REPO_ROOT, "postprocess.R"),
    "--dir", runs_tmp, "--basins", "FSSO3"
  ), wd = outside_wd)
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 10), collapse = "\n"))
  # Check the saved replay settings and CSVs through the same script-relative
  # entry point used when launching from a separate working directory.
  run <- expect_postprocessed_outlet(basin, "results_por_01", TRUE, "pet")
  expect_identical(run$dt_hours, 6L)
  result_dir <- file.path(basin, "results_por_01")
  expect_identical(list.files(result_dir, pattern = "^uh_"), "uh_6hr_FSSO3-1.csv")
  expect_true(file.size(file.path(result_dir, "plots", "monthly.pdf")) > 500)
})

test_that("R/plots.R renders all 7 plots using pure base R (no external plotting packages)", {
  tmp <- tempfile("base_only_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  probe <- file.path(tmp, "probe_base_plots.R")
  writeLines(c(
    sprintf('r_dir <- "%s"', gsub("\\\\", "/", R_DIR)),
    sprintf('out_dir <- "%s"', gsub("\\\\", "/", tmp)),
    'source(file.path(r_dir, "metrics.R"))',
    'source(file.path(r_dir, "plots.R"))',
    'f_tr <- data.frame(obj_fun = -seq(10, 90, length.out = 30))',
    'p_tr <- data.frame(a = seq(1, 2, length.out = 30), b = rep(5, 30))',
    'plot_objfun_trace(f_tr, file.path(out_dir, "t1.pdf"))',
    'plot_param_trajectories(p_tr, file.path(out_dir, "t2.pdf"))',
    'dts <- seq(as.Date("2000-10-01"), as.Date("2002-09-30"), by = "day")',
    'df <- data.frame(year = as.integer(format(dts, "%Y")), month = as.integer(format(dts, "%m")), day = as.integer(format(dts, "%d")), flow_cfs = seq(10, 200, length.out = length(dts)), sim_flow_cfs = seq(12, 195, length.out = length(dts)))',
    'plot_scatter(df, file.path(out_dir, "t3.pdf"))',
    'plot_annual_hydrographs(df, file.path(out_dir, "t4.pdf"))',
    'plot_daily_cyclical(df, file.path(out_dir, "t5.pdf"))',
    'plot_monthly(df, file.path(out_dir, "t6.pdf"))',
    'bs <- data.frame(fold = "BS", metric = rep(c("nnse","npbias","R2","nkge"), each = 20), value = stats::runif(80, 0.5, 0.95), temporal = rep(c("All Daily", "Monthly Binned"), 40))',
    'cv <- data.frame(fold = rep(c("1","2"), 4), metric = rep(c("nnse","npbias","R2","nkge"), each = 2), value = stats::runif(8, 0.5, 0.95), temporal = "All Daily")',
    'plot_cv_summary(bs, cv, "TEST1", "results_cv_1_01, results_por_01", file.path(out_dir, "t7.png"))',
    'if (any(c("ggplot2", "data.table") %in% loadedNamespaces())) stop("Unexpected third-party namespace loaded during plot generation!")',
    'cat("OK_PURE_BASE\\n")'
  ), probe)

  res <- run_rscript(probe)
  expect_identical(res$status, 0L, paste(res$output, collapse = "\n"))
  expect_true(any(grepl("OK_PURE_BASE", res$output, fixed = TRUE)))
  for (f in c("t1.pdf", "t2.pdf", "t3.pdf", "t4.pdf", "t5.pdf", "t6.pdf", "t7.png")) {
    expect_true(file.size(file.path(tmp, f)) > 500, f)
  }
})

test_that("R/plots.R handles all-zero flows and non-finite monthly NSE/PBIAS without crashing", {
  tmp <- tempfile("plot_edges_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  dts <- seq(as.Date("2000-10-01"), as.Date("2001-09-30"), by = "day")
  mo <- as.integer(format(dts, "%m"))
  base_df <- data.frame(
    year = as.integer(format(dts, "%Y")),
    month = mo,
    day = as.integer(format(dts, "%d")),
    stringsAsFactors = FALSE
  )

  # 1. All-zero observed and simulated flows (empty pos_vals for log panel; NaN/Inf NSE & PBIAS)
  df_zero <- base_df
  df_zero$flow_cfs <- 0
  df_zero$sim_flow_cfs <- 0
  plot_scatter(df_zero, file.path(tmp, "zero_scatter.pdf"))
  plot_annual_hydrographs(df_zero, file.path(tmp, "zero_ann.pdf"))
  plot_daily_cyclical(df_zero, file.path(tmp, "zero_cyc.pdf"))
  plot_monthly(df_zero, file.path(tmp, "zero_mth.pdf"))

  # 2. Constant-zero observed flow in August with positive simulated flow (pbias = Inf, nse = -Inf)
  df_mixed <- base_df
  df_mixed$flow_cfs <- ifelse(mo == 8L, 0, 50 + seq_len(length(dts)) %% 25)
  df_mixed$sim_flow_cfs <- ifelse(mo == 8L, 5, df_mixed$flow_cfs * 1.1)
  plot_daily_cyclical(df_mixed, file.path(tmp, "mixed_cyc.pdf"))
  plot_monthly(df_mixed, file.path(tmp, "mixed_mth.pdf"))

  for (f in c("zero_scatter.pdf", "zero_ann.pdf", "zero_cyc.pdf", "zero_mth.pdf", "mixed_cyc.pdf", "mixed_mth.pdf")) {
    expect_true(file.size(file.path(tmp, f)) > 500, f)
  }
})
