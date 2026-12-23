# Tests for working-directory independence and zero-ggplot2 base plot backend.

cat("\n=== test-cwd-and-plots.R ===\n")

test_that("All CLI scripts work when invoked from outside the repository root", {
  outside_wd <- tempfile("outside_cwd_")
  dir.create(outside_wd, recursive = TRUE)
  on.exit(unlink(outside_wd, recursive = TRUE, force = TRUE), add = TRUE)

  # test-parallel.R from outside repo root
  r_par <- run_rscript(c(file.path(REPO_ROOT, "test-parallel.R"), "PSOCK"), wd = outside_wd)
  expect_identical(r_par$status, 0L, paste(tail(r_par$output, 10), collapse = "\n"))

  # run-controller.R + postprocess.R from outside repo root
  runs_tmp <- file.path(outside_wd, "my runs")
  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", runs_tmp)

  r_rc <- run_rscript(c(
    file.path(REPO_ROOT, "run-controller.R"),
    "--dir", runs_tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "5", "--num_cores", "2", "--seed", "55",
    "--overwrite", "--plot_backend", "base"
  ), wd = outside_wd)
  expect_identical(r_rc$status, 0L, paste(tail(r_rc$output, 10), collapse = "\n"))

  r_pp <- run_rscript(c(
    file.path(REPO_ROOT, "postprocess.R"),
    "--dir", runs_tmp, "--basins", "FSSO3", "--plot_backend", "base"
  ), wd = outside_wd)
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 10), collapse = "\n"))
  expect_true(file.size(file.path(runs_tmp, "FSSO3", "results_por_01", "optimal_daily.csv")) > 0)
})

test_that("Base plotting backend renders all 7 plots without loading ggplot2 namespace", {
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
    'plot_objfun_trace(f_tr, file.path(out_dir, "t1.pdf"), backend = "base")',
    'plot_param_trajectories(p_tr, f_tr, file.path(out_dir, "t2.pdf"), backend = "base")',
    'dts <- seq(as.Date("2000-10-01"), as.Date("2002-09-30"), by = "day")',
    'df <- data.frame(year = as.integer(format(dts, "%Y")), month = as.integer(format(dts, "%m")), day = as.integer(format(dts, "%d")), flow_cfs = seq(10, 200, length.out = length(dts)), sim_flow_cfs = seq(12, 195, length.out = length(dts)))',
    'plot_scatter(df, file.path(out_dir, "t3.pdf"), backend = "base")',
    'plot_annual_hydrographs(df, file.path(out_dir, "t4.pdf"), backend = "base")',
    'plot_daily_cyclical(df, file.path(out_dir, "t5.pdf"), backend = "base")',
    'plot_monthly(df, file.path(out_dir, "t6.pdf"), backend = "base")',
    'bs <- data.frame(fold = "BS", metric = rep(c("nnse","npbias","R2","nkge"), each = 20), value = stats::runif(80, 0.5, 0.95), type = "Stationary \\nBootstrapping", temporal = rep(c("All Daily", "Monthly Binned"), 40))',
    'cv <- data.frame(fold = rep(c("1","2"), 4), metric = rep(c("nnse","npbias","R2","nkge"), each = 2), value = stats::runif(8, 0.5, 0.95), type = "CV \\n run", temporal = "All Daily")',
    'plot_cv_summary(bs, cv, "TEST1", "results_cv_1_01, results_por_01", file.path(out_dir, "t7.png"), backend = "base")',
    'if ("ggplot2" %in% loadedNamespaces()) stop("ggplot2 namespace was loaded during base plot generation!")',
    'cat("OK_NO_GGPLOT2\\n")'
  ), probe)

  res <- run_rscript(probe)
  expect_identical(res$status, 0L, paste(res$output, collapse = "\n"))
  expect_true(any(grepl("OK_NO_GGPLOT2", res$output, fixed = TRUE)))
  for (f in c("t1.pdf", "t2.pdf", "t3.pdf", "t4.pdf", "t5.pdf", "t6.pdf", "t7.png")) {
    expect_true(file.size(file.path(tmp, f)) > 500, f)
  }
})
