# Tests for postprocess.R (multi-run args, plots_valid fix, nwsrfs_run compat, both plot backends).

cat("\n=== test-postprocess.R ===\n")

test_that("postprocess.R handles multiple --run args, skips plots_valid on POR, and feeds nwsrfs_run()", {
  tmp <- tempfile("pp_test_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  rc <- file.path(REPO_ROOT, "run-controller.R")
  pp <- file.path(REPO_ROOT, "postprocess.R")

  # Create one POR run and one CV fold 1 run
  r_por <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "10", "--num_cores", "2", "--seed", "11", "--overwrite", "--plot_backend", "base"
  ))
  expect_identical(r_por$status, 0L, paste(tail(r_por$output, 10), collapse = "\n"))

  r_cv1 <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--cvfold", "1", "--iterations", "10", "--num_cores", "2", "--seed", "12", "--overwrite", "--plot_backend", "base"
  ))
  expect_identical(r_cv1$status, 0L, paste(tail(r_cv1$output, 10), collapse = "\n"))

  # Multi-value --run regression test (previously errored on `!is.na(run_dirs)`)
  r_pp <- run_rscript(c(
    pp, "--dir", tmp, "--basins", "FSSO3",
    "--run", "results_por_01", "results_cv_1_01",
    "--plot_backend", "base"
  ))
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 10), collapse = "\n"))

  por_dir <- file.path(tmp, "FSSO3", "results_por_01")
  cv1_dir <- file.path(tmp, "FSSO3", "results_cv_1_01")

  expect_false(dir.exists(file.path(por_dir, "plots_valid")), "POR should not create empty plots_valid/")
  expect_true(dir.exists(file.path(cv1_dir, "plots_valid")), "CV should create plots_valid/")

  for (f in c("optimal_daily.csv", "optimal_6hr_inst.csv", "optimal_states_6hr.csv",
              "adc_FSSO3-1.csv", "uh_1hr_FSSO3-1.csv", "uh_6hr_FSSO3-1.csv",
              "cold_states_FSSO3-1.csv", "fa_factors.csv")) {
    expect_true(file.size(file.path(por_dir, f)) > 0, f)
  }
  for (f in c("scatter.pdf", "annual_hydrographs.pdf", "daily_cyclical.pdf", "monthly.pdf")) {
    expect_true(file.size(file.path(por_dir, "plots", f)) > 500, paste("base", f))
    expect_true(file.size(file.path(cv1_dir, "plots_valid", f)) > 500, paste("valid base", f))
  }

  # Also verify ggplot2 backend succeeds on the same run
  r_pp_gg <- run_rscript(c(
    pp, "--dir", tmp, "--basins", "FSSO3", "--run", "results_por_01", "--plot_backend", "ggplot2"
  ))
  expect_identical(r_pp_gg$status, 0L, paste(tail(r_pp_gg$output, 10), collapse = "\n"))
  for (f in c("scatter.pdf", "annual_hydrographs.pdf", "daily_cyclical.pdf", "monthly.pdf")) {
    expect_true(file.size(file.path(por_dir, "plots", f)) > 500, paste("ggplot2", f))
  }

  # Verify nwsrfsr::nwsrfs_run() reads the generated directory cleanly
  nr <- nwsrfsr::nwsrfs_run(file.path(tmp, "FSSO3"), run_dir = "results_por_01")
  expect_true(inherits(nr, "nwsrfs_run"), "nwsrfs_run() succeeded on generated output")
})
