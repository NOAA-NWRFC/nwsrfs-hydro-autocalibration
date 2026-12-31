# Tests for postprocess.R (multi-run args, plots_valid fix, nwsrfs_run compat, base-R plots).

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
    "--iterations", "10", "--num_cores", "2", "--seed", "11", "--overwrite"
  ))
  expect_identical(r_por$status, 0L, paste(tail(r_por$output, 10), collapse = "\n"))

  r_cv1 <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--cvfold", "1", "--iterations", "10", "--num_cores", "2", "--seed", "12", "--overwrite"
  ))
  expect_identical(r_cv1$status, 0L, paste(tail(r_cv1$output, 10), collapse = "\n"))

  # Multi-value --run regression test (previously errored on `!is.na(run_dirs)`)
  r_pp <- run_rscript(c(
    pp, "--dir", tmp, "--basins", "FSSO3",
    "--run", "results_por_01", "results_cv_1_01"
  ))
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 10), collapse = "\n"))

  por_dir <- file.path(tmp, "FSSO3", "results_por_01")
  cv1_dir <- file.path(tmp, "FSSO3", "results_cv_1_01")

  expect_false(dir.exists(file.path(por_dir, "plots_valid")), "POR should not create empty plots_valid/")
  expect_true(dir.exists(file.path(cv1_dir, "plots_valid")), "CV should create plots_valid/")

  for (f in c("optimal_daily.csv", "optimal_6hr_inst.csv", "optimal_states_6hr.csv",
              "adc_FSSO3-1.csv", "uh_1hr_FSSO3-1.csv", "uh_6hr_FSSO3-1.csv",
              "fa_factors.csv")) {
    expect_true(file.size(file.path(por_dir, f)) > 0, f)
  }
  for (f in c("scatter.pdf", "annual_hydrographs.pdf", "daily_cyclical.pdf", "monthly.pdf")) {
    expect_true(file.size(file.path(por_dir, "plots", f)) > 500, paste("por", f))
    expect_true(file.size(file.path(cv1_dir, "plots_valid", f)) > 500, paste("valid", f))
  }

  # Verify nwsrfsr::nwsrfs_run() reads the generated directory cleanly
  nr <- nwsrfsr::nwsrfs_run(file.path(tmp, "FSSO3"), run_dir = "results_por_01")
  expect_true(inherits(nr, "nwsrfs_run"), "nwsrfs_run() succeeded on generated output")
})

test_that("postprocess.R subtracts summed net diversions once across multiple CU zones", {
  tmp <- tempfile("pp_2cu_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  basin_dst <- file.path(tmp, "SFLN2")
  dir.create(basin_dst, recursive = TRUE)
  src <- file.path(REPO_ROOT, "runs", "2zone", "SFLN2")

  # Copy 3 years of forcing and daily/inst flows to keep test fast
  n_keep <- 365L * 3L * 4L
  for (z in c("SFLN2-1", "SFLN2-2")) {
    df <- read_csv_df(file.path(src, sprintf("forcing_por_%s.csv", z)))[seq_len(n_keep), , drop = FALSE]
    write_csv_df(df, file.path(basin_dst, sprintf("forcing_por_%s.csv", z)))
  }
  f_cu <- read_csv_df(file.path(src, "forcing_por_SFLN2-CU.csv"))[seq_len(n_keep), , drop = FALSE]
  write_csv_df(f_cu, file.path(basin_dst, "forcing_por_SFLN2-CU1.csv"))
  write_csv_df(f_cu, file.path(basin_dst, "forcing_por_SFLN2-CU2.csv"))

  od <- read_csv_df(file.path(src, "flow_daily_SFLN2.csv"))
  write_csv_df(od[seq_len(365L * 3L), , drop = FALSE], file.path(basin_dst, "flow_daily_SFLN2.csv"))

  # Build a valid 2-CU-zone pars_optimal.csv (replace -99 sentinels with pars_limits midpoints)
  res_dir <- file.path(basin_dst, "results_por_01")
  dir.create(res_dir, recursive = TRUE)
  pars_def <- read_csv_df(file.path(src, "pars_default.csv"))
  lims <- read_csv_df(file.path(src, "pars_limits.csv"))
  pars <- update_params((lims$lower + lims$upper) / 2, lims$name, pars_def)
  pars <- update_cu_params(pars, "SFLN2-1", "SFLN2-CU")
  pars$p_name <- NULL
  cu_rows <- pars[pars$zone == "SFLN2-CU", , drop = FALSE]
  cu1 <- cu_rows; cu1$zone <- "SFLN2-CU1"
  cu2 <- cu_rows; cu2$zone <- "SFLN2-CU2"
  for (nm in c("zone_area", "area_km2")) {
    cu1$value[cu1$name == nm] <- cu1$value[cu1$name == nm] * 0.5
    cu2$value[cu2$name == nm] <- cu2$value[cu2$name == nm] * 0.5
  }
  pars_2cu <- rbind(pars[pars$zone != "SFLN2-CU", , drop = FALSE], cu1, cu2)
  pars_2cu <- update_cu_params(pars_2cu, "SFLN2-1", c("SFLN2-CU1", "SFLN2-CU2"))
  pars_2cu$p_name <- NULL
  write_csv_df(pars_2cu, file.path(res_dir, "pars_optimal.csv"))
  writeLines("Objective Function: kge_NULL", file.path(res_dir, "run_settings.txt"))

  r_pp <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "SFLN2"))
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 15), collapse = "\n"))
  expect_true(file.size(file.path(res_dir, "optimal_states_6hr.csv")) > 0)
  expect_identical(list.files(res_dir, pattern = "^cold_states_"), character())

  daily_out <- read_csv_df(file.path(res_dir, "optimal_daily.csv"))
  cu_states <- read_csv_df(file.path(res_dir, "optimal_consuse_states.csv"))
  m <- merge_by_date(daily_out, cu_states, by = c("year", "month", "day"))
  expected_daily <- m[["qnat_SFLN2-CU1"]] -
    ((m[["qdiv_SFLN2-CU1"]] - m[["qrfout_SFLN2-CU1"]]) +
     (m[["qdiv_SFLN2-CU2"]] - m[["qrfout_SFLN2-CU2"]]))
  expect_true(any(abs(m[["qnat_SFLN2-CU1"]] - expected_daily) > 1e-3), "CU zones had non-zero net diversion")
  expect_equal(m$sim_flow_cfs, expected_daily, tolerance = 1e-10,
               info = "optimal_daily.csv must subtract summed net diversions from qnat once")
})

test_that("postprocess.R skips validation plots cleanly when validation fold has no daily obs", {
  tmp <- tempfile("pp_empty_val_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  basin_dst <- file.path(tmp, "FSSO3")

  # Mask all daily observations inside CV fold 1 validation period
  cv1_f <- read_csv_df(file.path(basin_dst, "forcing_validation_cv_1_FSSO3-1.csv"))
  val_days <- unique(make_date_key(cv1_f, c("year", "month", "day")))
  od_path <- file.path(basin_dst, "flow_daily_FSSO3.csv")
  od <- read_csv_df(od_path)
  od$flow_cfs[make_date_key(od, c("year", "month", "day")) %in% val_days] <- NA_real_
  write_csv_df(od, od_path)

  # Build a minimal completed CV fold 1 results dir with valid midpoint parameters
  cv1_dir <- file.path(basin_dst, "results_cv_1_01")
  dir.create(cv1_dir, recursive = TRUE)
  pars_def <- read_csv_df(file.path(basin_dst, "pars_default.csv"))
  lims <- read_csv_df(file.path(basin_dst, "pars_limits.csv"))
  pars_opt <- update_params((lims$lower + lims$upper) / 2, lims$name, pars_def)
  pars_opt$p_name <- NULL
  write_csv_df(pars_opt, file.path(cv1_dir, "pars_optimal.csv"))
  writeLines("Objective Function: NULL_kge", file.path(cv1_dir, "run_settings.txt"))

  r_pp <- run_rscript(c(file.path(REPO_ROOT, "postprocess.R"), "--dir", tmp, "--basins", "FSSO3"))
  expect_identical(r_pp$status, 0L, paste(tail(r_pp$output, 15), collapse = "\n"))
  expect_true(any(grepl("skipping plots", r_pp$output, fixed = TRUE)), "emitted empty-plot skip diagnostic")
  expect_true(file.size(file.path(cv1_dir, "validation_daily.csv")) > 0)
  expect_true(file.size(file.path(cv1_dir, "plots", "scatter.pdf")) > 500)
  expect_false(file.exists(file.path(cv1_dir, "plots_valid", "scatter.pdf")))
})
