# Tests for R/cv_metrics.R and cv-plots.R (bootstrap parity, bug regressions,
# core-count invariance, and PSOCK compatibility).

cat("\n=== test-cv-plots.R ===\n")

source(file.path(R_DIR, "cv_metrics.R"))

test_that("CV scores use simulation day 366 and six-hour step 1461 across fold boundaries", {
  dates <- as.Date("1978-04-15") + 0:399
  daily <- data.frame(year = as.integer(format(dates, "%Y")), month = as.integer(format(dates, "%m")),
                      day = as.integer(format(dates, "%d")), flow_cfs = seq_along(dates))
  inst <- daily[rep(seq_len(nrow(daily)), each = 4L), ]
  inst$hour <- rep(c(0L, 6L, 12L, 18L), nrow(daily))
  # Start at 06:00. The daily and instantaneous boundaries differ by one step.
  inst <- inst[-1L, ]
  grid <- cv_scoring_grid(inst)
  inst$flow_cfs <- seq_len(nrow(inst))
  daily$flow_cfs[1:365] <- 1e8
  inst$flow_cfs[1:1460] <- 1e8
  daily$flow_cfs[370] <- NA_real_
  inst$flow_cfs[1490] <- NA_real_
  daily_obs <- daily[-(10:20), ]
  inst_obs <- inst[-(20:60), ]
  expect_identical(cv_after_warmup(daily[360:375, ], grid), daily[366:375, ])
  expect_identical(cv_after_warmup(inst[1450:1470, ], grid, TRUE), inst[1461:1470, ])
  expect_equal(cv_high_flow_threshold(daily_obs, grid, FALSE),
               unname(quantile(daily$flow_cfs[366:400], 0.95, na.rm = TRUE)))
  expect_equal(cv_high_flow_threshold(inst_obs, grid, TRUE),
               unname(quantile(inst$flow_cfs[1461:nrow(inst)], 0.95, na.rm = TRUE)))
})

test_that("Centered sufficient-statistics bootstrap matches direct metric calculation to 1e-12", {
  # Build synthetic 20-year daily + Q95 series with realistic NAs
  set.seed(42L)
  dates <- seq(as.Date("1990-10-01"), as.Date("2010-09-30"), by = "day")
  n <- length(dates)
  yr <- as.integer(format(dates, "%Y"))
  mo <- as.integer(format(dates, "%m"))
  dy <- as.integer(format(dates, "%d"))
  wy <- ifelse(mo >= 10L, yr + 1L, yr)

  obs <- exp(stats::rnorm(n, mean = 5, sd = 0.9))
  sim <- obs * stats::runif(n, 0.75, 1.30) + stats::rnorm(n, 0, 15)
  sim <- pmax(sim, 0.5)
  # Inject realistic multi-day NA gaps in two water years (testing paired NA drops
  # without wiping out almost every seasonal-volume water year)
  gap_wy <- which(wy %in% c(1993L, 2002L))
  obs[gap_wy[10:24]] <- NA_real_

  sim_daily <- data.frame(
    year = yr, month = mo, day = dy, wyear = wy,
    flow_cfs = obs, sim_flow_cfs = sim, period = "calb",
    stringsAsFactors = FALSE
  )
  th95 <- stats::quantile(obs, 0.95, na.rm = TRUE, names = FALSE)
  sim_95 <- sim_daily[!is.na(sim_daily$flow_cfs) & sim_daily$flow_cfs >= th95, , drop = FALSE]
  wy_pool <- sort(unique(wy))

  # Draw 15 deterministic water-year samples of size 6
  n_draws <- 15L
  samp_size <- 6L
  wy_draws <- t(replicate(n_draws, sample.int(length(wy_pool), samp_size)))

  bs_stats <- prepare_bootstrap_stats(sim_daily, sim_95, wy_pool, inst_logic = FALSE)
  fast_res <- run_bootstrap_chunk(bs_stats, sample_size = samp_size, bs_iter = n_draws, wy_draws = wy_draws)

  # Direct reference computation matching original cv-plots.R formulas
  ref_parts <- vector("list", n_draws)
  for (b in seq_len(n_draws)) {
    wys <- wy_pool[wy_draws[b, ]]
    sub <- sim_daily[sim_daily$wyear %in% wys, , drop = FALSE]
    sub95 <- sim_95[sim_95$wyear %in% wys, , drop = FALSE]

    m_all <- cv_four_metrics(sub$sim_flow_cfs, sub$flow_cfs)
    m_mth <- rowMeans(vapply(1:12, function(m) {
      sm <- sub[sub$month == m, , drop = FALSE]
      cv_four_metrics(sm$sim_flow_cfs, sm$flow_cfs)
    }, numeric(4L)))

    apr <- seasonal_volumes_by_year(sub, 4:9)
    m_apr <- cv_four_metrics(apr$sim_volume, apr$volume)

    jan <- seasonal_volumes_by_year(sub, 1:7)
    m_jan <- cv_four_metrics(jan$sim_volume, jan$volume)

    m_q95 <- cv_four_metrics(sub95$sim_flow_cfs, sub95$flow_cfs)

    ref_parts[[b]] <- data.frame(
      draw = b,
      temporal = rep(c("All Daily", "Monthly Binned", "Seasonal Volume\n Apr-Sep",
                       "Seasonal Volume\n Jan-Jul", "Q>.95 Highflows\n Daily"), each = 4L),
      metric = rep(c("nnse", "npbias", "nkge", "R2"), times = 5L),
      ref_val = c(m_all, m_mth, m_apr, m_jan, m_q95),
      stringsAsFactors = FALSE
    )
  }
  ref_df <- rbind_dfs(ref_parts)

  # Align fast_res (grouped by temporal then metric then draw) against ref_df
  for (tp in unique(ref_df$temporal)) {
    for (mt in c("nnse", "npbias", "nkge", "R2")) {
      v_fast <- fast_res$value[fast_res$temporal == tp & fast_res$metric == mt]
      v_ref <- ref_df$ref_val[ref_df$temporal == tp & ref_df$metric == mt]
      expect_equal(v_fast, v_ref, tolerance = 1e-12, info = paste(tp, mt))
    }
  }

  # Edge case: fewer than 2 valid pairs returns NA cleanly (no -Inf divide-by-zero artifact)
  m_one <- metrics_from_suffstats(c(1, 0, 0, 0, 0, 0, 10), 10, 10)
  expect_true(all(is.na(m_one)))
})

test_that("Dry bootstrap draws remain undefined when the pool contains wet years", {
  # Two dry Aprils and one wet April. Reconstructing the dry mean from the
  # pooled mean previously gave a finite NPBIAS near -9.3e15.
  obs <- c(rep(0, 60), 1:30 + 0.02)
  sim <- rep(2:31, 3)
  wy <- rep(1:3, each = 30)
  st <- precompute_wy_suffstats(sim, obs, wy, 1:3)
  dry <- metrics_from_suffstats(colSums(st$mat[1:2, ]), st$c_s, st$c_o)
  expect_true(all(is.na(dry)))

  mixed <- metrics_from_suffstats(colSums(st$mat[2:3, ]), st$c_s, st$c_o)
  expect_equal(mixed, cv_four_metrics(sim[wy > 1], obs[wy > 1]), tolerance = 1e-12)

  # Positive flows, however small, must not trigger the dry-period guard.
  low <- precompute_wy_suffstats(2:4 * 1e-15, 1:3 * 1e-15, rep(1, 3), 1)
  expect_true(all(is.finite(metrics_from_suffstats(low$mat[1, ], low$c_s, low$c_o))))
})

test_that("cv-plots.R skips incomplete 2nd POR dir (por_results_dir[j] regression) and handles Windows drive colons", {
  tmp <- tempfile("cv_reg_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  rc <- file.path(REPO_ROOT, "run-controller.R")
  pp <- file.path(REPO_ROOT, "postprocess.R")
  cvp <- file.path(REPO_ROOT, "cv-plots.R")

  # Create 1 POR + 2 CV folds and postprocess them
  for (cmd in list(
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--iterations", "5", "--num_cores", "2", "--seed", "1", "--overwrite"),
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--cvfold", "1", "--iterations", "5", "--num_cores", "2", "--seed", "2", "--overwrite"),
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--cvfold", "2", "--iterations", "5", "--num_cores", "2", "--seed", "3", "--overwrite"),
    c(pp, "--dir", tmp, "--basins", "FSSO3")
  )) {
    res <- run_rscript(cmd)
    expect_identical(res$status, 0L, paste(tail(res$output, 10), collapse = "\n"))
  }

  # Inject a Windows-style drive colon into Input Directory in run_settings.txt
  rs_path <- file.path(tmp, "FSSO3", "results_por_01", "run_settings.txt")
  rs_lines <- readLines(rs_path)
  rs_lines[2L] <- "Input Directory: C:\\Users\\hydro\\nwsrfs\\runs\\1zone"
  writeLines(rs_lines, rs_path)

  # Create a second incomplete POR directory (no postprocessing CSVs).
  # Previously `por_results_dir[i]` checked index 1 instead of index 2 and crashed!
  dir.create(file.path(tmp, "FSSO3", "results_por_02"), showWarnings = FALSE)

  # Run cv-plots.R under forced PSOCK
  r_cv <- run_rscript(
    c(cvp, "--dir", tmp, "--basins", "FSSO3", "--num_cores", "2", "--n_boot", "200", "--seed", "99"),
    env = c("NWSRFS_CLUSTER_TYPE=PSOCK")
  )
  expect_identical(r_cv$status, 0L, paste(tail(r_cv$output, 10), collapse = "\n"))
  expect_true(any(grepl("Not using results_por_02", r_cv$output, fixed = TRUE)), "skipped incomplete POR_02")
  expect_true(file.size(file.path(tmp, "cv_plots", "FSSO3_CV_Plot.png")) > 5000)
})

test_that("cv-plots.R preserves runs on non-finite POR/CV scores with --cleanup and handles empty Q95 subsets", {
  tmp <- tempfile("cv_edges_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  # Build a minimal synthetic postprocessed basin with 2 POR runs + 2 CV folds (instantaneous objective)
  b_dir <- file.path(tmp, "TESTB")
  dir.create(b_dir, recursive = TRUE)

  dates <- seq(as.Date("1985-10-01"), as.Date("1995-09-30"), by = "day")
  n_d <- length(dates)
  yr <- as.integer(format(dates, "%Y"))
  mo <- as.integer(format(dates, "%m"))
  dy <- as.integer(format(dates, "%d"))
  set.seed(123L)
  obs_d <- 100 + 50 * sin(seq_len(n_d) / 30) + stats::runif(n_d, 1, 20)
  sim_d <- obs_d * 1.05 + stats::rnorm(n_d, 0, 5)
  full_daily <- data.frame(year = yr, month = mo, day = dy, sim_flow_cfs = sim_d, flow_cfs = obs_d)

  # 6-hour inst table (1 step/day at hour 0 is sufficient for Q95 filtering)
  full_inst <- data.frame(year = yr, month = mo, day = dy, hour = 0L,
                          sim_flow_cfs = sim_d, flow_cfs = obs_d)
  # Observed inst file has high peak so we can test empty Q95 validation / POR subsets
  obs_inst_file <- data.frame(year = yr, month = mo, day = dy, hour = 0L, flow_cfs = obs_d)
  write_csv_df(obs_inst_file, file.path(b_dir, "flow_instantaneous_TESTB.csv"))

  make_run_dir <- function(name, daily_cal, daily_val = NULL, inst_cal = full_inst, inst_val = NULL) {
    dpath <- file.path(b_dir, name)
    dir.create(dpath, recursive = TRUE, showWarnings = FALSE)
    writeLines("Objective Function: lognse_kge", file.path(dpath, "run_settings.txt"))
    write_csv_df(daily_cal, file.path(dpath, "optimal_daily.csv"))
    write_csv_df(inst_cal, file.path(dpath, "optimal_6hr_inst.csv"))
    if (!is.null(daily_val)) write_csv_df(daily_val, file.path(dpath, "validation_daily.csv"))
    if (!is.null(inst_val)) write_csv_df(inst_val, file.path(dpath, "validation_6hr_inst.csv"))
  }

  f1_mask <- yr >= 1988L & yr <= 1990L
  f2_mask <- yr >= 1991L & yr <= 1993L
  make_run_dir("results_por_01", full_daily)
  make_run_dir("results_por_02", full_daily)
  make_run_dir("results_cv_1_01", full_daily[!f1_mask, ], full_daily[f1_mask, ], full_inst[!f1_mask, ], full_inst[f1_mask, ])
  make_run_dir("results_cv_2_01", full_daily[!f2_mask, ], full_daily[f2_mask, ], full_inst[!f2_mask, ], full_inst[f2_mask, ])

  cvp <- file.path(REPO_ROOT, "cv-plots.R")

  # 1. Constant month-8 obs in BOTH POR runs => NaN POR KGE => --cleanup must NOT delete POR or CV dirs
  por_const <- full_daily
  por_const$flow_cfs[por_const$month == 8L] <- 50
  write_csv_df(por_const, file.path(b_dir, "results_por_01", "optimal_daily.csv"))
  write_csv_df(por_const, file.path(b_dir, "results_por_02", "optimal_daily.csv"))

  r_por_nan <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--cleanup", "--num_cores", "1", "--n_boot", "20", "--seed", "1"))
  expect_identical(r_por_nan$status, 0L, paste(r_por_nan$output, collapse = "\n"))
  expect_true(any(grepl("no finite POR KGE score", r_por_nan$output, fixed = TRUE)))
  expect_true(dir.exists(file.path(b_dir, "results_por_01")), "POR_01 preserved when all POR scores NaN")
  expect_true(dir.exists(file.path(b_dir, "results_por_02")), "POR_02 preserved when all POR scores NaN")
  expect_true(dir.exists(file.path(b_dir, "results_cv_1_01")), "CV_1 preserved when POR scores NaN")

  # A fold fully inside warmup has no validation score, even with valid POR scores.
  write_csv_df(full_daily, file.path(b_dir, "results_por_01", "optimal_daily.csv"))
  write_csv_df(full_daily, file.path(b_dir, "results_por_02", "optimal_daily.csv"))
  write_csv_df(full_daily[1:365, ], file.path(b_dir, "results_cv_1_01", "validation_daily.csv"))
  before <- list.dirs(b_dir, FALSE, FALSE)
  warmup_only <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--cleanup", "--num_cores", "1"))
  expect_identical(warmup_only$status, 0L, paste(warmup_only$output, collapse = "\n"))
  expect_true(any(grepl("CV fold 1 has no finite KGE score", warmup_only$output, fixed = TRUE)))
  expect_identical(list.dirs(b_dir, FALSE, FALSE), before)
  write_csv_df(full_daily[f1_mask, ], file.path(b_dir, "results_cv_1_01", "validation_daily.csv"))

  # Make CV fold 1 month 8 constant => NaN CV fold score => skip cleanly without deleting
  cv1_const <- full_daily[!f1_mask, ]
  cv1_const$flow_cfs[cv1_const$month == 8L] <- 50
  write_csv_df(cv1_const, file.path(b_dir, "results_cv_1_01", "optimal_daily.csv"))

  r_cv_nan <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--cleanup", "--num_cores", "1", "--n_boot", "20", "--seed", "2"))
  expect_identical(r_cv_nan$status, 0L, paste(r_cv_nan$output, collapse = "\n"))
  expect_true(any(grepl("no finite KGE score", r_cv_nan$output, fixed = TRUE)))
  expect_true(dir.exists(file.path(b_dir, "results_por_01")))
  expect_true(dir.exists(file.path(b_dir, "results_cv_1_01")))

  # 2. Restore valid CV fold 1, but make BOTH fold 1 validation inst and POR inst stay strictly below Q95 threshold
  write_csv_df(full_daily[!f1_mask, ], file.path(b_dir, "results_cv_1_01", "optimal_daily.csv"))
  low_inst_val1 <- full_inst[f1_mask, ]
  low_inst_val1$flow_cfs <- 1
  write_csv_df(low_inst_val1, file.path(b_dir, "results_cv_1_01", "validation_6hr_inst.csv"))
  low_inst_por <- full_inst
  low_inst_por$flow_cfs <- 1
  write_csv_df(low_inst_por, file.path(b_dir, "results_por_01", "optimal_6hr_inst.csv"))
  write_csv_df(low_inst_por, file.path(b_dir, "results_por_02", "optimal_6hr_inst.csv"))

  r_q95_empty <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--num_cores", "1", "--n_boot", "50", "--seed", "3"))
  expect_identical(r_q95_empty$status, 0L, paste(r_q95_empty$output, collapse = "\n"))
  expect_true(file.size(file.path(tmp, "cv_plots", "TESTB_CV_Plot.png")) > 5000)
})

test_that("CV cleanup ranks by combined NKGE, then calibration NKGE, then directory order", {
  tmp <- tempfile("cv_ties_")
  b_dir <- file.path(tmp, "TESTB")
  dir.create(b_dir, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  # After warmup, the calibration and validation years have identical observations.
  dates <- seq(as.Date("2000-01-02"), as.Date("2002-12-31"), by = "day")
  daily <- data.frame(year = as.integer(format(dates, "%Y")),
                      month = as.integer(format(dates, "%m")),
                      day = as.integer(format(dates, "%d")))
  # Adding the monthly mean changes only the KGE bias term, giving NKGE 0.5 vs 1.
  daily$flow_cfs <- daily$day + daily$month
  write_csv_df(daily, file.path(b_dir, "flow_daily_TESTB.csv"))

  make_run <- function(name, cal_bias, val_bias = NULL) {
    path <- file.path(b_dir, name)
    dir.create(path)
    writeLines("Objective Function: kge_NULL", file.path(path, "run_settings.txt"))
    cal <- if (is.null(val_bias)) daily else daily[daily$year < 2002L, ]
    cal$sim_flow_cfs <- cal$flow_cfs + cal_bias * ave(cal$flow_cfs, cal$year, cal$month)
    write_csv_df(cal, file.path(path, "optimal_daily.csv"))
    inst <- cal[rep(seq_len(nrow(cal)), each = 4L), ]
    inst$hour <- rep(c(0L, 6L, 12L, 18L), nrow(cal))
    write_csv_df(inst, file.path(path, "optimal_6hr_inst.csv"))
    if (!is.null(val_bias)) {
      val <- daily[daily$year == 2002L, ]
      val$sim_flow_cfs <- val$flow_cfs + val_bias * ave(val$flow_cfs, val$month)
      write_csv_df(val, file.path(path, "validation_daily.csv"))
      file.create(file.path(path, "validation_6hr_inst.csv"))
    }
  }

  make_run("results_por_01", 0)
  make_run("results_por_02", 0)
  make_run("results_cv_1_01", 0, 3) # perfect calibration, lower combined score
  make_run("results_cv_1_02", 1, 0) # tied total, worse calibration
  make_run("results_cv_1_03", 0, 1) # first among the best calibrations
  make_run("results_cv_1_04", 0, 1)

  cmd <- c(file.path(REPO_ROOT, "cv-plots.R"), "--dir", tmp, "--basins", "TESTB",
           "--num_cores", "1", "--n_boot", "10", "--seed", "42")
  preview <- run_rscript(cmd)
  expect_identical(preview$status, 0L, paste(preview$output, collapse = "\n"))
  expect_true(any(grepl("CV best runs: +results_cv_1_03", preview$output)))
  expect_identical(length(list.dirs(b_dir, FALSE, FALSE)), 6L)

  cleaned <- run_rscript(c(cmd, "--cleanup"))
  expect_identical(cleaned$status, 0L, paste(cleaned$output, collapse = "\n"))
  expect_identical(list.dirs(b_dir, FALSE, FALSE), c("results_cv_1_03", "results_por_01"))
})
