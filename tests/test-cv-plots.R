# Tests for R/cv_metrics.R and cv-plots.R (bootstrap parity, bug regressions,
# core-count invariance, and PSOCK compatibility).

cat("\n=== test-cv-plots.R ===\n")

source(file.path(R_DIR, "cv_metrics.R"))

# Describe a simple six-hour local model for synthetic report fixtures.
# Ranking tests need recorded compatibility metadata just like real runs.
cv_test_settings <- function(objective = "kge_NULL", dt_hours = 6L) {
  run <- list(dt_hours = dt_hours, localflow_logic = TRUE, uh_type = "gamma",
              zone_names = "TESTB-1", uh_zone_names = "TESTB-1")
  run_settings_from_run(run, objective, shift_sf = TRUE)
}

# Expand a synthetic daily fixture to the full native instantaneous grid.
cv_test_inst <- function(daily, dt_hours = 6L) {
  hours <- seq.int(0L, 23L, by = dt_hours)
  inst <- daily[rep(seq_len(nrow(daily)), each = length(hours)), , drop = FALSE]
  inst$hour <- rep(hours, nrow(daily))
  inst
}

test_that("CV uses one elapsed-time cutoff for six-hour samples and complete days", {
  dates <- as.Date("1978-04-15") + 0:399
  daily <- data.frame(year = as.integer(format(dates, "%Y")), month = as.integer(format(dates, "%m")),
                      day = as.integer(format(dates, "%d")), flow_cfs = seq_along(dates))
  inst <- cv_test_inst(daily)
  # Start at 06:00. The daily and instantaneous boundaries differ by one step.
  inst <- inst[-1L, ]
  index <- seq_len(nrow(inst))
  withheld <- index <= 1480L
  # Missing observations and an out-of-order fold export must not shorten
  # the underlying model timeline or restart the cutoff after the fold split.
  inst$flow_cfs[c(700L, 1461L)] <- NA_real_
  grid <- recover_cv_scoring_grid(inst[!withheld, ], 6L, list(),
                                  inst[rev(which(withheld)), ])
  inst$flow_cfs <- seq_len(nrow(inst))
  daily$flow_cfs[1:365] <- 1e8
  inst$flow_cfs[1:1460] <- 1e8
  daily$flow_cfs[370] <- NA_real_
  inst$flow_cfs[1490] <- NA_real_
  daily_obs <- daily[-(10:20), ]
  inst_obs <- inst[-(20:60), ]
  expect_identical(cv_after_warmup(daily[360:375, ], grid), daily[367:375, ])
  expect_identical(cv_after_warmup(inst[1450:1470, ], grid, TRUE), inst[1461:1470, ])
  expect_equal(cv_high_flow_threshold(daily_obs, grid, FALSE),
               unname(quantile(daily$flow_cfs[367:399], 0.95, na.rm = TRUE)))
  expect_equal(cv_high_flow_threshold(inst_obs, grid, TRUE),
               unname(quantile(inst$flow_cfs[1461:nrow(inst)], 0.95, na.rm = TRUE)))
})

test_that("CV recovers SNAI1 and DSBT2 warmup keys from either export layout", {
  tmp <- tempfile("cv_grids_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  snai <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  dsbt <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  cols <- c("year", "month", "day", "hour")

  # Routing-only SNAI1 uses its upstream grid and a timestamp-only fold file.
  timeline <- read_csv_df(file.path(snai, "upflow_SHYI1.csv"))[cols]
  timeline$flow_cfs <- NA_real_
  original <- file.path(snai, "validation_cv_1.csv")
  stopifnot(file.copy(original, file.path(snai, "validation_cv_9.csv")))
  por <- recover_cv_scoring_grid(timeline, 6L, list(upflow_logic = TRUE))
  for (fold in c(1L, 9L)) {
    keys <- read_cv_fold(snai, fold, timeline)
    in_fold <- make_date_key(timeline, cols) %in% keys$inst
    cv <- recover_cv_scoring_grid(timeline[!in_fold, ], 6L, list(upflow_logic = TRUE),
                                   timeline[in_fold, ])
    expect_identical(cv, por)
    expect_identical(cv$inst[1L], 1980093000)
    expect_identical(min(cv$daily[cv$daily %in% keys$daily]), 19800930)
    expect_identical(min(cv$daily[!cv$daily %in% keys$daily]), 19901001)
  }

  # DSBT2 starts at noon. The first eligible instantaneous value is at noon
  # 365 days later, but the daily mean for that date started before the cutoff.
  timeline <- read_csv_df(file.path(dsbt, "forcing_por_DSBT2-1.csv"))[cols]
  keys <- read_cv_fold(dsbt, 1L, timeline)
  in_fold <- make_date_key(timeline, cols) %in% keys$inst
  por <- recover_cv_scoring_grid(timeline, 3L, list(localflow_logic = TRUE))
  cv <- recover_cv_scoring_grid(timeline[!in_fold, ], 3L, list(localflow_logic = TRUE),
                                 timeline[in_fold, ])
  expect_identical(cv, por)
  expect_identical(cv$inst[1L], 2001093012)
  expect_identical(cv$daily[1L], 20011001)
  expect_identical(tail(cv$daily, 1L), 20250929)
  cu <- recover_cv_scoring_grid(timeline, 3L, list(localflow_logic = TRUE, consuse_logic = TRUE))
  expect_identical(cu$inst[1L], 2001100100)
  expect_identical(cu$daily, cv$daily)
})

test_that("CV Q95 uses eligible keys and clean raw observations", {
  grid <- test_scoring_grid("2000-01-01 00:00:00", "2001-02-01 00:00:00", 6L)
  keys <- recover_cv_scoring_grid(grid, 6L, list())
  grid$flow_cfs <- seq_len(nrow(grid))
  expected <- cv_high_flow_threshold(grid, keys, TRUE)
  # A negative first reading for an eligible timestamp is replaced by the
  # first usable reading. A conflicting later duplicate must carry no weight.
  row <- WARMUP_DAYS * 4L + 2L
  raw <- rbind(transform(grid[row, ], flow_cfs = -999),
               grid, transform(grid[row, ], flow_cfs = 1e8))
  warnings <- character()
  cleaned <- withCallingHandlers(clean_observed_outlet(raw, "TESTB", "flow_instantaneous_TESTB.csv"),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(length(warnings), 1L)
  expect_true(grepl("negative flows converted to NA: 1; duplicate rows removed: 2", warnings, fixed = TRUE))
  expect_identical(cv_high_flow_threshold(cleaned, keys, TRUE), expected)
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

  # Include all four six-hour steps per day regardless of observation coverage.
  full_inst <- cv_test_inst(full_daily)
  # Observed inst file has high peak so we can test empty Q95 validation / POR subsets
  obs_inst_file <- full_inst[c("year", "month", "day", "hour", "flow_cfs")]
  write_csv_df(obs_inst_file, file.path(b_dir, "flow_instantaneous_TESTB.csv"))

  make_run_dir <- function(name, daily_cal, daily_val = NULL, inst_cal = full_inst, inst_val = NULL) {
    dpath <- file.path(b_dir, name)
    dir.create(dpath, recursive = TRUE, showWarnings = FALSE)
    write_run_settings(file.path(dpath, "run_settings.txt"), cv_test_settings("lognse_kge"))
    write_csv_df(daily_cal, file.path(dpath, "optimal_daily.csv"))
    write_csv_df(inst_cal, file.path(dpath, "optimal_6hr_inst.csv"))
    if (!is.null(daily_val)) write_csv_df(daily_val, file.path(dpath, "validation_daily.csv"))
    if (!is.null(inst_val)) write_csv_df(inst_val, file.path(dpath, "validation_6hr_inst.csv"))
  }

  f1_mask <- yr >= 1988L & yr <= 1990L
  f2_mask <- yr >= 1991L & yr <= 1993L
  make_run_dir("results_por_01", full_daily)
  make_run_dir("results_por_02", full_daily)
  f1_inst <- full_inst$year >= 1988L & full_inst$year <= 1990L
  f2_inst <- full_inst$year >= 1991L & full_inst$year <= 1993L
  make_run_dir("results_cv_1_01", full_daily[!f1_mask, ], full_daily[f1_mask, ],
               full_inst[!f1_inst, ], full_inst[f1_inst, ])
  make_run_dir("results_cv_2_01", full_daily[!f2_mask, ], full_daily[f2_mask, ],
               full_inst[!f2_inst, ], full_inst[f2_inst, ])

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
  early <- seq_len(nrow(full_daily)) <= WARMUP_DAYS
  early_inst <- seq_len(nrow(full_inst)) <= WARMUP_DAYS * 4L
  make_run_dir("results_cv_1_01", full_daily[!early, ], full_daily[early, ],
               full_inst[!early_inst, ], full_inst[early_inst, ])
  before <- list.dirs(b_dir, FALSE, FALSE)
  warmup_only <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--cleanup", "--num_cores", "1"))
  expect_identical(warmup_only$status, 0L, paste(warmup_only$output, collapse = "\n"))
  expect_true(any(grepl("CV fold 1 has no finite KGE score", warmup_only$output, fixed = TRUE)))
  expect_identical(list.dirs(b_dir, FALSE, FALSE), before)
  make_run_dir("results_cv_1_01", full_daily[!f1_mask, ], full_daily[f1_mask, ],
               full_inst[!f1_inst, ], full_inst[f1_inst, ])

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
  low_inst_val1 <- full_inst[f1_inst, ]
  low_inst_val1$flow_cfs <- 1
  write_csv_df(low_inst_val1, file.path(b_dir, "results_cv_1_01", "validation_6hr_inst.csv"))
  low_inst_por <- full_inst
  low_inst_por$flow_cfs <- 1
  write_csv_df(low_inst_por, file.path(b_dir, "results_por_01", "optimal_6hr_inst.csv"))
  write_csv_df(low_inst_por, file.path(b_dir, "results_por_02", "optimal_6hr_inst.csv"))

  r_q95_empty <- run_rscript(c(cvp, "--dir", tmp, "--basins", "TESTB", "--num_cores", "1", "--n_boot", "50", "--seed", "3"))
  expect_identical(r_q95_empty$status, 0L, paste(r_q95_empty$output, collapse = "\n"))
  expect_true(any(grepl("TESTB, fold 1, metric .*Instantaneous.*0 usable pairs",
                       r_q95_empty$output)))
  expect_true(file.size(file.path(tmp, "cv_plots", "TESTB_CV_Plot.png")) > 5000)
})

test_that("CV cleanup ranks by combined NKGE, then calibration NKGE, then directory order", {
  tmp <- tempfile("cv_ties_")
  b_dir <- file.path(tmp, "TESTB")
  dir.create(b_dir, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  # After warmup, the calibration and validation water years have identical
  # observations. Use a complete validation water year to exercise cleanup
  # after a successful bootstrap comparison.
  dates <- seq(as.Date("1999-10-02"), as.Date("2002-09-30"), by = "day")
  withheld <- dates >= as.Date("2001-10-01")
  daily <- data.frame(year = as.integer(format(dates, "%Y")),
                      month = as.integer(format(dates, "%m")),
                      day = as.integer(format(dates, "%d")))
  # Adding the monthly mean changes only the KGE bias term, giving NKGE 0.5 vs 1.
  daily$flow_cfs <- daily$day + daily$month
  write_csv_df(daily, file.path(b_dir, "flow_daily_TESTB.csv"))

  # The last daily mean needs its closing midnight. Put that sample in the
  # same period as the preceding day so December stays comparable across years.
  last_sample <- function(inst) {
    endpoint <- tail(inst, 1L)
    endpoint$year <- 2002L
    endpoint$month <- 10L
    endpoint$day <- 1L
    endpoint$hour <- 0L
    rbind(inst, endpoint)
  }
  make_run <- function(name, cal_bias, val_bias = NULL) {
    path <- file.path(b_dir, name)
    dir.create(path)
    # Request instantaneous high-flow metrics without supplying observations at
    # that cadence. Daily observations must still decide the combined winner.
    write_run_settings(file.path(path, "run_settings.txt"), cv_test_settings("kge_kge"))
    cal <- if (is.null(val_bias)) daily else daily[!withheld, ]
    cal$sim_flow_cfs <- cal$flow_cfs + cal_bias * ave(cal$flow_cfs, cal$year, cal$month)
    write_csv_df(cal, file.path(path, "optimal_daily.csv"))
    inst <- cv_test_inst(cal)
    inst$flow_cfs <- NA_real_
    if (is.null(val_bias)) inst <- last_sample(inst)
    write_csv_df(inst, file.path(path, "optimal_6hr_inst.csv"))
    if (!is.null(val_bias)) {
      val <- daily[withheld, ]
      val$sim_flow_cfs <- val$flow_cfs + val_bias * ave(val$flow_cfs, val$month)
      write_csv_df(val, file.path(path, "validation_daily.csv"))
      validation_inst <- cv_test_inst(val)
      validation_inst$flow_cfs <- NA_real_
      write_csv_df(last_sample(validation_inst), file.path(path, "validation_6hr_inst.csv"))
    }
  }

  make_run("results_por_01", 0)
  make_run("results_por_02", 0)
  make_run("results_cv_1_01", 0, 3)    # best calibration, lower combined score
  make_run("results_cv_1_02", 1, 0.25) # tied total, worse calibration
  make_run("results_cv_1_03", 0.25, 1) # first among the tied best runs
  make_run("results_cv_1_04", 0.25, 1)
  make_run("results_cv_1_05", 0, NA_real_) # no finite validation score

  cmd <- c(file.path(REPO_ROOT, "cv-plots.R"), "--dir", tmp, "--basins", "TESTB",
           "--num_cores", "1", "--n_boot", "10", "--seed", "42")
  preview <- run_rscript(cmd)
  expect_identical(preview$status, 0L, paste(preview$output, collapse = "\n"))
  expect_true(any(grepl("CV best runs: +results_cv_1_03", preview$output)))
  expect_true(any(grepl("0 usable pairs; observation file is missing: flow_instantaneous_TESTB.csv",
                       preview$output, fixed = TRUE)))
  expect_true(file.size(file.path(tmp, "cv_plots", "TESTB_CV_Plot.png")) > 5000)
  expect_identical(length(list.dirs(b_dir, FALSE, FALSE)), 7L)

  cleaned <- run_rscript(c(cmd, "--cleanup"))
  expect_identical(cleaned$status, 0L, paste(cleaned$output, collapse = "\n"))
  expect_true(any(grepl("CV best runs: +results_cv_1_03", cleaned$output)))
  expect_identical(list.dirs(b_dir, FALSE, FALSE),
                   c("results_cv_1_03", "results_cv_1_05", "results_por_01"))
})

test_that("CV compatibility checks every recorded field and resolves legacy defaults", {
  baseline <- cv_test_settings()
  different <- list(objective_function = "NSE_NULL", dt_hours = 3L, shift_sf = FALSE,
                    forcing_adj_effective = "pet", uh_type = "ordinate",
                    zone_names = "B-1", uh_zone_names = "B", upflow_names = "UP",
                    nwsrfsr_version = "1.0.0")
  for (flag in RUN_COMPONENT_FLAGS) different[[flag]] <- !baseline[[flag]]
  path <- tempfile("cv_metadata_", fileext = ".txt")
  on.exit(unlink(path), add = TRUE)
  for (key in names(different)) {
    changed <- baseline
    changed[[key]] <- different[[key]]
    write_run_settings(path, changed)
    issues <- cv_run_settings_issues(list(results_por_01 = baseline,
                                         results_cv_1_01 = read_run_settings(path)))
    expect_true(any(startsWith(issues, paste0(key, " (conflict)"))), key)
    expect_true(any(grepl("results_por_01=.*results_cv_1_01=", issues)), key)
  }

  # Identifier order is part of the layout. Requested forcing types are
  # interchangeable when their effective sets agree.
  other <- baseline
  other$forcing_adj <- "ptps,map,pet,mat"
  other$forcing_adj_effective <- rev(baseline$forcing_adj_effective)
  expect_identical(length(cv_run_settings_issues(list(por = baseline, cv = other))), 0L)
  other$zone_names <- baseline$zone_names <- c("TESTB-1", "TESTB-2")
  other$zone_names <- rev(other$zone_names)
  expect_true(any(grepl("^zone_names .*conflict", cv_run_settings_issues(list(por = baseline, cv = other)))))

  # Omit the three replay options and the saved effective set. Known flags
  # still establish how the legacy requested default applies to this model.
  legacy <- baseline
  legacy[c("dt_hours", "shift_sf", "forcing_adj", "forcing_adj_effective")] <- NULL
  write_run_settings(path, legacy, header = "Input Directory: C:\\runs\\example")
  parsed <- suppressWarnings(read_run_settings(path))
  expect_identical(parsed$header$input_directory, "C:\\runs\\example")
  expect_identical(length(cv_run_settings_issues(list(por = baseline, cv = parsed))), 0L)

  legacy$nwsrfsr_version <- NULL
  legacy$ptps_logic <- NULL
  write_run_settings(path, legacy)
  parsed <- suppressWarnings(read_run_settings(path))
  issues <- cv_run_settings_issues(list(por = baseline, cv = parsed))
  expect_true(any(grepl("nwsrfsr_version .*cv=<unknown>", issues)))
  expect_true(any(grepl("ptps_logic .*cv=<unknown>", issues)))
  expect_true(any(grepl("forcing_adj_effective .*cv=<unknown>", issues)))
})

test_that("CV metadata conflicts preserve all runs and separate three- and six-hour basins still plot", {
  tmp <- tempfile("cv_compatibility_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dates <- seq(as.Date("2000-01-01"), as.Date("2004-12-31"), by = "day")
  daily <- data.frame(year = as.integer(format(dates, "%Y")),
                      month = as.integer(format(dates, "%m")),
                      day = as.integer(format(dates, "%d")))
  daily$flow_cfs <- daily$day + daily$month
  daily$sim_flow_cfs <- daily$flow_cfs * 1.1
  # Keep the compatible basins' validation period eligible for bootstrap so
  # this fixture still exercises cleanup after a successful comparison.
  withheld <- daily$year + (daily$month >= 10L) == 2003L
  por <- "results_por_01"
  cv <- "results_cv_1_01"
  competitor <- "results_cv_1_02"
  bad_metadata <- c("BADFOLD", "BADPOR", "BADSTEP", "UNKNOWN", "MALFORMED")
  bad_grids <- c("GAP", "OVERLAP", "SPACING")
  basins <- c(bad_metadata, bad_grids, "GOOD3", "GOOD6")
  inventories <- list()

  for (basin in basins) {
    path <- file.path(tmp, basin)
    dir.create(path)
    hours <- if (basin == "GOOD3") 3L else 6L
    inst <- cv_test_inst(daily, hours)
    inst_withheld <- inst$year + (inst$month >= 10L) == 2003L
    write_csv_df(inst, file.path(path, paste0("flow_instantaneous_", basin, ".csv")))
    filenames <- run_output_filenames(hours)

    for (run in c(por, cv, competitor)) {
      dest <- file.path(path, run)
      dir.create(dest)
      is_cv <- run != por
      settings <- cv_test_settings("kge_kge", hours)
      if (basin == "BADFOLD" && run == competitor) settings$shift_sf <- FALSE
      if (basin == "BADPOR" && run == por) settings$forcing_adj_effective <- "pet"
      # A full set of six-hour exports with a three-hour header is stale.
      if (basin == "BADSTEP" && run == competitor) settings$dt_hours <- 3L
      if (basin == "UNKNOWN" && run == competitor) settings$nwsrfsr_version <- NULL
      write_run_settings(file.path(dest, "run_settings.txt"), settings,
                         header = paste("Seed:", match(run, c(por, cv, competitor))))
      write_csv_df(daily[!withheld | !is_cv, ], file.path(dest, "optimal_daily.csv"))
      write_csv_df(inst[!inst_withheld | !is_cv, ], file.path(dest, filenames[["optimal_inst"]]))
      if (is_cv) {
        write_csv_df(daily[withheld, ], file.path(dest, "validation_daily.csv"))
        write_csv_df(inst[inst_withheld, ], file.path(dest, filenames[["validation_inst"]]))
      }
    }

    if (basin == "MALFORMED") {
      cat("dt_hours: 6\n", file = file.path(path, competitor, "run_settings.txt"), append = TRUE)
    }
    if (basin %in% bad_grids) {
      # Damage one complete run's grid while leaving a compatible alternative.
      # A missing row, overlapping fold timestamp or mismatched cadence must
      # block the entire basin before ranking or cleanup.
      run <- if (basin == "SPACING") por else competitor
      path_bad <- file.path(path, run, filenames[["optimal_inst"]])
      bad <- read_csv_df(path_bad)
      bad <- switch(basin, GAP = bad[-3L, ], OVERLAP = rbind(bad, inst[inst_withheld, ][1L, ]),
                    SPACING = bad[bad$hour == 0L, ])
      write_csv_df(bad, path_bad)
    }
    if (basin == "GOOD3") {
      # Exercise raw observation cleanup through the CLI without changing the
      # postprocessed simulations or their timestamps.
      write_csv_df(rbind(inst, transform(inst[nrow(inst), ], flow_cfs = -999)),
                   file.path(path, "flow_instantaneous_GOOD3.csv"))
    }
    if (basin == "GOOD6") {
      # A compatible competitor can use a different seed and equivalent
      # forcing sets in a different order. An incomplete directory survives.
      settings_path <- file.path(path, competitor, "run_settings.txt")
      lines <- sub("^forcing_adj_effective:.*$", "forcing_adj_effective: pet,map,mat",
                   readLines(settings_path))
      writeLines(lines, settings_path)
      dir.create(file.path(path, "results_por_02"))
      writeLines("dt_hours: invalid", file.path(path, "results_por_02", "run_settings.txt"))
    }
    inventories[[basin]] <- list.files(path, recursive = TRUE)
  }

  result <- run_rscript(c(file.path(REPO_ROOT, "cv-plots.R"), "--dir", tmp,
                          "--basins", basins, "--cleanup", "--num_cores", "1",
                          "--n_boot", "10", "--seed", "27"))
  expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))
  for (basin in c(bad_metadata, bad_grids)) {
    expect_true(any(grepl(paste("Skipping basin", basin), result$output, fixed = TRUE)), basin)
    expect_identical(list.files(file.path(tmp, basin), recursive = TRUE), inventories[[basin]])
    expect_false(file.exists(file.path(tmp, "cv_plots", paste0(basin, "_CV_Plot.png"))))
  }
  expect_true(any(grepl("shift_sf .*results_cv_1_01=TRUE, results_cv_1_02=FALSE", result$output)))
  expect_true(any(grepl("forcing_adj_effective .*results_por_01=pet", result$output)))
  expect_true(any(grepl("results_cv_1_02: saved dt_hours=3.*6hr_inst.csv", result$output)))
  expect_true(any(grepl("nwsrfsr_version .*results_cv_1_02=<unknown>", result$output)))
  expect_true(any(grepl("MALFORMED.*results_cv_1_02.*Duplicate setting: dt_hours", result$output)))
  expect_true(any(grepl("results_cv_1_02:.*equal whole-hour spacing", result$output)))
  expect_true(any(grepl("results_cv_1_02: Duplicate or overlapping", result$output)))
  expect_true(any(grepl("results_por_01:.*complete instantaneous model grid", result$output)))
  expect_true(any(grepl("GOOD3.*negative flows converted to NA: 1; duplicate rows removed: 1",
                       result$output)))
  expect_true(any(grepl("Not using results_por_02", result$output, fixed = TRUE)))
  for (basin in c("GOOD3", "GOOD6")) {
    expect_true(file.size(file.path(tmp, "cv_plots", paste0(basin, "_CV_Plot.png"))) > 5000)
    expect_false(dir.exists(file.path(tmp, basin, competitor)))
    expect_true(dir.exists(file.path(tmp, basin, por)))
    expect_true(dir.exists(file.path(tmp, basin, cv)))
  }
  expect_true(dir.exists(file.path(tmp, "GOOD6", "results_por_02")))
  raw <- read_csv_df(file.path(tmp, "GOOD3", "flow_instantaneous_GOOD3.csv"))
  expect_equal(tail(raw$flow_cfs, 1L), -999)
})

# Capture the reporting warnings so the tests can assert the context and
# still check the returned values from the same call.
cv_test_validation_report <- function(...) {
  messages <- character()
  metrics <- withCallingHandlers(
    compute_cv_performance(...),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(metrics = metrics, warnings = messages)
}

test_that("NRKW1 and WGCM8 retain daily validation metrics without instantaneous observations", {
  tmp <- tempfile("cv_observation_coverage_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  expected <- list(NRKW1 = c(3653L, 4018L), WGCM8 = 3288L)
  cols <- c("year", "month", "day", "hour")
  for (basin in names(expected)) {
    path <- copy_basin_inputs(REPO_ROOT, "2zone", basin, tmp)
    grid <- read_csv_df(file.path(path, paste0("forcing_por_", basin, "-1.csv")))[cols]
    obs_files <- file.path(path, paste0(c("flow_daily_", "flow_instantaneous_"), basin, ".csv"))
    raw <- lapply(obs_files, read_csv_df)
    daily_obs <- clean_observed_outlet(raw[[1L]], basin, obs_files[1L])
    inst_obs <- clean_observed_outlet(raw[[2L]], basin, obs_files[2L])
    calendar <- test_complete_dates(grid)
    folds <- seq_along(expected[[basin]])

    # Verify observation coverage on the actual saved basin grid and fold
    # definitions before supplying any synthetic model output.
    daily <- lapply(folds, function(fold) {
      keys <- read_cv_fold(path, fold, grid)
      masks <- derive_scoring_masks(grid, 6L, calendar, list(localflow_logic = TRUE),
                                    daily_obs, inst_obs, keys)
      observed_daily <- with(masks$daily, eligible & validation & observed)
      observed_inst <- with(masks$instantaneous, eligible & validation & observed)
      expect_identical(sum(observed_daily), expected[[basin]][fold])
      expect_identical(sum(observed_inst), 0L)
      sub <- daily_obs[masks$daily$obs_index[observed_daily], c("year", "month", "day", "flow_cfs")]
      sub$sim_flow_cfs <- 1.1 * sub$flow_cfs
      sub$period <- "valid"
      sub$fold <- as.character(fold)
      sub
    })

    result <- cv_test_validation_report(do.call(rbind, daily), data.frame(), TRUE, basin)
    for (fold in folds) {
      metrics <- result$metrics[result$metrics$fold == fold, ]
      expect_identical(nrow(metrics), 20L)
      expect_true(all(is.finite(metrics$value[metrics$temporal == "All Daily"])))
      high <- metrics[grepl("Instantaneous", metrics$temporal, fixed = TRUE), ]
      expect_identical(high$metric, c("nnse", "npbias", "nkge", "R2"))
      expect_identical(high$value, rep(NA_real_, 4L))
      messages <- grep(paste0(basin, ", fold ", fold, ", metric .*Instantaneous.*0 usable pairs"),
                       result$warnings, value = TRUE)
      expect_identical(length(messages), 4L)
    }
  }
})

test_that("validation metrics retain supported values independently for incomplete and complete folds", {
  dates <- seq(as.Date("2001-01-01"), as.Date("2003-12-31"), by = "day")
  complete <- data.frame(year = as.integer(format(dates, "%Y")),
                         month = as.integer(format(dates, "%m")),
                         day = as.integer(format(dates, "%d")),
                         flow_cfs = seq_along(dates), period = "valid", fold = "1")
  complete$sim_flow_cfs <- complete$flow_cfs * 1.05
  daily <- rbind(complete, transform(complete, fold = "2", sim_flow_cfs = 10))
  q95 <- complete[10:30, ]
  high <- rbind(q95, transform(q95[1:3, ], fold = "2", flow_cfs = 10, sim_flow_cfs = 9:11))
  result <- cv_test_validation_report(daily, high, TRUE, "TESTB")

  # The fully covered fold retains the existing formulas for all categories.
  mth <- vapply(split(complete, complete$month),
                function(x) cv_four_metrics(x$sim_flow_cfs, x$flow_cfs), numeric(4L))
  apr <- seasonal_volumes_by_year(complete, 4:9)
  jan <- seasonal_volumes_by_year(complete, 1:7)
  reference <- c(cv_four_metrics(complete$sim_flow_cfs, complete$flow_cfs), rowMeans(mth),
                 cv_four_metrics(apr$sim_volume, apr$volume),
                 cv_four_metrics(jan$sim_volume, jan$volume),
                 cv_four_metrics(q95$sim_flow_cfs, q95$flow_cfs))
  expect_equal(result$metrics$value[result$metrics$fold == "1"], unname(reference))
  expect_false(any(grepl("TESTB, fold 1, metric", result$warnings, fixed = TRUE)))

  # Constant simulated values rule out correlation and KGE, but NSE and bias
  # still have enough information. Constant observed high flows leave bias.
  fold2 <- result$metrics[result$metrics$fold == "2", ]
  expect_identical(is.finite(fold2$value[fold2$temporal == "All Daily"]),
                   c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(is.finite(fold2$value[grepl("Instantaneous", fold2$temporal)]),
                   c(FALSE, TRUE, FALSE, FALSE))
  expect_true(any(grepl("fold 2, metric nnse .*Instantaneous.*3 usable pairs; observations have zero variance",
                       result$warnings)))
  expect_true(any(grepl("fold 2, metric R2 .*Monthly Binned.*Jan .*simulated values have zero variance",
                       result$warnings)))

  # A single high-flow pair supports bias alone. No daily values are used as
  # a fallback for the other instantaneous metrics.
  one <- cv_test_validation_report(complete, q95[1L, ], TRUE, "TESTB")
  high_values <- one$metrics$value[grepl("Instantaneous", one$metrics$temporal)]
  expect_identical(high_values, c(NA_real_, 0.95, NA_real_, NA_real_))
  expect_true(any(grepl("1 usable pairs; requires at least two pairs", one$warnings, fixed = TRUE)))
  expect_error(compute_cv_performance(complete, data.frame(fold = "1"), TRUE, "TESTB"),
               "Expected fold, period and flow pairs")
})

# Label daily dates without relying on observed values. A missing observation
# still occupies a day on the model grid.
cv_test_dates <- function(dates) {
  data.frame(year = as.integer(format(dates, "%Y")),
             month = as.integer(format(dates, "%m")),
             day = as.integer(format(dates, "%d")), flow_cfs = NA_real_)
}

test_that("bootstrap coverage uses exact water years independently of missing flows", {
  dates <- seq(as.Date("1999-09-29"), as.Date("2004-10-02"), by = "day")
  por <- cv_test_dates(dates)
  # A missing leap day and compensating duplicate keep the row count at 366,
  # but that water year is ineligible for the reference pool.
  gap <- dates == as.Date("2004-02-29")
  por[gap, ] <- por[which(gap) - 1L, ]

  fold <- function(id, from, to) {
    transform(cv_test_dates(seq(as.Date(from), as.Date(to), by = "day")), fold = id, period = "valid")
  }
  cv <- rbind(
    fold("1", "1999-10-01", "2000-09-30"),
    fold("2", "2000-01-01", "2002-09-30"),
    fold("3", "1999-10-01", "2000-09-30"),
    fold("3", "2001-10-01", "2002-09-30"),
    fold("4", "2003-10-01", "2004-09-30"),
    fold("5", "1999-10-01", "2000-02-28"),
    fold("5", "2000-03-01", "2000-09-30")
  )
  warnings <- character()
  plan <- withCallingHandlers(cv_bootstrap_plan(por, cv, "TESTB"), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(plan$pool, 2000:2003)
  expect_identical(plan$folds, "1")
  expect_identical(plan$sample_size, 1L)
  expect_identical(length(warnings), 4L)
  expect_true(any(grepl("TESTB, fold 2:.*partial water year", warnings)))
  expect_true(any(grepl("TESTB, fold 3:.*gaps", warnings)))
  expect_true(any(grepl("TESTB, fold 4:.*outside the complete period-of-record pool: 2004", warnings)))
  expect_true(any(grepl("TESTB, fold 5:.*gaps", warnings)))

  # A full leap-year fold has 366 calendar dates even with no observed flows.
  expect_identical(sum(cv$fold == "1"), 366L)
  expect_true(all(is.na(cv$flow_cfs)))
  no_pool <- suppressWarnings(cv_bootstrap_plan(por[por$year == 2000L, ], cv[cv$fold == "1", ], "TESTB"))
  expect_identical(no_pool$pool, integer())
  expect_identical(no_pool$folds, character())
  expect_identical(no_pool$sample_size, 0L)
})

test_that("bootstrap coverage tolerates small POR record-boundary partial years without allowing interior partials", {
  # Mirrors FSSO3/NRKW1/SAKW1/WCHW1/WGCM8: leap-year 365-day warmup starts on
  # 1980-09-30 (1-day WY1980 stub) and daily output ends on 1986-09-28 (363-day WY1986).
  por <- cv_test_dates(seq(as.Date("1980-09-30"), as.Date("1986-09-28"), by = "day"))
  fold <- function(id, from, to) {
    transform(cv_test_dates(seq(as.Date(from), as.Date(to), by = "day")), fold = id, period = "valid")
  }
  cv <- rbind(
    fold("1", "1980-09-30", "1982-09-30"),  # 1-day leading stub at por_min + 2 full WYs -> 2 WYs
    fold("2", "1982-10-01", "1984-09-30"),  # 2 exact full WYs -> 2 WYs
    fold("3", "1984-10-01", "1986-09-28"),  # 1 full WY + 363-day trailing WY at por_max -> 2 WYs
    fold("4", "1981-09-30", "1983-09-30"),  # 1-day interior stub NOT at por_min -> rejected
    fold("5", "1985-10-01", "1986-09-28")   # 0 complete WYs -> rejected
  )
  warnings <- character()
  plan <- withCallingHandlers(cv_bootstrap_plan(por, cv, "BOUND"), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(plan$pool, 1981:1985)
  expect_identical(plan$folds, c("1", "2", "3"))
  expect_identical(plan$sample_size, 2L)
  expect_identical(length(warnings), 2L)
  expect_true(any(grepl("BOUND, fold 4:.*partial water year", warnings)))
  expect_true(any(grepl("BOUND, fold 5:.*partial water year", warnings)))

  # A large mid-year partial at por_min (e.g., 6 months) is still rejected.
  mid_por <- cv_test_dates(seq(as.Date("2000-04-01"), as.Date("2003-09-30"), by = "day"))
  mid_cv <- fold("1", "2000-04-01", "2002-09-30")
  mid_plan <- suppressWarnings(cv_bootstrap_plan(mid_por, mid_cv, "MID"))
  expect_identical(mid_plan$folds, character())
  expect_identical(mid_plan$sample_size, 0L)
})

test_that("CV plots retain unsupported folds and bootstrap only supported periods under PSOCK", {
  tmp <- tempfile("cv_boot_coverage_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- "TESTB"
  path <- file.path(tmp, basin)
  dir.create(path)
  start <- as.Date("1998-10-01")
  end <- as.Date("2005-09-30")
  dates <- seq(start, end, by = "day")
  daily <- cv_test_dates(dates)
  daily$flow_cfs <- daily$day + daily$month
  daily$sim_flow_cfs <- daily$flow_cfs * 1.1
  write_csv_df(daily, file.path(path, "flow_daily_TESTB.csv"))

  # Append the midnight that closes the final daily mean. Each CV run's
  # calibration and validation exports together reconstruct this same grid.
  timeline <- cv_test_inst(daily)
  last <- transform(tail(timeline, 1L), year = 2005L, month = 10L, day = 1L, hour = 0L)
  timeline <- rbind(timeline, last)
  inst_dates <- c(rep(dates, each = 4L), end + 1L)
  make_run <- function(name, valid_days = as.Date(character())) {
    run <- file.path(path, name)
    dir.create(run)
    write_run_settings(file.path(run, "run_settings.txt"), cv_test_settings())
    day_valid <- dates %in% valid_days
    inst_valid <- inst_dates %in% valid_days
    write_csv_df(daily[!day_valid, ], file.path(run, "optimal_daily.csv"))
    write_csv_df(timeline[!inst_valid, ], file.path(run, "optimal_6hr_inst.csv"))
    if (length(valid_days)) {
      write_csv_df(daily[day_valid, ], file.path(run, "validation_daily.csv"))
      write_csv_df(timeline[inst_valid, ], file.path(run, "validation_6hr_inst.csv"))
    }
  }
  make_run("results_por_01")
  make_run("results_por_02")
  water_year <- daily$year + (daily$month >= 10L)
  make_run("results_cv_1_01", dates[water_year == 2000L])
  make_run("results_cv_2_01", dates[dates >= as.Date("2001-01-01") & water_year <= 2002L])
  make_run("results_cv_3_01", dates[water_year %in% c(2003L, 2005L)])

  cmd <- c(file.path(REPO_ROOT, "cv-plots.R"), "--dir", tmp, "--basins", basin,
           "--num_cores", "2", "--n_boot", "20", "--seed", "217")
  env <- c("NWSRFS_CLUSTER_TYPE=PSOCK")
  out <- file.path(tmp, "cv_plots", "TESTB_CV_Plot.png")
  first <- run_rscript(cmd, env = env)
  expect_identical(first$status, 0L, paste(first$output, collapse = "\n"))
  expect_true(any(grepl("fold 2:.*partial water year", first$output)))
  expect_true(any(grepl("fold 3:.*gaps", first$output)))
  expect_true(any(grepl("20 draws on 2 worker(s), 1 water year(s) per draw for fold(s) 1",
                       first$output, fixed = TRUE)))
  expect_true(file.size(out) > 5000)
  hash <- tools::md5sum(out)
  second <- run_rscript(cmd, env = env)
  expect_identical(second$status, 0L, paste(second$output, collapse = "\n"))
  expect_identical(tools::md5sum(out), hash)

  # Move the only comparable fold out of the basin. A fresh CV-only plot
  # should still be written, and cleanup should preserve the two POR runs.
  stopifnot(file.rename(file.path(path, "results_cv_1_01"), file.path(tmp, "complete_fixture")))
  before <- list.files(path, recursive = TRUE)
  unlink(out)
  cv_only <- run_rscript(c(cmd, "--cleanup"), env = env)
  expect_identical(cv_only$status, 0L, paste(cv_only$output, collapse = "\n"))
  expect_true(any(grepl("No supported bootstrap comparisons for TESTB; writing CV metrics only",
                       cv_only$output, fixed = TRUE)))
  expect_false(any(grepl("Performing Stationary Bootstrapping", cv_only$output, fixed = TRUE)))
  expect_true(file.size(out) > 5000)
  expect_identical(list.files(path, recursive = TRUE), before)
})
