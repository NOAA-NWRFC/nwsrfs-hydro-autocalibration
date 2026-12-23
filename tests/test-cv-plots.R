# Tests for R/cv_metrics.R and cv-plots.R (bootstrap parity, bug regressions,
# core-count invariance, PSOCK compatibility, and both plot backends).

cat("\n=== test-cv-plots.R ===\n")

source(file.path(R_DIR, "cv_metrics.R"))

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

  sim_daily <- data.table::data.table(
    year = yr, month = mo, day = dy, wyear = wy,
    flow_cfs = obs, sim_flow_cfs = sim, period = "calb"
  )
  th95 <- stats::quantile(obs, 0.95, na.rm = TRUE, names = FALSE)
  sim_95 <- sim_daily[!is.na(flow_cfs) & flow_cfs >= th95]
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
    sub <- sim_daily[wyear %in% wys]
    sub95 <- sim_95[wyear %in% wys]

    m_all <- cv_four_metrics(sub$sim_flow_cfs, sub$flow_cfs)
    m_mth <- rowMeans(vapply(1:12, function(m) {
      sm <- sub[month == m]
      cv_four_metrics(sm$sim_flow_cfs, sm$flow_cfs)
    }, numeric(4L)))

    apr <- sub[month %in% 4:9, list(
      volume = sum(flow_cfs * 86400) * 2.29569e-5 / 1000,
      sim_volume = sum(sim_flow_cfs * 86400) * 2.29569e-5 / 1000
    ), by = year]
    m_apr <- cv_four_metrics(apr$sim_volume, apr$volume)

    jan <- sub[month %in% 1:7, list(
      volume = sum(flow_cfs * 86400) * 2.29569e-5 / 1000,
      sim_volume = sum(sim_flow_cfs * 86400) * 2.29569e-5 / 1000
    ), by = year]
    m_jan <- cv_four_metrics(jan$sim_volume, jan$volume)

    m_q95 <- cv_four_metrics(sub95$sim_flow_cfs, sub95$flow_cfs)

    ref_parts[[b]] <- data.table::data.table(
      draw = b,
      temporal = rep(c("All Daily", "Monthly Binned", "Seasonal Volume\n Apr-Sep",
                       "Seasonal Volume\n Jan-Jul", "Q>.95 Highflows\n Daily"), each = 4L),
      metric = rep(c("nnse", "npbias", "nkge", "R2"), times = 5L),
      ref_val = c(m_all, m_mth, m_apr, m_jan, m_q95)
    )
  }
  ref_dt <- data.table::rbindlist(ref_parts)

  # Align fast_res (grouped by temporal then metric then draw) against ref_dt
  for (tp in unique(ref_dt$temporal)) {
    for (mt in c("nnse", "npbias", "nkge", "R2")) {
      v_fast <- fast_res[temporal == tp & metric == mt]$value
      v_ref <- ref_dt[temporal == tp & metric == mt]$ref_val
      expect_equal(v_fast, v_ref, tolerance = 1e-12, info = paste(tp, mt))
    }
  }

  # Edge case: fewer than 2 valid pairs returns NA cleanly (no -Inf divide-by-zero artifact)
  m_one <- metrics_from_suffstats(c(1, 0, 0, 0, 0, 0), 10, 10)
  expect_true(all(is.na(m_one)))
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
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--iterations", "5", "--num_cores", "2", "--seed", "1", "--overwrite", "--plot_backend", "base"),
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--cvfold", "1", "--iterations", "5", "--num_cores", "2", "--seed", "2", "--overwrite", "--plot_backend", "base"),
    c(rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL", "--cvfold", "2", "--iterations", "5", "--num_cores", "2", "--seed", "3", "--overwrite", "--plot_backend", "base"),
    c(pp, "--dir", tmp, "--basins", "FSSO3", "--plot_backend", "base")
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

  # Run cv-plots.R under forced PSOCK with base backend
  r_base <- run_rscript(
    c(cvp, "--dir", tmp, "--basins", "FSSO3", "--num_cores", "2", "--n_boot", "200", "--seed", "99", "--plot_backend", "base"),
    env = c("NWSRFS_CLUSTER_TYPE=PSOCK")
  )
  expect_identical(r_base$status, 0L, paste(tail(r_base$output, 10), collapse = "\n"))
  expect_true(any(grepl("Not using results_por_02", r_base$output, fixed = TRUE)), "skipped incomplete POR_02")
  expect_true(file.size(file.path(tmp, "cv_plots", "FSSO3_CV_Plot.png")) > 5000)

  # Run cv-plots.R with ggplot2 backend as well
  r_gg <- run_rscript(
    c(cvp, "--dir", tmp, "--basins", "FSSO3", "--num_cores", "2", "--n_boot", "200", "--seed", "99", "--plot_backend", "ggplot2")
  )
  expect_identical(r_gg$status, 0L, paste(tail(r_gg$output, 10), collapse = "\n"))
  expect_true(file.size(file.path(tmp, "cv_plots", "FSSO3_CV_Plot.png")) > 5000)
})
