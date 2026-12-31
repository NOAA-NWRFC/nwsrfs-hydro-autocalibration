# Tests for R/wrappers.R: dds() and ep_dds() behavior, fast model_wrapper()
# parity, warmup and multi-CU fixes, --seed determinism, and --overwrite safety.

cat("\n=== test-optimizer.R ===\n")

# Helper to load a basin's inputs for direct wrapper tests
load_basin_data <- function(zone_dir, basin) {
  basin_dir <- file.path(REPO_ROOT, "runs", zone_dir, basin)
  default_pars <- read_csv_df(file.path(basin_dir, "pars_default.csv"))
  default_pars <- default_pars[order(default_pars$zone, default_pars$name), , drop = FALSE]
  rownames(default_pars) <- NULL
  limits <- read_csv_df(file.path(basin_dir, "pars_limits.csv"))
  zones <- sort(grep("-", as.character(unique(default_pars$zone)), fixed = TRUE, value = TRUE))
  n_zones <- length(zones)
  if (n_zones == 0L) zones <- paste0(basin, "-1")
  cu_zones <- sort(grep("-CU", zones, fixed = TRUE, value = TRUE))

  forcing_raw <- lapply(zones, function(z) read_csv_df(file.path(basin_dir, paste0("forcing_por_", z, ".csv"))))
  names(forcing_raw) <- zones

  f1_df <- forcing_raw[[1L]]
  inst_grid <- f1_df[, c("year", "month", "day", "hour"), drop = FALSE]
  f1_dk <- make_date_key(f1_df, c("year", "month", "day"))
  daily_grid <- f1_df[match(unique(f1_dk), f1_dk), c("year", "month", "day"), drop = FALSE]
  rownames(daily_grid) <- NULL

  obs_daily <- read_csv_df(file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
  if ("Source" %in% names(obs_daily)) obs_daily$Source <- NULL
  obs_daily <- merge_by_date(obs_daily, daily_grid, by = c("year", "month", "day"), all.y = TRUE)

  inst_file <- file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv"))
  obs_inst <- if (file.exists(inst_file)) {
    oi <- read_csv_df(inst_file)
    if ("Source" %in% names(oi)) oi$Source <- NULL
    merge_by_date(oi, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
  } else {
    NULL
  }

  upflow_files <- sort(list.files(basin_dir, pattern = "^upflow_.*\\.csv$", full.names = TRUE))
  upflow <- if (length(upflow_files) > 0L) {
    lids <- sub("\\.csv$", "", sub("^upflow_", "", basename(upflow_files)))
    res <- lapply(upflow_files, function(f) {
      uf <- read_csv_df(f)
      uf <- merge_by_date(uf, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
      uf$flow_cfs <- fill_na_locf(uf$flow_cfs, max_fill = 4L)
      uf
    })
    names(res) <- lids
    res
  } else {
    NULL
  }

  list(
    default_pars = default_pars,
    limits = limits,
    lower = stats::setNames(limits$lower, limits$name),
    upper = stats::setNames(limits$upper, limits$name),
    forcing_raw = forcing_raw,
    obs_daily = obs_daily,
    obs_inst = obs_inst,
    upflow = upflow,
    n_zones = n_zones,
    cu_zones = cu_zones
  )
}

test_that("dds() respects bounds, improves monotonically, and replays deterministically", {
  sphere_fn <- function(p) c(obj_fun = sum((p - c(1.5, -2.0, 0.7, 3.1, -0.4))^2))
  bounds <- data.frame(
    name = paste0("x", 1:5),
    min = rep(-5, 5),
    max = rep(5, 5),
    stringsAsFactors = FALSE
  )
  p0 <- stats::setNames(rep(4, 5), bounds$name)
  f0 <- sphere_fn(p0)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(101L)
  out1 <- dds(sphere_fn, bounds, f_best = f0, p_best = p0, c_iter = 0L, t_iter = 200L, p_iter = 100L, r = 0.2)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(101L)
  out2 <- dds(sphere_fn, bounds, f_best = f0, p_best = p0, c_iter = 0L, t_iter = 200L, p_iter = 100L, r = 0.2)

  expect_identical(length(out1$f_trace), 100L)
  expect_identical(dim(out1$p_trace), c(100L, 5L))
  expect_true(out1$f_best < f0, "DDS improved sphere objective")
  expect_true(all(diff(out1$f_trace) <= 0), "f_trace is non-increasing")
  expect_true(all(out1$p_trace >= -5 & out1$p_trace <= 5), "All candidates remain within bounds")
  expect_equal(unname(out1$f_best), unname(out2$f_best), tolerance = 0)
  expect_equal(unname(out1$p_best), unname(out2$p_best), tolerance = 0)
  expect_equal(out1$f_trace, out2$f_trace, tolerance = 0)
  expect_equal(out1$p_trace, out2$p_trace, tolerance = 0)
})

test_that("ep_dds() is deterministic and matches bit-for-bit across FORK and PSOCK", {
  d <- load_basin_data("1zone", "FSSO3")
  bounds <- data.frame(name = names(d$lower), min = d$lower, max = d$upper)
  ctx <- prepare_model_context(bounds$name, 6L, d$default_pars, d$obs_daily, d$obs_inst,
                               d$forcing_raw, d$upflow, "kge_NULL", d$n_zones, d$cu_zones,
                               obj_funs_env = obj_funs)
  run_edds <- function(cluster_type) {
    suppressMessages(ep_dds(
      ctx, bounds, t_iter = 12L, n_cores = 2L,
      seed = 777L, r_dir = R_DIR, cluster_type = cluster_type
    ))
  }

  # Test PSOCK explicitly on every platform (exercises Windows backend)
  out_psock1 <- run_edds("PSOCK")
  out_psock2 <- run_edds("PSOCK")

  expect_identical(nrow(out_psock1$f_trace), 13L)
  expect_true(out_psock1$f_best < out_psock1$f_trace$obj_fun[1L], "ep_dds improved objective")
  expect_equal(unname(out_psock1$f_best), unname(out_psock2$f_best), tolerance = 0)
  expect_equal(unname(out_psock1$p_best), unname(out_psock2$p_best), tolerance = 0)
  expect_equal(out_psock1$f_trace$obj_fun, out_psock2$f_trace$obj_fun, tolerance = 0)

  # On Unix, verify FORK produces bit-for-bit identical result to PSOCK
  if (.Platform$OS.type != "windows") {
    out_fork <- run_edds("FORK")
    expect_equal(unname(out_fork$f_best), unname(out_psock1$f_best), tolerance = 0)
    expect_equal(unname(out_fork$p_best), unname(out_psock1$p_best), tolerance = 0)
    expect_equal(out_fork$f_trace$obj_fun, out_psock1$f_trace$obj_fun, tolerance = 0)
  }
})

test_that("Instantaneous warmup slice drops rows 1:1460 (not every 4th row) (regression)", {
  d <- load_basin_data("2zone", "SAKW1")
  env <- load_obj_funs(R_DIR)
  ctx <- prepare_model_context(
    p_names = names(d$lower), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst,
    forcing_raw = d$forcing_raw, upflow = d$upflow, obj_fun = "lognse_kge",
    n_zones = d$n_zones, cu_zones = d$cu_zones, obj_funs_env = env
  )
  # Total aligned inst rows minus 1460 (365 * 4)
  n_total_inst <- nrow(d$forcing_raw[[1L]])
  expect_identical(nrow(ctx$results_inst_template), n_total_inst - 1460L)
  # First retained instantaneous timestamp must be strictly 1 year after start (1980-09-30 00:00 or 1980-10-01)
  expect_identical(ctx$inst_sim_idx[1L], 1461L)
  expect_identical(ctx$daily_sim_idx[1L], 366L)
})

test_that("Precomputed ctx matches direct model_wrapper() across FSSO3, SFLN2 (CU), and SAKW1 (LAG-K)", {
  env <- load_obj_funs(R_DIR)
  for (cfg in list(
    list(z = "1zone", b = "FSSO3", of = "kge_NULL"),
    list(z = "2zone", b = "SFLN2", of = "lognse_kge"),
    list(z = "2zone", b = "SAKW1", of = "lognse_kge")
  )) {
    d <- load_basin_data(cfg$z, cfg$b)
    p_mid <- (d$lower + d$upper) / 2
    ctx <- prepare_model_context(
      p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
      obs_daily = d$obs_daily, obs_inst = d$obs_inst,
      forcing_raw = d$forcing_raw, upflow = d$upflow, obj_fun = cfg$of,
      n_zones = d$n_zones, cu_zones = d$cu_zones, obj_funs_env = env
    )
    v_ctx <- model_wrapper(p_mid, ctx = ctx)
    v_direct <- model_wrapper(
      p_mid, p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
      obs_daily = d$obs_daily, obs_inst = d$obs_inst, forcing_raw = d$forcing_raw,
      upflow = d$upflow, obj_fun = cfg$of, n_zones = d$n_zones,
      cu_zones = d$cu_zones, obj_funs_env = env
    )
    expect_equal(unname(v_ctx), unname(v_direct), tolerance = 0, info = cfg$b)
    expect_true(is.finite(v_ctx), cfg$b)
  }
})

test_that("run-controller.R --seed is bit-for-bit reproducible across FORK and PSOCK and logs seed", {
  tmp <- tempfile("seed_test_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  rc <- file.path(REPO_ROOT, "run-controller.R")

  r1 <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "20", "--num_cores", "2", "--seed", "12345",
    "--overwrite"
  ))
  expect_identical(r1$status, 0L, paste(tail(r1$output, 10), collapse = "\n"))

  out1 <- file.path(tmp, "FSSO3", "results_por_01")
  p1 <- readLines(file.path(out1, "pars_optimal.csv"))
  f1 <- readLines(file.path(out1, "objfun_trace.csv"))
  s1 <- readLines(file.path(out1, "run_settings.txt"))
  expect_true(any(grepl("^Seed: 12345$", s1)), "Seed logged in run_settings.txt")
  expect_true(file.size(file.path(out1, "plots", "objfun_trace.pdf")) > 500)
  expect_true(file.size(file.path(out1, "plots", "trajectories_best.pdf")) > 500)

  # Second run forcing PSOCK (Windows backend) with same seed must match bit-for-bit
  r2 <- run_rscript(
    c(
      rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
      "--iterations", "20", "--num_cores", "2", "--seed", "12345",
      "--overwrite"
    ),
    env = c("NWSRFS_CLUSTER_TYPE=PSOCK")
  )
  expect_identical(r2$status, 0L, paste(tail(r2$output, 10), collapse = "\n"))

  p2 <- readLines(file.path(out1, "pars_optimal.csv"))
  f2 <- readLines(file.path(out1, "objfun_trace.csv"))
  expect_identical(p1, p2, "pars_optimal.csv identical across FORK and PSOCK with same --seed")
  expect_identical(f1, f2, "objfun_trace.csv identical across FORK and PSOCK with same --seed")
  expect_true(file.size(file.path(out1, "plots", "objfun_trace.pdf")) > 500)
  expect_true(file.size(file.path(out1, "plots", "trajectories_best.pdf")) > 500)
})

test_that("prepare_model_context() excludes warmup by sim index and rejects short active records", {
  d <- load_basin_data("1zone", "FSSO3")
  env <- load_obj_funs(R_DIR)
  p_mid <- (d$lower + d$upper) / 2

  # 1. Record <= 365 days must NOT silently retain warmup for active daily or inst objectives
  f_short <- lapply(d$forcing_raw, function(df) df[seq_len(365L * 4L), , drop = FALSE])
  od_short <- d$obs_daily[seq_len(365L), , drop = FALSE]
  oi_short <- d$obs_inst[seq_len(365L * 4L), , drop = FALSE]

  expect_error(
    prepare_model_context(
      p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
      obs_daily = od_short, obs_inst = oi_short, forcing_raw = f_short,
      upflow = d$upflow, obj_fun = "kge_NULL", n_zones = d$n_zones,
      cu_zones = d$cu_zones, obj_funs_env = env
    ),
    "post-warmup daily"
  )
  expect_error(
    prepare_model_context(
      p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
      obs_daily = od_short, obs_inst = oi_short, forcing_raw = f_short,
      upflow = d$upflow, obj_fun = "NULL_kge", n_zones = d$n_zones,
      cu_zones = d$cu_zones, obj_funs_env = env
    ),
    "post-warmup instantaneous"
  )

  # 2. Empty unused component stays valid when active component has post-warmup obs
  od_warmup_only <- d$obs_daily
  od_warmup_only$flow_cfs[-seq_len(365L)] <- NA_real_
  ctx_inst_only <- prepare_model_context(
    p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = od_warmup_only, obs_inst = d$obs_inst, forcing_raw = d$forcing_raw,
    upflow = d$upflow, obj_fun = "NULL_kge", n_zones = d$n_zones,
    cu_zones = d$cu_zones, obj_funs_env = env
  )
  expect_true(is.finite(model_wrapper(p_mid, ctx = ctx_inst_only)), "NULL_kge succeeds with empty post-warmup daily")

  # Unused inst <= 365 days stays valid for daily-only objective, rejected for combined objective
  ctx_daily_only <- prepare_model_context(
    p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = d$obs_daily, obs_inst = oi_short, forcing_raw = d$forcing_raw,
    upflow = d$upflow, obj_fun = "kge_NULL", n_zones = d$n_zones,
    cu_zones = d$cu_zones, obj_funs_env = env
  )
  expect_identical(nrow(ctx_daily_only$results_inst_template), 0L)
  expect_true(is.finite(model_wrapper(p_mid, ctx = ctx_daily_only)), "kge_NULL succeeds with short unused inst")

  expect_error(
    prepare_model_context(
      p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
      obs_daily = d$obs_daily, obs_inst = oi_short, forcing_raw = d$forcing_raw,
      upflow = d$upflow, obj_fun = "lognse_kge", n_zones = d$n_zones,
      cu_zones = d$cu_zones, obj_funs_env = env
    ),
    "post-warmup instantaneous"
  )

  # 3. Unpadded observations starting after day 365 are kept intact (filtered by .day_idx > 365)
  od_late <- d$obs_daily[400:600, , drop = FALSE]
  ctx_late <- prepare_model_context(
    p_names = names(p_mid), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = od_late, obs_inst = NULL, forcing_raw = d$forcing_raw,
    upflow = d$upflow, obj_fun = "kge_NULL", n_zones = d$n_zones,
    cu_zones = d$cu_zones, obj_funs_env = env
  )
  expect_identical(nrow(ctx_late$results_daily_template), nrow(od_late))
  expect_identical(ctx_late$daily_sim_idx[1L], 400L)
})

test_that("Multi-CU model_wrapper() subtracts summed net diversions once (no double-counted qnat)", {
  d <- load_basin_data("2zone", "SFLN2")
  env <- load_obj_funs(R_DIR)
  # Use 3-year slice (> 365-day warmup and consuse spin-up) for fast multi-CU verification
  n_keep_inst <- 365L * 3L * 4L
  f_base <- lapply(d$forcing_raw, function(df) df[seq_len(n_keep_inst), , drop = FALSE])
  f_2cu <- list(
    "SFLN2-1" = f_base[["SFLN2-1"]],
    "SFLN2-2" = f_base[["SFLN2-2"]],
    "SFLN2-CU1" = f_base[["SFLN2-CU"]],
    "SFLN2-CU2" = f_base[["SFLN2-CU"]]
  )

  # Populate all calibrated -99 sentinel parameters with valid midpoints from pars_limits.csv
  p_mid <- (d$lower + d$upper) / 2
  base_valid <- update_params(p_mid, names(p_mid), d$default_pars)
  base_valid <- update_cu_params(base_valid, "SFLN2-1", "SFLN2-CU")
  base_valid$p_name <- NULL

  # Split SFLN2-CU rows into two CU zones with half zone_area and half area_km2 each
  cu_rows <- base_valid[base_valid$zone == "SFLN2-CU", , drop = FALSE]
  cu1 <- cu_rows; cu1$zone <- "SFLN2-CU1"
  cu2 <- cu_rows; cu2$zone <- "SFLN2-CU2"
  for (nm in c("zone_area", "area_km2")) {
    cu1$value[cu1$name == nm] <- cu1$value[cu1$name == nm] * 0.5
    cu2$value[cu2$name == nm] <- cu2$value[cu2$name == nm] * 0.5
  }
  pars_2cu <- rbind(base_valid[base_valid$zone != "SFLN2-CU", , drop = FALSE], cu1, cu2)
  pars_2cu <- pars_2cu[order(pars_2cu$zone, pars_2cu$name), , drop = FALSE]
  rownames(pars_2cu) <- NULL

  # Case A: zero crop ET coefficients in both CU zones => qdiv = qrfout = 0 => flow == qnat (not 2*qnat)
  pars_zero <- pars_2cu
  pars_zero$value[pars_zero$type == "consuse" & grepl("^peadj_cu_", pars_zero$name)] <- 0
  p_empty <- numeric(0L)
  names(p_empty) <- character(0L)

  res_nocu <- model_wrapper(
    p = p_empty, p_names = character(0L), dt_hours = 6L, default_pars = pars_zero,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst, forcing_raw = f_2cu,
    upflow = NULL, obj_fun = "kge_NULL", n_zones = 4L, cu_zones = character(0L),
    return_flow = TRUE, obj_funs_env = env
  )
  res_2cu_zero <- model_wrapper(
    p = p_empty, p_names = character(0L), dt_hours = 6L, default_pars = pars_zero,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst, forcing_raw = f_2cu,
    upflow = NULL, obj_fun = "kge_NULL", n_zones = 4L, cu_zones = c("SFLN2-CU1", "SFLN2-CU2"),
    return_flow = TRUE, obj_funs_env = env
  )
  expect_equal(res_2cu_zero$sim_flow_cfs, res_nocu$sim_flow_cfs, tolerance = 1e-10,
               info = "Two zero-diversion CU zones must equal qnat, not 2*qnat")

  # Case B: active diversions in both CU zones => flow == qnat - sum(qdiv - qrfout)
  res_2cu_act <- model_wrapper(
    p = p_empty, p_names = character(0L), dt_hours = 6L, default_pars = pars_2cu,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst, forcing_raw = f_2cu,
    upflow = NULL, obj_fun = "kge_NULL", n_zones = 4L, cu_zones = c("SFLN2-CU1", "SFLN2-CU2"),
    return_flow = TRUE, obj_funs_env = env
  )
  # Directly verify against consuse() outputs on the same natural flow
  pars_mirrored <- update_cu_params(pars_2cu, "SFLN2-1", c("SFLN2-CU1", "SFLN2-CU2"))
  f_adj <- nwsrfsr::fa_nwrfc(6L, f_2cu, pars_mirrored)
  sim_raw <- nwsrfsr::sac_snow_uh(6L, f_adj, pars_mirrored)
  sim_ave <- inst_to_ave(f_adj, sim_raw)
  pet_raw <- f_adj[[1L]]$pet_mm
  sim_ave$pet <- fill_na_locf(c(pet_raw[-1L], NA_real_))
  dk <- make_date_key(sim_ave, c("year", "month", "day"))
  uk <- sort(unique(dk))
  gid <- match(dk, uk)
  first_d <- match(uk, dk)
  cu_in <- data.frame(
    year = sim_ave$year[first_d], month = sim_ave$month[first_d], day = sim_ave$day[first_d],
    flow = as.numeric(rowsum(sim_ave$sim_flow_cfs, gid, reorder = TRUE)) / tabulate(gid),
    pet = as.numeric(rowsum(sim_ave$pet, gid, reorder = TRUE)),
    stringsAsFactors = FALSE
  )
  cu_raw <- nwsrfsr::consuse(cu_in, pars_mirrored)
  expected_qadj <- cu_in$flow - ((cu_raw[["SFLN2-CU1"]]$qdiv - cu_raw[["SFLN2-CU1"]]$qrfout) +
                                 (cu_raw[["SFLN2-CU2"]]$qdiv - cu_raw[["SFLN2-CU2"]]$qrfout))
  expect_true(any(abs(cu_in$flow - expected_qadj) > 1e-3), "CU zones actually diverted flow")
  expect_equal(res_2cu_act$sim_flow_cfs, expected_qadj[-seq_len(365L)], tolerance = 1e-10)
})

test_that("run-controller.R --overwrite preserves existing results when input validation fails", {
  tmp <- tempfile("overwrite_safe_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  basin_dir <- file.path(tmp, "FSSO3")
  existing_dir <- file.path(basin_dir, "results_por_01")
  dir.create(existing_dir, recursive = TRUE)
  sentinel_file <- file.path(existing_dir, "pars_optimal.csv")
  writeLines("sentinel_keep", sentinel_file)

  # Remove a required input so run-controller.R fails during Input Setup
  unlink(file.path(basin_dir, "pars_limits.csv"))

  rc <- file.path(REPO_ROOT, "run-controller.R")
  r_ov <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "10", "--num_cores", "1", "--overwrite"
  ))
  expect_true(r_ov$status != 0L, "Failed run exits non-zero when pars_limits.csv is missing")
  expect_true(file.exists(sentinel_file), "Existing pars_optimal.csv is preserved after failed --overwrite")
  expect_identical(readLines(sentinel_file), "sentinel_keep")

  # Without --overwrite, a failed run must also not create an empty results_por_02 directory
  r_new <- run_rscript(c(
    rc, "--dir", tmp, "--basin", "FSSO3", "--objfun", "kge_NULL",
    "--iterations", "10", "--num_cores", "1"
  ))
  expect_true(r_new$status != 0L, "Failed non-overwrite run exits non-zero")
  expect_false(dir.exists(file.path(basin_dir, "results_por_02")),
               "No empty results_por_02 directory created on input failure")
})

test_that("Objective scores must be finite numeric scalars", {
  for (bad in list(NULL, numeric(), c(1, 2), TRUE, "1", matrix(1), NA_real_, NaN, Inf, -Inf)) {
    expect_error(validate_objective_score(bad), "single finite numeric")
  }
  expect_identical(validate_objective_score(c(score = -1.5)), -1.5)
})

test_that("Publication rolls back a failed rename and never replaces an ordinary run", {
  tmp <- tempfile("publish_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  target <- file.path(tmp, "results_por_01")
  dir.create(target)
  marker <- file.path(target, "original")
  writeLines("keep", marker)
  stage <- file.path(tmp, ".tmp_missing")
  # A missing stage forces the second rename to fail after the backup succeeds.
  expect_error(suppressWarnings(publish_results(stage, target, TRUE)), "Cannot publish")
  expect_identical(readLines(marker), "keep")
  expect_identical(list.files(tmp, all.files = TRUE, no.. = TRUE), basename(target))
  dir.create(stage)
  expect_error(publish_results(stage, target, FALSE), "already exists")
  expect_identical(readLines(marker), "keep")
})

test_that("Non-finite CV objective preserves SFLN2 fold 4 before worker startup", {
  tmp <- tempfile("cv_overwrite_")
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  old <- file.path(basin, "results_cv_4_01")
  dir.create(old)
  marker <- file.path(old, "run_settings.txt")
  writeLines("keep", marker)
  res <- run_rscript(c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp,
                       "--basin", "SFLN2", "--cvfold", "4", "--objfun", "kge_npbias2000q",
                       "--overwrite", "--iterations", "2", "--num_cores", "1"))
  expect_true(res$status != 0L)
  expect_true(any(grepl("single finite numeric", res$output)), paste(res$output, collapse = "\n"))
  expect_identical(readLines(marker), "keep")
  expect_identical(list.dirs(basin, FALSE, FALSE), basename(old))
})

test_that("Failed staged runs leave no partial results and successful overwrite replaces only _01", {
  tmp <- tempfile("stage_")
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  cmd <- c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp, "--basin", "FSSO3",
           "--objfun", "kge_NULL", "--iterations", "2", "--num_cores", "1", "--seed", "42")
  targets <- file.path(basin, c("results_por_01", "results_por_02"))
  for (d in targets) {
    dir.create(d)
    writeLines("keep", file.path(d, "original"))
  }
  limits <- file.path(basin, "pars_limits.csv")
  valid <- readLines(limits, warn = FALSE)
  bad <- read_csv_df(limits)
  bad$upper[1] <- bad$lower[1] - 1
  write_csv_df(bad, limits)
  for (args in list(cmd, c(cmd, "--overwrite"))) {
    res <- run_rscript(args)
    expect_true(res$status != 0L && any(grepl("max < min", res$output)), paste(res$output, collapse = "\n"))
    expect_identical(list.dirs(basin, FALSE, FALSE), basename(targets))
    expect_true(all(file.exists(file.path(targets, "original"))))
  }
  writeLines(valid, limits)
  res <- run_rscript(c(cmd, "--overwrite"))
  expect_identical(res$status, 0L, paste(res$output, collapse = "\n"))
  expect_identical(list.dirs(basin, FALSE, FALSE), basename(targets))
  expect_false(file.exists(file.path(targets[1], "original")))
  expect_true(file.size(file.path(targets[1], "run_settings.txt")) > 0)
  expect_identical(readLines(file.path(targets[2], "original")), "keep")
})

test_that("An empty plot after optimization blocks publication in both modes", {
  tmp <- tempfile("incomplete_output_")
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  target <- file.path(basin, "results_por_01")
  dir.create(target)
  marker <- file.path(target, "run_settings.txt")
  writeLines("keep", marker)

  # Simulate a graphics device producing an empty file in an isolated script copy.
  stopifnot(file.copy(file.path(REPO_ROOT, "run-controller.R"), tmp),
            file.copy(R_DIR, tmp, recursive = TRUE))
  cat("\nplot_objfun_trace <- function(x, path) file.create(path)\n",
      file = file.path(tmp, "R", "plots.R"), append = TRUE)
  cmd <- c(file.path(tmp, "run-controller.R"), "--dir", tmp, "--basin", "FSSO3",
           "--objfun", "kge_NULL", "--iterations", "2", "--num_cores", "1", "--seed", "42")
  for (args in list(cmd, c(cmd, "--overwrite"))) {
    res <- run_rscript(args)
    expect_true(res$status != 0L && any(grepl("Missing or empty.*objfun_trace.pdf", res$output)),
                paste(res$output, collapse = "\n"))
    expect_identical(readLines(marker), "keep")
    expect_identical(list.dirs(basin, FALSE, FALSE), basename(target))
  }
})

test_that("DDS retains the incumbent through nonfinite model scores and accepts a later improvement", {
  d <- load_basin_data("1zone", "FSSO3")
  p <- (d$lower + d$upper) / 2
  ctx <- prepare_model_context(names(p), 6L, d$default_pars, d$obs_daily, d$obs_inst,
                               d$forcing_raw, d$upflow, "kge_NULL", d$n_zones, d$cu_zones)
  ctx$obj_fun_fn <- local({
    scores <- list(NA, NA_real_, NaN, Inf, -Inf, -2)
    i <- 0L
    function(daily, inst) {
      i <<- i + 1L
      scores[[i]]
    }
  })
  bounds <- data.frame(name = names(p), min = d$lower, max = d$upper)
  set.seed(123L)
  out <- dds(model_wrapper, bounds, c(obj_fun = -1), p, t_iter = 6L, p_iter = 6L, ctx = ctx)
  expect_identical(out$f_trace, c(rep(-1, 5), -2))
  expect_equal(out$p_trace[1:5, ], matrix(p, 5, length(p), byrow = TRUE), tolerance = 0)
  expect_identical(out$f_best, c(obj_fun = -2))
  expect_true(any(out$p_best != p))
  ctx$obj_fun_fn <- function(daily, inst) c(1, 2)
  expect_error(model_wrapper(p, ctx = ctx), "single numeric")
})

test_that("DDS initial draws use the seeded stream and honor both attempt limits", {
  bounds <- data.frame(name = "x", min = 0, max = 1)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(12L)
  expected <- stats::runif(10L)
  for (success in c(1L, 2L, 10L)) {
    draws <- numeric()
    objective <- function(p) {
      draws <<- c(draws, unname(p))
      if (length(draws) < success) NA else -2
    }
    set.seed(12L)
    result <- initialize_dds_best(objective, bounds, 20L, "TEST", 12L)
    expect_identical(draws, expected[seq_len(success)])
    expect_identical(result$retries, success - 1L)
    expect_equal(sum(result$rejections), success - 1L)
    expect_identical(result$score, -2)
  }
  for (budget in c(2L, 20L)) {
    attempts <- 0L
    objective <- function(p) {
      attempts <<- attempts + 1L
      -Inf
    }
    limit <- min(budget, 10L)
    expect_error(initialize_dds_best(objective, bounds, budget, "TEST", 12L),
                 paste0("Basin TEST, seed 12.*", limit, " attempts.*objective returned -Inf = ", limit))
    expect_identical(attempts, limit)
  }
  attempts <- 0L
  broken <- function(p) {
    attempts <<- attempts + 1L
    stop("objective read failed")
  }
  expect_error(initialize_dds_best(broken, bounds, 20L, "TEST", 12L), "objective read failed")
  expect_identical(attempts, 1L)
})

test_that("DDS consumes rejected steps without replacing them or changing the incumbent", {
  bounds <- data.frame(name = "x", min = 0, max = 1)
  incumbent <- c(x = 0.5)
  proposals <- numeric()
  values <- list(NA, NaN, Inf, -Inf, -2)
  objective <- function(p) {
    proposals <<- c(proposals, unname(p))
    values[[length(proposals)]]
  }
  set.seed(112L)
  rejected <- dds(objective, bounds, c(obj_fun = -1), incumbent, t_iter = 5L, p_iter = 5L)
  expect_identical(rejected$f_trace, c(rep(-1, 4L), -2))
  expect_identical(rejected$p_trace[1:4, 1L], rep(0.5, 4L))
  expect_equal(rejected$rejections, stats::setNames(rep(1L, 4L),
               paste("objective returned", c("NA", "NaN", "Inf", "-Inf"))))
  recorded <- proposals
  proposals <- numeric()
  no_improvement <- function(p) {
    proposals <<- c(proposals, unname(p))
    0
  }
  set.seed(112L)
  unchanged <- dds(no_improvement, bounds, c(obj_fun = -1), incumbent, t_iter = 5L, p_iter = 5L)
  expect_identical(proposals, recorded)
  expect_identical(unchanged$rejections, integer())
  expect_error(dds(function(p) stop("broken worker objective"), bounds, -1, incumbent,
                   t_iter = 5L, p_iter = 5L), "broken worker objective")
})

test_that("Candidate boundary rejects a verified model constraint and propagates setup and objective failures", {
  tmp <- tempfile("dds_candidate_constraint_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  model <- with_model_test_stage(basin, function(stage) {
    initialize_model_run(basin, stage, test_model_mapping(basin))
  })
  ctx <- prepare_candidate_context(model, basin, "kge_NULL", obj_funs)
  p <- candidate_at_fraction(ctx$mapping, 0.5)
  invalid <- p
  invalid["talr_FSSO3-1"] <- 0
  reason <- "rsnwelev(): parameter 'talr' (lapse rate) must be strictly positive (> 0)."
  trial <- dds_trial(evaluate_candidate, invalid, ctx = ctx)
  expect_identical(trial$rejection, reason)
  expect_true(is.null(trial$score))
  expect_error(dds_trial(evaluate_candidate, p[-1L], ctx = ctx), "candidate value")
  bad <- ctx
  bad$baseline["area_elev"] <- list(NULL)
  expect_error(dds_trial(evaluate_candidate, p, ctx = bad), "requires area-elevation data")
  # Even the same message from user objective code is a fatal objective error.
  ctx$objective <- function(daily, inst) stop(reason)
  expect_error(dds_trial(evaluate_candidate, p, ctx = ctx), "talr.*strictly positive")
})

test_that("EDDS aggregates losing chains and preserves seeded traces across worker backends", {
  tmp <- tempfile("edds_rejections_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  series <- read_basin_series(basin, character())
  defaults <- read_csv_df(file.path(basin, "pars_default.csv"))
  daily <- read_csv_df(file.path(basin, "flow_daily_SNAI1.csv"))
  limits <- read_csv_df(file.path(basin, "pars_limits.csv"))
  bounds <- data.frame(name = limits$name, min = limits$lower, max = limits$upper)
  ctx <- prepare_model_context(bounds$name, 6L, defaults, daily, NULL, series$forcing,
                               series$upflow, "kge_NULL", n_zones = 0L, cu_zones = character())
  ctx$basin <- "SNAI1"

  # Each worker loads its own controlled objective through the normal bootstrap.
  # Both chains reject four trials. One loses the check-in even though its
  # rejected evaluations still count toward the total.
  worker_dir <- file.path(tmp, "R")
  dir.create(worker_dir)
  stopifnot(all(file.copy(file.path(R_DIR, c("cli.R", "metrics.R", "wrappers.R")), worker_dir)))
  writeLines(c(
    "kge_NULL_obj <- local({",
    "  calls <- 0L",
    "  function(daily, inst) {",
    "    calls <<- calls + 1L",
    "    if (calls <= 4L) return(c(NA_real_, NaN, Inf, -Inf)[calls])",
    "    mean(daily$sim_flow_cfs) / 10000 - 2",
    "  }",
    "})"
  ), file.path(worker_dir, "obj_fun.R"))
  run_edds <- function(backend) {
    calls <- 0L
    ctx$obj_fun_fn <- function(daily, inst) {
      calls <<- calls + 1L
      if (calls == 1L) NA_real_ else -1
    }
    out <- suppressMessages(ep_dds(ctx, bounds, t_iter = 12L, n_cores = 2L,
                                    seed = 777L, r_dir = worker_dir, cluster_type = backend))
    expect_identical(calls, 2L)
    out
  }
  psock <- run_edds("PSOCK")
  expect_identical(nrow(psock$f_trace), 12L)  # One rejected draw has no incumbent to log.
  expect_identical(psock$f_trace$obj_fun[1:5], rep(-1, 5L))
  expect_identical(psock$rejections, stats::setNames(c(3L, 2L, 2L, 2L),
                   paste("objective returned", c("NA", "NaN", "Inf", "-Inf"))))
  expect_identical(names(psock$rejections_by_chain), c("master", "worker_1", "worker_2"))
  expect_equal(vapply(psock$rejections_by_chain, sum, integer(1L)), c(1L, 4L, 4L))
  expect_identical(run_edds("PSOCK"), psock)
  if (.Platform$OS.type != "windows") expect_identical(run_edds("FORK"), psock)

  # Even when the budget is too short to find an incumbent, EDDS reports the
  # basin and seed and never prints a fabricated iteration or score.
  ctx$obj_fun_fn <- function(daily, inst) -Inf
  logs <- character()
  withCallingHandlers(
    expect_error(ep_dds(ctx, bounds, t_iter = 2L, n_cores = 1L, seed = 12L,
                        r_dir = worker_dir, cluster_type = "PSOCK"),
                 "SNAI1, seed 12.*2 attempts.*objective returned -Inf = 2"),
    message = function(m) {
      logs <<- c(logs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("Fbest:", logs, fixed = TRUE)))
})

test_that("instantaneous-only CV runs publish with zero, one, or two usable daily pairs", {
  tmp <- tempfile("instant_only_")
  on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  daily_file <- file.path(basin, "flow_daily_FSSO3.csv")
  daily <- read_csv_df(daily_file)
  observed <- daily$flow_cfs
  # Fold 2 holds out 1989-10 through 1999-09. Retain daily observations in
  # warmup and validation to check that neither counts toward diagnostics.
  eligible <- head(which(daily$year == 1985L & is.finite(observed)), 3L)
  expect_identical(length(eligible), 3L)
  daily$flow_cfs[!(daily$year %in% c(1979L, 1995L))] <- NA_real_
  daily$flow_cfs[eligible[3L]] <- Inf
  required <- c("objfun_code.R", "pars_optimal.csv", "objfun_trace.csv", "pars_trace.csv",
                "run_summary.txt", "run_settings.txt", "plots/objfun_trace.pdf",
                "plots/trajectories_best.pdf")
  cmd <- c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp, "--basin", "FSSO3",
           "--cvfold", "2", "--objfun", "NULL_kge", "--iterations", "2", "--num_cores", "1", "--seed", "42")
  for (n in 0:2) {
    idx <- eligible[seq_len(n)]
    daily$flow_cfs[idx] <- observed[idx]
    write_csv_df(daily, daily_file)
    res <- run_rscript(cmd)
    expect_identical(res$status, 0L, paste(tail(res$output, 15L), collapse = "\n"))
    out <- file.path(basin, sprintf("results_cv_2_%02d", n + 1L))
    expect_true(all(file.size(file.path(out, required)) > 0))
    summary <- readLines(file.path(out, "run_summary.txt"))
    score <- as.numeric(sub("^Objective Function Score: *", "", grep("^Objective Function Score:", summary, value = TRUE)))
    expect_true(length(score) == 1L && is.finite(score))
    progress <- grep("^iter:", res$output, value = TRUE)
    expect_true(length(progress) > 0L && all(grepl("Fbest:", progress, fixed = TRUE)))
    if (n < 2L) {
      expect_true(any(grepl(paste("Daily statistics unavailable:", n, "paired"), summary, fixed = TRUE)))
      expect_false(any(grepl("Pbias:|R2:|NSE:|KGE:", progress)))
    } else {
      expect_true(any(grepl("^KGE +", summary)))
      expect_true(all(grepl("Pbias:.*R2:.*NSE:.*KGE:", progress)))
    }
  }
})
