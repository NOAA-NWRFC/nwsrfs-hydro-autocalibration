# Tests for R/wrappers.R, clean-room dds() vs legacy dds_legacy(), ep_dds() vs
# ep_dds_legacy(), fast model_wrapper() parity, warmup fix, and --seed determinism.

cat("\n=== test-optimizer.R ===\n")

source(file.path(REPO_ROOT, "tests", "legacy_dds.R"))

# Helper to load a basin's inputs for direct wrapper tests
load_basin_data <- function(zone_dir, basin) {
  basin_dir <- file.path(REPO_ROOT, "runs", zone_dir, basin)
  default_pars <- data.table::fread(file.path(basin_dir, "pars_default.csv"))[order(zone, name)]
  limits <- data.table::fread(file.path(basin_dir, "pars_limits.csv"))
  zones <- sort(grep("-", as.character(unique(default_pars$zone)), fixed = TRUE, value = TRUE))
  n_zones <- length(zones)
  if (n_zones == 0L) zones <- paste0(basin, "-1")
  cu_zones <- sort(grep("-CU", zones, fixed = TRUE, value = TRUE))

  forcing_raw <- lapply(zones, function(z) data.table::fread(file.path(basin_dir, paste0("forcing_por_", z, ".csv"))))
  names(forcing_raw) <- zones

  f1_dt <- data.table::as.data.table(forcing_raw[[1L]])
  inst_grid <- f1_dt[, .(year, month, day, hour)]
  daily_grid <- unique(f1_dt[, .(year, month, day)])

  obs_daily <- data.table::fread(file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
  if ("Source" %in% names(obs_daily)) obs_daily[, Source := NULL]
  obs_daily <- data.table::merge.data.table(obs_daily, daily_grid, by = c("year", "month", "day"), all.y = TRUE)
  data.table::setorder(obs_daily, year, month, day)

  inst_file <- file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv"))
  obs_inst <- if (file.exists(inst_file)) {
    oi <- data.table::fread(inst_file)
    if ("Source" %in% names(oi)) oi[, Source := NULL]
    oi <- data.table::merge.data.table(oi, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
    data.table::setorder(oi, year, month, day, hour)
    oi
  } else {
    NULL
  }

  upflow_files <- sort(list.files(basin_dir, pattern = "^upflow_.*\\.csv$", full.names = TRUE))
  upflow <- if (length(upflow_files) > 0L) {
    lids <- sub("\\.csv$", "", sub("^upflow_", "", basename(upflow_files)))
    res <- lapply(upflow_files, function(f) {
      uf <- data.table::fread(f)
      uf <- data.table::merge.data.table(uf, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
      data.table::setorder(uf, year, month, day, hour)
      uf[, flow_cfs := fill_na_locf(flow_cfs, max_fill = 4L)]
      as.data.frame(uf, stringsAsFactors = FALSE)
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

test_that("Clean-room dds() matches preserved dds_legacy() bit-for-bit on identical seed", {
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
  out_new <- dds(sphere_fn, bounds, f_best = f0, p_best = p0, c_iter = 0L, t_iter = 200L, p_iter = 100L, r = 0.2)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(101L)
  p_tr0 <- data.frame(matrix(p0, nrow = 1L)); names(p_tr0) <- names(p0)
  f_tr0 <- data.frame(obj_fun = unname(f0))
  out_old <- dds_legacy(sphere_fn, bounds, f_best = f0, p_best = p0, f_trace = f_tr0, p_trace = p_tr0,
                        c_iter = 0L, t_iter = 200L, p_iter = 100L, r = 0.2)

  expect_equal(unname(out_new$f_best), unname(out_old$f_best), tolerance = 0)
  expect_equal(unname(out_new$p_best), unname(out_old$p_best), tolerance = 0)
  expect_equal(unname(out_new$f_trace), unname(out_old$f_trace$obj_fun[-1L]), tolerance = 0)
  expect_equal(unname(out_new$p_trace), unname(as.matrix(out_old$p_trace[-1L, ])), tolerance = 0)
})

test_that("New ep_dds() matches preserved ep_dds_legacy() under both FORK and PSOCK", {
  sphere_fn <- function(p) c(obj_fun = sum((p - c(1.5, -2.0, 0.7, 3.1, -0.4))^2))
  bounds <- data.frame(
    name = paste0("x", 1:5),
    min = rep(-5, 5),
    max = rep(5, 5),
    stringsAsFactors = FALSE
  )

  # Test PSOCK explicitly on every platform (exercises Windows backend)
  out_new <- suppressMessages(ep_dds(
    sphere_fn, bounds, t_iter = 40L, n_cores = 2L, r = 0.2,
    seed = 777L, r_dir = R_DIR, cluster_type = "PSOCK"
  ))
  out_old <- suppressMessages(ep_dds_legacy(
    sphere_fn, bounds, t_iter = 40L, n_cores = 2L, r = 0.2,
    seed = 777L, r_dir = R_DIR, cluster_type = "PSOCK"
  ))

  expect_equal(unname(out_new$f_best), unname(out_old$f_best), tolerance = 1e-12)
  expect_equal(unname(out_new$p_best), unname(out_old$p_best), tolerance = 1e-12)
  expect_equal(out_new$f_trace$obj_fun, out_old$f_trace$obj_fun, tolerance = 1e-12)
  expect_equal(as.matrix(out_new$p_trace), as.matrix(out_old$p_trace), tolerance = 1e-12)
  expect_identical(nrow(out_new$f_trace), 41L)

  # On Unix, verify FORK produces bit-for-bit identical result to PSOCK
  if (.Platform$OS.type != "windows") {
    out_fork <- suppressMessages(ep_dds(
      sphere_fn, bounds, t_iter = 40L, n_cores = 2L, r = 0.2,
      seed = 777L, r_dir = R_DIR, cluster_type = "FORK"
    ))
    expect_equal(unname(out_fork$f_best), unname(out_new$f_best), tolerance = 0)
    expect_equal(unname(out_fork$p_best), unname(out_new$p_best), tolerance = 0)
  }
})

test_that("New ep_dds() + ctx matches ep_dds_legacy() on real FSSO3 NWSRFS model calls", {
  d <- load_basin_data("1zone", "FSSO3")
  env <- load_obj_funs(R_DIR)
  bounds <- data.frame(
    name = names(d$lower),
    min = unname(d$lower),
    max = unname(d$upper),
    stringsAsFactors = FALSE
  )
  ctx <- prepare_model_context(
    p_names = names(d$lower), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst,
    forcing_raw = d$forcing_raw, upflow = d$upflow, obj_fun = "kge_NULL",
    n_zones = d$n_zones, cu_zones = d$cu_zones, obj_funs_env = env
  )

  out_new <- suppressMessages(ep_dds(
    fn = model_wrapper, p_bounds = bounds, t_iter = 10L, n_cores = 2L, r = 0.2,
    seed = 321L, r_dir = R_DIR, cluster_type = "PSOCK", ctx = ctx
  ))
  out_old <- suppressMessages(ep_dds_legacy(
    fn = model_wrapper, p_bounds = bounds, t_iter = 10L, n_cores = 2L, r = 0.2,
    seed = 321L, r_dir = R_DIR, cluster_type = "PSOCK",
    p_names = names(d$lower), dt_hours = 6L, default_pars = d$default_pars,
    obs_daily = d$obs_daily, obs_inst = d$obs_inst, forcing_raw = d$forcing_raw,
    upflow = d$upflow, obj_fun = "kge_NULL", n_zones = d$n_zones, cu_zones = d$cu_zones
  ))

  expect_equal(unname(out_new$f_best), unname(out_old$f_best), tolerance = 1e-12)
  expect_equal(unname(out_new$p_best), unname(out_old$p_best), tolerance = 1e-12)
  expect_equal(out_new$f_trace$obj_fun, out_old$f_trace$obj_fun, tolerance = 1e-12)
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
    "--overwrite", "--plot_backend", "base"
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
      "--overwrite", "--plot_backend", "ggplot2"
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
