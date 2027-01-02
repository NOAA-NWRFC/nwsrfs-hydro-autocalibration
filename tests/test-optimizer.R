# Tests for DDS, EDDS, and high-level candidate evaluation
# parity, warmup and multi-CU fixes, --seed determinism, and --overwrite safety.

cat("\n=== test-optimizer.R ===\n")

# Prepare the same high-level context the controller uses, with a disposable
# stage so tests also exercise the in-memory model after its initial CSV is gone.
test_optimizer_context <- function(basin, obj_fun = "kge_NULL") {
  model <- with_model_test_stage(basin, function(stage) {
    initialize_model_run(basin, stage, test_model_mapping(basin))
  })
  prepare_candidate_context(model, basin, obj_fun, obj_funs)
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
  tmp <- tempfile("edds_reproducibility_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  ctx <- test_optimizer_context(copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp))
  bounds <- setNames(ctx$mapping$limits[c("name", "lower", "upper")], c("name", "min", "max"))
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

test_that("Six-hour calibration drops the first 1460 consecutive samples", {
  tmp <- tempfile("optimizer_warmup_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SAKW1", tmp)
  ctx <- test_optimizer_context(basin, "lognse_kge")
  expect_identical(nrow(ctx$instantaneous$template), length(ctx$baseline$sim) - 1460L)
  expect_identical(ctx$instantaneous$rows[1L], 1461L)
  expect_identical(ctx$daily$rows[1L], 366L)
})

test_that("Candidate scores agree with fresh model runs across local, CU and routed basins", {
  tmp <- tempfile("optimizer_fresh_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basins <- c(FSSO3 = "1zone", SFLN2 = "2zone", SAKW1 = "2zone")
  for (name in names(basins)) {
    basin <- copy_basin_inputs(REPO_ROOT, basins[[name]], name, tmp)
    ctx <- test_optimizer_context(basin, "lognse_kge")
    p <- candidate_at_fraction(ctx$mapping, 0.5)
    run <- fresh_candidate_run(basin, ctx$mapping, p, FALSE, "all")
    daily <- ctx$daily$template
    daily$sim_flow_cfs <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)$sim_cfs[ctx$daily$rows]
    inst <- ctx$instantaneous$template
    inst$sim_flow_cfs <- run$sim[ctx$instantaneous$rows]
    score <- ctx$objective(daily, inst)
    expect_true(is.finite(score), name)
    expect_equal(unname(evaluate_candidate(p, ctx)), unname(score), tolerance = 1e-10, info = name)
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

  # A fresh package run from the published winner must reproduce the reported
  # objective on the same observations and post-warmup rows.
  basin <- dirname(out1)
  settings <- read_run_settings(file.path(out1, "run_settings.txt"))
  mapping <- test_model_mapping(basin)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(12345L)
  first <- stats::runif(nrow(mapping$limits), mapping$limits$lower, mapping$limits$upper)
  trace <- read_csv_df(file.path(out1, "pars_trace.csv"))
  expect_identical(names(trace), mapping$limits$name)
  expect_equal(unname(unlist(trace[1L, ])), first, tolerance = 1e-12)
  replay <- reopen_model_run(basin, basename(out1), settings)
  daily <- nwsrfsr::sim_to_daily(replay$run, obs = FALSE, spinup_years = 0L)
  obs <- replay$run$daily_flow
  idx <- daily$date >= as.Date("1980-09-30")
  pairs <- data.frame(sim_flow_cfs = daily$sim_cfs[idx],
                      flow_cfs = obs$flow_cfs[match(make_date_key(daily[idx, ]), make_date_key(obs))])
  expect_equal(tail(read_csv_df(file.path(out1, "objfun_trace.csv"))$obj_fun, 1L),
               obj_funs$kge_NULL_obj(pairs, NULL), tolerance = 1e-10)
  expect_true(any(grepl("Rejected candidate attempts:", readLines(file.path(out1, "run_summary.txt")),
                        fixed = TRUE)))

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

test_that("Controller saves forcing selections and timing for both three- and six-hour runs", {
  tmp <- tempfile("controller_options_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dsbt <- copy_basin_inputs(REPO_ROOT, "1zone", "DSBT2", tmp)
  fsso <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  run <- function(basin, options = character()) {
    result <- run_rscript(c(file.path(REPO_ROOT, "run-controller.R"), "--dir", tmp,
                           "--basin", basename(basin), "--objfun", "kge_NULL",
                           "--seed", "42", "--iterations", "2", "--num_cores", "1", options))
    expect_identical(result$status, 0L, paste(result$output, collapse = "\n"))
    tail(sort(list.dirs(basin, recursive = FALSE)), 1L)
  }
  default <- run(fsso)
  explicit <- run(fsso, c("--forcing_adj", "all"))
  for (name in c("pars_optimal.csv", "pars_trace.csv", "objfun_trace.csv")) {
    expect_identical(readLines(file.path(default, name)), readLines(file.path(explicit, name)))
  }
  limits_file <- file.path(fsso, "pars_limits.csv")
  limits <- read_csv_df(limits_file)
  write_csv_df(limits[!grepl("^(map|mat)_", limits$name), ], limits_file)
  pet <- run(fsso, c("--forcing_adj=PET", "--shift_sf"))
  settings <- read_run_settings(file.path(pet, "run_settings.txt"))
  expect_identical(settings$forcing_adj, "pet")
  expect_identical(settings$forcing_adj_effective, "pet")
  expect_identical(settings$dt_hours, 6L)
  expect_true(settings$shift_sf && settings$area_elev_logic)
  trace <- read_csv_df(file.path(pet, "pars_trace.csv"))
  expect_true("pet_scale_FSSO3" %in% names(trace))
  expect_false(any(grepl("^(map|mat)_", names(trace))))

  none <- run(dsbt, c("--forcing_adj", "none"))
  shifted <- run(dsbt, c("--forcing_adj", "none", "--shift_sf"))
  saved <- lapply(c(none, shifted), function(path) read_run_settings(file.path(path, "run_settings.txt")))
  expect_identical(vapply(saved, function(x) x$dt_hours, integer(1L)), c(3L, 3L))
  expect_identical(vapply(saved, function(x) x$shift_sf, logical(1L)), c(FALSE, TRUE))
  expect_true(all(vapply(saved, function(x) identical(x$forcing_adj_effective, character()), logical(1L))))
  expect_false(identical(readLines(file.path(none, "objfun_trace.csv")),
                         readLines(file.path(shifted, "objfun_trace.csv"))))
})

test_that("Candidate setup rejects short active records and aligns sparse unused observations", {
  tmp <- tempfile("optimizer_coverage_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp)
  model <- with_model_test_stage(basin, function(stage) {
    initialize_model_run(basin, stage, test_model_mapping(basin))
  })
  p <- candidate_at_fraction(model$mapping, 0.5)

  # Truncate a separate basin copy to exactly 365 days to exercise actual model
  # dates and both active-component coverage errors without simulating a candidate.
  short_parent <- file.path(tmp, "short")
  dir.create(short_parent)
  short_basin <- copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", short_parent)
  forcing <- file.path(short_basin, "forcing_por_FSSO3-1.csv")
  write_csv_df(head(read_csv_df(forcing), 1460L), forcing)
  short <- with_model_test_stage(short_basin, function(stage) {
    initialize_model_run(short_basin, stage, test_model_mapping(short_basin))
  })
  expect_error(prepare_candidate_context(short, short_basin, "kge_NULL", obj_funs),
               "post-warmup daily")
  expect_error(prepare_candidate_context(short, short_basin, "NULL_kge", obj_funs),
               "post-warmup instantaneous")

  warmup_daily <- model
  warmup_daily$run$daily_flow <- head(model$run$daily_flow, 365L)
  inst_only <- prepare_candidate_context(warmup_daily, basin, "NULL_kge", obj_funs)
  expect_true(is.finite(evaluate_candidate(p, inst_only)))
  expect_false(any(is.finite(inst_only$daily$template$flow_cfs)))

  warmup_inst <- model
  cutoff <- make_date_key(model$grid, names(model$grid))[1461L]
  obs <- model$run$inst_flow
  warmup_inst$run$inst_flow <- obs[make_date_key(obs, names(model$grid)) < cutoff, ]
  daily_only <- prepare_candidate_context(warmup_inst, basin, "kge_NULL", obj_funs)
  expect_false(any(is.finite(daily_only$instantaneous$template$flow_cfs)))
  expect_true(is.finite(evaluate_candidate(p, daily_only)))
  expect_error(prepare_candidate_context(warmup_inst, basin, "lognse_kge", obj_funs),
               "post-warmup instantaneous")

  late <- model
  late$run$daily_flow <- model$run$daily_flow[400:600, ]
  late_ctx <- prepare_candidate_context(late, basin, "kge_NULL", obj_funs)
  aligned <- late_ctx$daily$template
  expect_identical(make_date_key(aligned)[is.finite(aligned$flow_cfs)],
                   make_date_key(late$run$daily_flow))
})

test_that("High-level scoring applies each CU zone once and rejects unrecognized zone names", {
  tmp <- tempfile("optimizer_multi_cu_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "2zone", "SFLN2", tmp)
  mapping <- test_model_mapping(basin)
  base <- parameter_table(mapping)
  cu <- base[base$zone == "SFLN2-CU", ]
  base <- base[base$zone != "SFLN2-CU", ]
  old_forcing <- file.path(basin, "forcing_por_SFLN2-CU.csv")
  forcing <- read_csv_df(old_forcing)
  unlink(old_forcing)
  cu_limits <- mapping$limits[mapping$limits$zone != "SFLN2-CU", ]
  zones <- c("SFLN2-1-CU", "SFLN2-2-CU")

  # Run with both diversions disabled, each active independently, and both
  # active. Superposition on unclipped rows checks that neither zone is counted twice.
  evaluate_cu <- function(enabled, zones) {
    parts <- lapply(seq_along(zones), function(i) {
      zone <- zones[i]
      write_csv_df(forcing, file.path(basin, paste0("forcing_por_", zone, ".csv")))
      rows <- cu
      rows$zone <- zone
      area <- rows$name %in% c("zone_area", "area_km2")
      rows$value[area] <- rows$value[area] / 2
      if (!enabled[i]) rows$value[grepl("^peadj_cu_", rows$name)] <- 0
      rows
    })
    map <- build_parameter_map(rbind(base, do.call(rbind, parts)), cu_limits)
    model <- with_model_test_stage(basin, function(stage) initialize_model_run(basin, stage, map))
    ctx <- prepare_candidate_context(model, basin, "kge_NULL", obj_funs)
    p <- candidate_at_fraction(ctx$mapping, 0.5)
    expect_true(is.finite(evaluate_candidate(p, ctx)))
    evaluate_candidate(p, ctx, return_flow = TRUE)$sim_flow_cfs
  }
  zero <- evaluate_cu(c(FALSE, FALSE), zones)
  one <- evaluate_cu(c(TRUE, FALSE), zones)
  two <- evaluate_cu(c(FALSE, TRUE), zones)
  both <- evaluate_cu(c(TRUE, TRUE), zones)
  used <- one > 0 & two > 0 & both > 0
  expect_true(any(abs(one[used] - zero[used]) > 1e-3))
  expect_true(any(abs(two[used] - zero[used]) > 1e-3))
  expect_equal(both[used], (one + two - zero)[used], tolerance = 1e-6)
  unlink(file.path(basin, paste0("forcing_por_", zones, ".csv")))
  expect_error(evaluate_cu(c(TRUE, TRUE), c("SFLN2-CU1", "SFLN2-CU2")),
               "CONSUSE is disabled.*SFLN2-CU1.*SFLN2-CU2")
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
    expect_true(res$status != 0L && any(grepl("finite bounds with lower <= upper", res$output)), paste(res$output, collapse = "\n"))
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
  tmp <- tempfile("dds_nonfinite_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  ctx <- test_optimizer_context(copy_basin_inputs(REPO_ROOT, "1zone", "FSSO3", tmp))
  p <- candidate_at_fraction(ctx$mapping, 0.5)
  ctx$objective <- local({
    scores <- list(NA, NA_real_, NaN, Inf, -Inf, -2)
    i <- 0L
    function(daily, inst) {
      i <<- i + 1L
      scores[[i]]
    }
  })
  bounds <- setNames(ctx$mapping$limits[c("name", "lower", "upper")], c("name", "min", "max"))
  set.seed(123L)
  out <- dds(evaluate_candidate, bounds, c(obj_fun = -1), p, t_iter = 6L, p_iter = 6L, ctx = ctx)
  expect_identical(out$f_trace, c(rep(-1, 5), -2))
  expect_equal(out$p_trace[1:5, ], matrix(p, 5, length(p), byrow = TRUE), tolerance = 0)
  expect_identical(out$f_best, c(obj_fun = -2))
  expect_true(any(out$p_best != p))
  ctx$objective <- function(daily, inst) c(1, 2)
  expect_error(evaluate_candidate(p, ctx), "single numeric")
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
  neg_sac <- p
  neg_sac["uztwm_FSSO3-1"] <- -1
  sac_reason <- "SAC-SMA and SNOW-17 parameters (excluding elev, alat, and side) must be >= 0."
  sac_trial <- dds_trial(evaluate_candidate, neg_sac, ctx = ctx)
  expect_identical(sac_trial$rejection, sac_reason)
  expect_true(is.null(sac_trial$score))
  for (msg in c(
    "SAC-SMA parameters (excluding side) must be >= 0.",
    "uh(): 'zone_area' must contain values > 0.",
    "consuse(): 'peadj_m' must contain 12 finite values >= 0 for zone SFLN2-CU.",
    "consuse(): 'peadj_m' must contain 12 finite values >= 0."
  )) {
    cond <- tryCatch(reject_model_candidate(simpleError(msg)), dds_candidate_rejection = identity)
    expect_true(inherits(cond, "dds_candidate_rejection"), msg)
    expect_identical(conditionMessage(cond), msg)
  }
  expect_error(reject_model_candidate(simpleError("unexpected failure")), "unexpected failure")
  expect_error(dds_trial(evaluate_candidate, p[-1L], ctx = ctx), "candidate value")
  bad <- ctx
  bad$plan <- NULL
  expect_error(dds_trial(evaluate_candidate, p, ctx = bad), "nwsrfs_plan")
  bad_plan <- ctx
  bad_plan$plan$cand_target_idx <- integer(0L)
  expect_error(dds_trial(evaluate_candidate, p, ctx = bad_plan), "must match length")
  # Even the same message from user objective code is a fatal objective error.
  ctx$objective <- function(daily, inst) stop(reason)
  expect_error(dds_trial(evaluate_candidate, p, ctx = ctx), "talr.*strictly positive")
})

test_that("Precomputed daily aggregator matches sim_to_daily across all modes and catches mismatches", {
  # Direct 24-hour aggregation
  grid_24 <- data.frame(year = 2000L, month = 1L, day = 1:4, hour = 0L)
  sim_24 <- c(10, 20, 30, 40)
  ref_24 <- data.frame(sim_cfs = sim_24)
  agg_24 <- prepare_daily_aggregator(
    list(sim = sim_24, localflow_logic = TRUE, .return_inst = TRUE),
    grid_24, 24L, 1:4, 2:4, ref_24
  )
  expect_identical(agg_24$mode, "direct")
  expect_identical(aggregate_daily_sim(c(1, 2, 3, 4), agg_24), c(2, 3, 4))

  # Subdaily trapezoid (6-hour instantaneous with midnight)
  grid_6 <- data.frame(
    year = 2000L,
    month = 1L,
    day = c(rep(1L, 4L), rep(2L, 4L), 3L),
    hour = c(0L, 6L, 12L, 18L, 0L, 6L, 12L, 18L, 0L)
  )
  sim_6 <- c(10, 20, 30, 40, 50, 60, 70, 80, 90)
  ref_6 <- nwsrfsr::sim_to_daily(sim_6, obs = FALSE, ts = grid_6, spinup_years = 0L)
  agg_trap <- prepare_daily_aggregator(
    list(sim = sim_6, localflow_logic = TRUE, .return_inst = TRUE),
    grid_6, 6L, c(1L, 5L), 1:2, ref_6
  )
  expect_identical(agg_trap$mode, "trapezoid")
  expect_identical(aggregate_daily_sim(sim_6, agg_trap), ref_6$sim_cfs)

  # Period-average subdaily (unweighted mean of k samples)
  ref_mean <- data.frame(sim_cfs = c(mean(sim_6[1:4]), mean(sim_6[5:8])))
  agg_mean <- prepare_daily_aggregator(
    list(sim = sim_6, localflow_logic = TRUE, .return_inst = FALSE),
    grid_6, 6L, c(1L, 5L), 1:2, ref_mean
  )
  expect_identical(agg_mean$mode, "mean")
  expect_identical(aggregate_daily_sim(sim_6, agg_mean), ref_mean$sim_cfs)

  # Empty calibration row selection
  agg_empty <- prepare_daily_aggregator(
    list(sim = sim_6, localflow_logic = TRUE, .return_inst = TRUE),
    grid_6, 6L, c(1L, 5L), integer(0L), ref_6
  )
  expect_identical(agg_empty$mode, "empty")
  expect_identical(aggregate_daily_sim(sim_6, agg_empty), numeric(0L))

  # Reference mismatch must fail immediately at context setup
  bad_ref <- ref_6
  bad_ref$sim_cfs[1L] <- bad_ref$sim_cfs[1L] + 1
  expect_error(
    prepare_daily_aggregator(
      list(sim = sim_6, localflow_logic = TRUE, .return_inst = TRUE),
      grid_6, 6L, c(1L, 5L), 1:2, bad_ref
    ),
    "does not match"
  )
})

test_that("EDDS aggregates losing chains and preserves seeded traces across worker backends", {
  tmp <- tempfile("edds_rejections_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  ctx <- test_optimizer_context(basin)
  bounds <- setNames(ctx$mapping$limits[c("name", "lower", "upper")], c("name", "min", "max"))

  # Each worker loads its own controlled objective through the normal bootstrap.
  # Both chains reject four trials. One loses the check-in even though its
  # rejected evaluations still count toward the total.
  worker_dir <- file.path(tmp, "R")
  dir.create(worker_dir)
  stopifnot(all(file.copy(file.path(R_DIR, c("cli.R", "metrics.R", "parameters.R", "optimizer.R")), worker_dir)))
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
    ctx$objective <- function(daily, inst) {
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
  ctx$objective <- function(daily, inst) -Inf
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

  # When an initial draw is rejected, progress still logs across 100-iteration boundaries.
  # With t_iter = 1050 and 1 initial retry, chunks advance i: 1 -> 1001 -> 1050.
  fast_dir <- file.path(tmp, "R_fast")
  dir.create(fast_dir)
  stopifnot(all(file.copy(file.path(R_DIR, c("cli.R", "metrics.R", "parameters.R", "optimizer.R", "obj_fun.R")),
                          fast_dir)))
  cat("\nevaluate_candidate <- function(candidate, ctx, return_flow = FALSE) c(obj_fun = -1)\n",
      file = file.path(fast_dir, "optimizer.R"), append = TRUE)
  fast_ctx <- list(
    basin = "MOCK",
    objective_name = "kge_NULL",
    daily = list(template = data.frame(flow_cfs = numeric(0L))),
    objective = local({
      calls <- 0L
      function(daily, inst) {
        calls <<- calls + 1L
        if (calls == 1L) NA_real_ else -1
      }
    })
  )
  # Use a master evaluator that fails once on the initial draw and succeeds thereafter.
  orig_eval <- evaluate_candidate
  on.exit(assign("evaluate_candidate", orig_eval, envir = globalenv()), add = TRUE)
  assign("evaluate_candidate", local({
    calls <- 0L
    function(candidate, ctx, return_flow = FALSE) {
      calls <<- calls + 1L
      if (calls == 1L) c(obj_fun = NA_real_) else c(obj_fun = -1)
    }
  }), envir = globalenv())
  progress_logs <- character()
  withCallingHandlers(
    ep_dds(fast_ctx, data.frame(name = "x", min = 0, max = 1), t_iter = 1050L, n_cores = 1L,
           seed = 77L, r_dir = fast_dir, cluster_type = "PSOCK"),
    message = function(m) {
      progress_logs <<- c(progress_logs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  iter_lines <- grep("^iter:", progress_logs, value = TRUE)
  logged_iters <- as.integer(sub("^iter:[[:space:]]*([0-9]+).*$", "\\1", iter_lines))
  expect_identical(logged_iters, c(1L, 1001L, 1050L))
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
