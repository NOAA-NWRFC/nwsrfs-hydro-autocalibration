#!/usr/bin/env Rscript

# Measure the pinned calibration workflow on the eight full example records.
# Run from the repository root with the restored environment. Results go to
# stdout, while basin copies, midpoint files and controller outputs are temporary.

repo <- normalizePath(getwd(), winslash = "/")
r_dir <- file.path(repo, "R")
stopifnot(file.exists(file.path(repo, "renv.lock")), dir.exists(r_dir))
for (module in c("cli", "inputs", "parameters", "run_settings", "model_run", "metrics", "optimizer")) {
  source(file.path(r_dir, paste0(module, ".R")))
}
source(file.path(repo, "tests", "test-helpers.R"))  # Portable scratch copies and Rscript invocation.
obj_funs <- load_obj_funs(r_dir)

basins <- c(DSBT2 = "1zone", FSSO3 = "1zone", NRKW1 = "2zone", SAKW1 = "2zone",
            SFLN2 = "2zone", WCHW1 = "2zone", WGCM8 = "2zone", SNAI1 = "routing_reach")
objective <- "kge_NULL"
forcing <- "all"
shift_sf <- FALSE
repeats <- 3L
evaluations <- 12L
budget <- 12L
seed <- 229L
worker_counts <- c(1L, 2L)
backend <- if (.Platform$OS.type == "windows") "PSOCK" else "FORK"

clock <- function() proc.time()[["elapsed"]]

# Give the package a basin-relative staging directory and delete it on exit.
with_stage <- function(basin, action) {
  stage <- tempfile(".tmp_benchmark_", tmpdir = basin)
  stopifnot(dir.create(stage))
  on.exit(unlink(stage, recursive = TRUE, expand = FALSE), add = TRUE)
  action(stage)
}

initialize <- function(basin) {
  with_stage(basin, function(stage) {
    mapping <- build_parameter_map(read_csv_df(file.path(basin, "pars_default.csv")),
                                   read_csv_df(file.path(basin, "pars_limits.csv")))
    initialize_model_run(basin, stage, mapping, shift_sf, forcing)
  })
}

daily_output <- function(run) {
  nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
}

# Compare A, B, A against fresh full simulations at the same parameter values.
# CSV serialization can round the last decimal digits. Compare flows and
# scores at 1e-10 and keep timestamps, masks and repeated A results exact.
verify_candidates <- function(basin, model, ctx, candidates, updates, update_vals) {
  snapshot <- serialize(model$run, NULL)
  plan_snapshot <- serialize(ctx$plan, NULL)
  first <- NULL
  for (i in c(1L, 2L, 1L)) {
    updated <- nwsrfsr::update_pars(model$run, updates[[i]])
    eval_sim <- nwsrfsr::nwsrfs_eval(ctx$plan, update_vals[[i]])
    expect_identical(eval_sim, updated$sim)
    fresh <- with_stage(basin, function(stage) {
      write_csv_df(parameter_table(ctx$mapping, candidates[[i]]), file.path(stage, "pars_optimal.csv"))
      run_basin_model(basin, basename(stage), shift_sf, forcing)
    })
    updated_daily <- daily_output(updated)
    fresh_daily <- daily_output(fresh$run)
    fresh$mapping <- ctx$mapping
    fresh_ctx <- suppressWarnings(prepare_candidate_context(fresh, basin, objective, obj_funs))
    daily_pairs <- fresh_ctx$daily$template
    daily_pairs$sim_flow_cfs <- fresh_daily$sim_cfs[fresh_ctx$daily$rows]
    expected_score <- fresh_ctx$objective(daily_pairs, NULL)  # The benchmark objective is daily.
    score <- evaluate_candidate(candidates[[i]], ctx)[["obj_fun"]]
    expect_identical(fresh$grid, model$grid)
    expect_identical(updated_daily$date, fresh_daily$date)
    expect_identical(ctx$masks, fresh_ctx$masks)
    expect_identical(is.na(updated$sim), is.na(fresh$run$sim))
    expect_identical(is.na(updated_daily$sim_cfs), is.na(fresh_daily$sim_cfs))
    expect_equal(updated$sim, fresh$run$sim, tolerance = 1e-10)
    expect_equal(updated_daily$sim_cfs, fresh_daily$sim_cfs, tolerance = 1e-10)
    expect_true(is.finite(score))
    expect_equal(score, expected_score, tolerance = 1e-10)
    sample <- list(inst = updated$sim, daily = updated_daily, score = score)
    if (i == 1L) {
      if (is.null(first)) first <- sample else expect_identical(sample, first)
    } else {
      expect_false(identical(sample$inst, first$inst))
    }
  }
  expect_identical(serialize(model$run, NULL), snapshot)
  expect_identical(serialize(ctx$plan, NULL), plan_snapshot)
}

# Time alternating candidates on one baseline. Eval_ms measures the prepared
# nwsrfs_eval() hot path used by calibration; Update_ms and Update_daily_ms
# measure update_pars() and sim_to_daily() for comparison; Scored_ms measures
# the full evaluate_candidate() call (mapping, nwsrfs_eval, precomputed daily
# aggregation, template fill, and objective evaluation).
measure_updates <- function(model, ctx, candidates, updates, update_vals) {
  timings <- matrix(NA_real_, nrow = evaluations, ncol = 4L,
                    dimnames = list(NULL, c("eval_ms", "update_ms", "update_daily_ms", "scored_ms")))
  for (i in seq_len(evaluations)) {
    j <- 1L + (i - 1L) %% 2L
    t0 <- clock()
    eval_sim <- nwsrfsr::nwsrfs_eval(ctx$plan, update_vals[[j]])
    t1 <- clock()
    updated <- nwsrfsr::update_pars(model$run, updates[[j]])
    t2 <- clock()
    daily_output(updated)
    t3 <- clock()
    score <- evaluate_candidate(candidates[[j]], ctx)
    t4 <- clock()
    stopifnot(length(eval_sim) == nrow(model$grid), is.finite(score))
    timings[i, ] <- 1000 * c(t1 - t0, t2 - t1, t3 - t1, t4 - t3)
  }
  apply(timings, 2L, stats::median)
}

# Measure the entire controller process, including its startup, worker
# startup/teardown and publishing files. Read the reported search counts
# outside the timed interval. Each worker spends its own share of trials.
measure_controller <- function(basin, workers, run_index) {
  args <- c(file.path(repo, "run-controller.R"), "--dir", dirname(basin),
            "--basin", basename(basin), "--objfun", objective,
            "--iterations", budget, "--num_cores", workers, "--seed", seed,
            "--forcing_adj", forcing, if (shift_sf) "--shift_sf")
  start <- clock()
  result <- run_rscript(args, env = c(NWSRFS_CLUSTER_TYPE = backend))
  elapsed <- clock() - start
  if (result$status != 0L) stop(paste(tail(result$output, 20L), collapse = "\n"), call. = FALSE)
  run_dir <- file.path(basin, sprintf("results_por_%02d", run_index))
  trace <- read_csv_df(file.path(run_dir, "objfun_trace.csv"))
  summary <- readLines(file.path(run_dir, "run_summary.txt"))
  progress <- grep("^iter:", result$output, value = TRUE)
  retries <- as.integer(sub("^iter:[[:space:]]*([0-9]+).*$", "\\1", progress[1L]))
  rejected <- as.integer(sub("^Rejected candidate attempts:[[:space:]]*", "",
                            grep("^Rejected candidate attempts:", summary, value = TRUE)))
  # The first progress index is the number of rejected initial draws. There
  # is one accepted initial trial, then each worker runs the remaining budget.
  initial <- retries + 1L
  attempts <- initial + workers * (budget - retries)
  stopifnot(length(rejected) == 1L, rejected <= attempts, nrow(trace) == budget - retries + 1L)
  c(seconds = elapsed, initial = initial, attempts = attempts, rejected = rejected,
    score = tail(trace$obj_fun, 1L))
}

benchmark <- function() {
  description <- utils::packageDescription("nwsrfsr")
  stopifnot(description$Version == "1.1.2")
  root <- tempfile("autocal-benchmark-")
  stopifnot(dir.create(root))
  on.exit(unlink(root, recursive = TRUE, expand = FALSE), add = TRUE)

  cat("R:", R.version.string, "\nPlatform:", R.version$platform, "\n")
  cat("OS:", Sys.info()[["sysname"]], Sys.info()[["release"]],
      "logical CPUs:", parallel::detectCores(), "\n")
  source_ref <- if (!is.null(description$RemoteSha)) {
    description$RemoteSha
  } else if (!is.null(description$RemoteUrl)) {
    description$RemoteUrl
  } else if (!is.null(description$RemotePkgRef)) {
    description$RemotePkgRef
  } else {
    "local"
  }
  cat("nwsrfsr:", description$Version, "source:", source_ref, "\n")
  cat("POR:", objective, "forcing_adj:", forcing, "shift_sf:", shift_sf,
      "return_inst: TRUE; baseline: midpoint; candidates: 40%,60%\n")
  cat("Initialization and controller repeats:", repeats, "candidate repeats per measurement:",
      evaluations, "DDS --iterations:", budget, "seed:", seed, "workers:",
      paste(worker_counts, collapse = ","), "backend:", backend, "\n")
  cat("Basin\tSteps\tHours\tInit_ms\tEval_ms\tUpdate_ms\tUpdate_daily_ms\tScored_ms\t",
      "Workers\tController_s\tInitial\tAttempts\tRejected\n", sep = "")

  for (name in names(basins)) {
    basin <- copy_basin_inputs(repo, basins[[name]], name, root)
    model <- suppressWarnings(initialize(basin))
    ctx <- suppressWarnings(prepare_candidate_context(model, basin, objective, obj_funs))
    limits <- ctx$mapping$limits
    candidates <- lapply(c(0.4, 0.6), function(fraction) {
      setNames(limits$lower + fraction * (limits$upper - limits$lower), limits$name)
    })
    updates <- lapply(candidates, function(candidate) parameter_updates(ctx$mapping, candidate))
    update_vals <- lapply(candidates, function(candidate) parameter_update_values(ctx$mapping, candidate))
    verify_candidates(basin, model, ctx, candidates, updates, update_vals)
    message(name, ": A/B/A and fresh-run score checks passed")

    # Time the mapping, midpoint write, read and model setup together. Score
    # context preparation stays outside initialization and per-candidate times.
    init <- replicate(repeats, {
      start <- clock()
      suppressWarnings(initialize(basin))
      1000 * (clock() - start)
    })
    per_call <- measure_updates(model, ctx, candidates, updates, update_vals)

    # Alternate the order to reduce drift while evaluating the two worker
    # counts on the same machine with matching inputs, seed and DDS budget.
    runs <- setNames(vector("list", length(worker_counts)), worker_counts)
    run_index <- 0L
    for (i in seq_len(repeats)) {
      for (workers in if (i %% 2L) worker_counts else rev(worker_counts)) {
        run_index <- run_index + 1L
        key <- as.character(workers)
        runs[[key]] <- rbind(runs[[key]], measure_controller(basin, workers, run_index))
      }
    }
    for (key in names(runs)) {
      measurements <- runs[[key]]
      for (field in c("initial", "attempts", "rejected", "score")) {
        stopifnot(length(unique(measurements[, field])) == 1L)
      }
      cat(sprintf("%s\t%d\t%d\t%.0f\t%.1f\t%.1f\t%.1f\t%.1f\t%s\t%.3f\t%d\t%d\t%d\n",
                  name, nrow(model$grid), model$dt_hours, stats::median(init),
                  per_call[["eval_ms"]], per_call[["update_ms"]],
                  per_call[["update_daily_ms"]], per_call[["scored_ms"]],
                  key, stats::median(measurements[, "seconds"]), measurements[1L, "initial"],
                  measurements[1L, "attempts"], measurements[1L, "rejected"]))
    }
  }
}

benchmark()
