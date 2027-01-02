# Model wrappers and Evolving Dynamically Dimensioned Search (EDDS) optimizer.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Dependencies: base R, nwsrfsr, and sibling modules in R/
# (cli.R, cluster.R, metrics.R, obj_fun.R).

# Daily diagnostics use finite pairs from the already masked, post-warmup simulation.
daily_diagnostic_pairs <- function(daily) {
  keep <- is.finite(daily$sim_flow_cfs) & is.finite(daily$flow_cfs)
  daily[keep, c("sim_flow_cfs", "flow_cfs"), drop = FALSE]
}

validate_objective_score <- function(score, require_finite = TRUE) {
  # A custom objective may return bare NA (logical) for an invalid candidate.
  if (!require_finite && is.logical(score) && length(score) == 1L && is.na(score)) {
    storage.mode(score) <- "double"
  }
  if (!is.numeric(score) || length(score) != 1L || !is.null(dim(score)) ||
      (require_finite && !is.finite(score))) {
    stop("Objective function must return a single ", if (require_finite) "finite ", "numeric value.", call. = FALSE)
  }
  unname(score)
}

# Cache the calibration rows and aligned observation columns before DDS starts.
# Keep empty observation slots on the model timeline for the daily diagnostics.
candidate_flow_template <- function(grid, mask, observations) {
  rows <- which(mask$calibration)
  template <- grid[rows, , drop = FALSE]
  template$sim_flow_cfs <- rep(NA_real_, length(rows))
  template$flow_cfs <- rep(NA_real_, length(rows))
  if (!is.null(observations)) {
    columns <- setdiff(names(observations), c(names(grid), "sim_flow_cfs"))
    for (column in columns) template[[column]] <- observations[[column]][mask$obs_index[rows]]
    # Preflight counts finite values, so give the objective the same usable pairs.
    template$flow_cfs[!mask$observed[rows]] <- NA_real_
  }
  rownames(template) <- NULL
  list(rows = rows, template = template)
}

# Precompute the complete-day aggregation indices matching nwsrfsr::sim_to_daily()
# for the calibration daily rows only, and verify once against baseline$sim.
prepare_daily_aggregator <- function(baseline, grid, dt_hours, start_index, rows, reference_daily) {
  starts <- start_index[rows]
  n_rows <- length(starts)
  if (n_rows == 0L) {
    agg <- list(mode = "empty", n = 0L, k = 0L, idx = integer(0L))
  } else if (dt_hours == 24L) {
    agg <- list(mode = "direct", n = n_rows, k = 1L, idx = as.integer(starts))
  } else {
    k <- as.integer(24L %/% dt_hours)
    is_inst_local <- !identical(baseline$.return_inst, FALSE)
    is_inst_outlet <- if (!isTRUE(baseline$localflow_logic)) TRUE else is_inst_local
    if (isTRUE(is_inst_outlet) && any(grid$hour == 0L)) {
      agg <- list(
        mode = "trapezoid",
        n = n_rows,
        k = k,
        idx = outer(as.integer(starts), seq.int(0L, k), "+")
      )
    } else {
      agg <- list(
        mode = "mean",
        n = n_rows,
        k = k,
        idx = outer(as.integer(starts), seq.int(0L, k - 1L), "+")
      )
    }
  }
  expected <- as.double(reference_daily$sim_cfs[rows])
  actual <- aggregate_daily_sim(baseline$sim, agg)
  if (!identical(is.na(actual), is.na(expected)) ||
      (length(actual) > 0L && !isTRUE(all.equal(actual, expected, tolerance = 1e-12)))) {
    stop("Precomputed daily aggregation does not match nwsrfsr::sim_to_daily().", call. = FALSE)
  }
  agg
}

aggregate_daily_sim <- function(sim, agg) {
  if (agg$mode == "empty") return(numeric(0L))
  if (agg$mode == "direct") return(as.double(sim[agg$idx]))
  if (agg$mode == "trapezoid") {
    k <- agg$k
    samples <- matrix(as.double(sim[agg$idx]), nrow = agg$n, ncol = k + 1L)
    return((0.5 * samples[, 1L] +
              rowSums(samples[, 2L:k, drop = FALSE], na.rm = FALSE) +
              0.5 * samples[, k + 1L]) / k)
  }
  samples <- matrix(as.double(sim[agg$idx]), nrow = agg$n, ncol = agg$k)
  rowMeans(samples, na.rm = FALSE)
}

# Prepare a scoring context from the controller's initialized model. Observation
# cleanup, model plan preparation, daily aggregation indexing, and fold discovery
# happen once here. Workers can reuse the context without accessing basin files
# or changing the baseline between candidates.
prepare_candidate_context <- function(model, basin_dir, obj_fun, obj_funs_env, fold = NULL) {
  basin <- basename(basin_dir)
  objective <- obj_funs_env[[paste0(obj_fun, "_obj")]]
  if (!is.function(objective)) stop("Unknown objective function: ", obj_fun, call. = FALSE)

  baseline <- model$run
  mapping <- model$mapping
  update_names <- mapping$midpoint$p_name[mapping$update_rows]
  missing <- setdiff(update_names, baseline$pars$p_name)
  if (length(missing)) {
    stop("Basin ", basin, ": candidate parameters missing from the baseline: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  plan <- nwsrfsr::nwsrfs_prepare(baseline, par_names = update_names)
  daily <- nwsrfsr::sim_to_daily(baseline, obs = FALSE, spinup_years = 0L)
  obs_daily <- clean_observed_outlet(baseline$daily_flow, basin,
                                    file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
  obs_inst <- clean_observed_outlet(baseline$inst_flow, basin,
                                   file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv")))
  fold_keys <- if (is.null(fold)) NULL else read_cv_fold(basin_dir, fold, model$grid)
  masks <- derive_scoring_masks(model$grid, model$dt_hours, daily$date, baseline,
                                obs_daily, obs_inst, fold_keys, obj_fun)
  day_cols <- c("year", "month", "day")
  daily_ctx <- candidate_flow_template(daily[day_cols], masks$daily, obs_daily)
  daily_ctx$aggregator <- prepare_daily_aggregator(
    baseline, model$grid, model$dt_hours, masks$daily$start_index, daily_ctx$rows, daily
  )
  list(baseline = baseline, plan = plan, mapping = mapping, objective = objective,
       objective_name = obj_fun, masks = masks, basin = basin,
       daily = daily_ctx,
       instantaneous = if (is.null(obs_inst)) NULL else
         candidate_flow_template(model$grid, masks$instantaneous, obs_inst))
}

# Candidate rejections and accounting

# nwsrfsr reports parameter-domain errors as plain errors. Match the
# verified messages exactly so a missing input or a failed package invariant
# still stops calibration. This is used only around an initialized model evaluation.
reject_model_candidate <- function(error) {
  reason <- conditionMessage(error)
  known_constraints <- c(
    "SAC-SMA and SNOW-17 parameters (excluding elev, alat, and side) must be >= 0.",
    "SAC-SMA parameters (excluding side) must be >= 0.",
    "uh(): 'zone_area' must contain values > 0.",
    "Gamma UH 'unit_shape' must be a finite value > 0.",
    "Gamma UH 'unit_toc * unit_toc_adj' must be a finite value > 0.",
    "Gamma UH 'unit_scale' must be a finite value > 0.",
    "lagk(): table min/max limits for lag, k, and q must be >= 0.",
    "lagk(): lagk_lagmax must be >= lagk_lagmin.",
    "lagk(): lagk_kmax must be >= lagk_kmin.",
    "lagk(): lagk_qmax must be strictly greater than lagk_qmin.",
    "lagk(): initial states (init_co, init_if, init_of, init_stor) must be >= 0.",
    "chanloss(): 'cl_type' must be 1 or 2.",
    "chanloss(): period start/end months must be integers from 1 to 12.",
    "consuse(): area_km2, irr_eff, rf_accum_rate, rf_decay_rate, and peadj must be > 0.",
    "consuse(): min_flow must be >= 0.",
    "consuse(): irr_eff, rf_accum_rate, and rf_decay_rate must be <= 1.",
    "rsnwelev(): parameter 'talr' (lapse rate) must be strictly positive (> 0).",
    "fa_nwrfc(): parameter 'alat' (latitude) must be within [-90, 90].",
    "fa_nwrfc(): parameter 'zone_area' must be > 0.",
    "fa_nwrfc(): 'peadj_01'..'peadj_12' values must be >= 0."
  )
  types <- c("map", "mat", "pet", "ptps")
  forcing_constraints <- c(
    sprintf("fa_nwrfc(): '%s_scale' must be > 0.", types),
    sprintf("fa_nwrfc(): '%s_p_redist' must be in [0, 1].", types),
    sprintf("fa_nwrfc(): '%s_std' must be > 0.", types),
    sprintf("fa_nwrfc(): '%s_shift' must be within [-30, 30].", types),
    sprintf("fa_nwrfc(): '%s_lower_*' must be <= '%s_upper_*' for all 12 months.", types, types)
  )
  known_pattern <- grepl(
    "^consuse\\(\\): 'peadj_m' must contain 12 finite values >= 0( for zone [^[:space:]].*)?\\.$",
    reason
  )
  if (!reason %in% c(known_constraints, forcing_constraints) && !known_pattern) stop(error)
  stop(errorCondition(reason, class = "dds_candidate_rejection"))
}

# Keep the original score payload for generic DDS objectives. The first value
# determines acceptance, as in the original DDS loop.
dds_trial <- function(fn, candidate, ...) {
  score <- tryCatch(fn(candidate, ...), dds_candidate_rejection = identity)
  if (inherits(score, "dds_candidate_rejection")) {
    return(list(rejection = conditionMessage(score)))
  }
  if (!length(score)) validate_objective_score(score, require_finite = FALSE)
  value <- validate_objective_score(score[1L], require_finite = FALSE)
  if (!is.finite(value)) return(list(rejection = paste("objective returned", format(value))))
  list(score = score, rejection = NULL)
}

add_dds_rejections <- function(counts, added) {
  for (reason in names(added)) {
    previous <- if (reason %in% names(counts)) counts[[reason]] else 0L
    counts[reason] <- previous + added[[reason]]
  }
  counts
}

# Draw from the master stream until a real incumbent exists. Each retry uses
# one scheduled search step, preserving the original initial draw and search
# length when there are no rejections.
initialize_dds_best <- function(fn, p_bounds, t_iter, basin, seed, ...) {
  rejections <- integer()
  for (attempt in seq_len(min(10L, t_iter))) {
    p <- stats::setNames(stats::runif(nrow(p_bounds), p_bounds$min, p_bounds$max), p_bounds$name)
    trial <- dds_trial(fn, p, ...)
    if (is.null(trial$rejection)) {
      return(list(p = p, score = trial$score, retries = attempt - 1L, rejections = rejections))
    }
    rejections <- add_dds_rejections(rejections, stats::setNames(1L, trial$rejection))
  }
  stop("Basin ", basin, ", seed ", seed, ": no valid initial DDS candidate after ", attempt,
       " attempts. Rejections: ", paste(names(rejections), rejections, sep = " = ", collapse = "; "),
       call. = FALSE)
}

# Score a single DDS candidate against the prepared model plan. The package
# applies the retained timing and forcing options and returns the final outlet.
# return_flow provides the calibration daily table used by progress and winner checks.
evaluate_candidate <- function(candidate, ctx, return_flow = FALSE) {
  values <- parameter_update_values(ctx$mapping, candidate)
  sim <- tryCatch(nwsrfsr::nwsrfs_eval(ctx$plan, values), error = reject_model_candidate)
  results_daily <- ctx$daily$template
  results_daily$sim_flow_cfs <- aggregate_daily_sim(sim, ctx$daily$aggregator)
  if (isTRUE(return_flow)) return(results_daily)

  results_inst <- ctx$instantaneous$template
  if (!is.null(results_inst)) {
    results_inst$sim_flow_cfs <- sim[ctx$instantaneous$rows]
  }
  score <- ctx$objective(results_daily, results_inst)
  c(obj_fun = validate_objective_score(score, require_finite = FALSE))
}

#' Compute the parallel check-in chunk length for EDDS given current and total iterations.
edds_chunk_length <- function(i, t_iter) {
  if (t_iter == 5000L) {
    if (i < round(2 / 5 * t_iter, -2)) {
      p_iter <- 1000L
    } else if (i < round(7 / 10 * t_iter, -2)) {
      p_iter <- 500L
    } else if (i < round(9 / 10 * t_iter, -2)) {
      p_iter <- 100L
    } else {
      p_iter <- 10L
    }
  } else {
    if (i < round(2 / 5 * t_iter, -2)) {
      p_iter <- 1000L
    } else if (i < round(1 / 2 * t_iter, -2)) {
      p_iter <- 500L
    } else if (i < round(4 / 5 * t_iter, -2)) {
      p_iter <- 100L
    } else {
      p_iter <- 10L
    }
  }
  as.integer(min(p_iter, t_iter - i))
}

# Source the evaluator and its dependencies relative to the controller.
# This function is self-contained so it can run on a fresh PSOCK worker.
initialize_edds_worker <- function(r_dir, ctx) {
  for (module in c("cli.R", "metrics.R", "parameters.R", "optimizer.R")) {
    sys.source(file.path(r_dir, module), envir = .GlobalEnv)
  }
  objectives <- load_obj_funs(r_dir, parent_env = .GlobalEnv)
  ctx$objective <- objectives[[paste0(ctx$objective_name, "_obj")]]
  if (!is.function(ctx$objective)) {
    stop("Unknown worker objective function: ", ctx$objective_name, call. = FALSE)
  }
  assign(".worker_ctx", ctx, envir = .GlobalEnv)
  invisible(NULL)
}

# Keep check-in dispatch outside ep_dds() so the worker reads its resident
# context instead of serializing the controller's call frame for each chunk.
worker_dds_ctx <- function(p_bounds, f_best, p_best, c_iter, t_iter, p_iter, r) {
  dds(evaluate_candidate, p_bounds, f_best, p_best, c_iter, t_iter, p_iter, r,
      ctx = get(".worker_ctx", envir = .GlobalEnv))
}

#' Evolving Dynamically Dimensioned Search (EDDS).
#'
#' Runs parallel independent DDS chains on worker processes, periodically
#' synchronizing all workers to the best parameter vector found so far.
#'
#' The model context is exported once to the worker processes so
#' forcing and observation tables are not re-serialized on every check-in.
ep_dds <- function(ctx, p_bounds, t_iter = 1000L, n_cores = 4L, r = 0.2,
                   seed = NULL, r_dir = NULL, cluster_type = NULL) {
  # Step 1: Validate inputs before spawning workers
  if (missing(ctx) || is.null(ctx)) {
    stop("'ctx' must be a model context", call. = FALSE)
  }
  if (!is.data.frame(p_bounds)) {
    stop("parameters must be given as a data frame", call. = FALSE)
  }
  required <- c("name", "min", "max")
  if (is.null(names(p_bounds)) || !all(required %in% colnames(p_bounds))) {
    stop(
      "missing column names in data frame of parameters, expecting '",
      paste(required, collapse = "', '"), "'",
      call. = FALSE
    )
  }
  if (any(p_bounds$max < p_bounds$min)) {
    stop("parameter ranges not reasonable (max < min)", call. = FALSE)
  }
  t_iter <- as.integer(t_iter)
  if (is.na(t_iter) || t_iter < 1L) {
    stop("'t_iter' must be a positive integer", call. = FALSE)
  }

  # Resolve seed before starting cluster so every run is replayable
  if (is.null(seed) || is.na(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  }
  seed <- as.integer(seed)

  # Resolve R/ directory for PSOCK workers
  if (is.null(r_dir)) {
    if (exists("R_DIR", inherits = TRUE)) {
      r_dir <- get("R_DIR", inherits = TRUE)
    } else {
      r_dir <- file.path(getwd(), "R")
    }
  }
  r_dir <- normalizePath(r_dir, winslash = "/", mustWork = FALSE)

  # Start worker cluster and guarantee teardown even on error
  my_cluster <- make_worker_cluster(n_cores, type = cluster_type)
  on.exit(try(parallel::stopCluster(my_cluster), silent = TRUE), add = TRUE)

  # Deterministic, independent L'Ecuyer-CMRG streams:
  # master takes stream 0; workers receive streams 1..n_cores.
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  master_stream <- globalenv()$.Random.seed
  assign(".Random.seed", parallel::nextRNGStream(master_stream), envir = .GlobalEnv)
  parallel::clusterSetRNGStream(cl = my_cluster, iseed = NULL)
  assign(".Random.seed", master_stream, envir = .GlobalEnv)

  # Ship the model context once. Each worker loads and binds its own objective
  # so the context carries no master-side function environment, and drop the
  # full baseline/observation tables that workers never read during nwsrfs_eval().
  ctx_ship <- ctx
  ctx_ship$objective <- NULL
  ctx_ship$baseline <- NULL
  if (inherits(ctx_ship$plan, "nwsrfs_plan")) {
    ctx_ship$plan$daily_flow <- NULL
    ctx_ship$plan$inst_flow <- NULL
  }
  parallel::clusterCall(my_cluster, initialize_edds_worker, r_dir, ctx_ship)

  # Step 2: Establish a finite incumbent on the master stream before logging.
  basin <- if (is.null(ctx$basin)) "unknown" else ctx$basin
  initial <- initialize_dds_best(evaluate_candidate, p_bounds, t_iter, basin, seed, ctx = ctx)
  i <- initial$retries
  p_best <- initial$p
  f_best <- initial$score

  # Pre-collect trace chunks on master (avoid O(N^2) rbind and worker trace IPC)
  p_chunks <- list(matrix(unname(p_best), nrow = 1L))
  f_chunks <- list(as.numeric(f_best[1L]))

  message("")
  message("===============================================================================================")
  message("                                     Running optimization")
  message("===============================================================================================")
  can_report_daily <- sum(is.finite(ctx$daily$template$flow_cfs)) >= 2L

  log_progress <- function(iter_num, f_val, p_len, p_vec) {
    progress <- paste0(
      "iter:", format(iter_num, width = nchar(t_iter) + 1L, justify = "right"),
      "  Fbest:", format(round(f_val, ifelse(f_val <= -100, 2, 3)), width = 9L, nsmall = 3L, justify = "right"),
      "  Piter_Len:", format(as.integer(p_len), width = 6L, justify = "right")
    )
    if (can_report_daily) {
      sim <- daily_diagnostic_pairs(evaluate_candidate(p_vec, ctx, return_flow = TRUE))
      if (nrow(sim) >= 2L) {
        if (iter_num == initial$retries) message("* Daily Flow Metrics Displayed")
        nse_best <- NSE(sim$sim_flow_cfs, sim$flow_cfs)
        pbias_best <- pbias(sim$sim_flow_cfs, sim$flow_cfs)
        r2_best <- rPearson(sim$sim_flow_cfs, sim$flow_cfs)^2
        kge_best <- KGE(sim$sim_flow_cfs, sim$flow_cfs)
        progress <- paste0(
          progress,
          "  Pbias:", format(round(pbias_best, 2), width = 8L, nsmall = 2L, justify = "right"), "%",
          "  R2:", format(round(r2_best, 2), width = 6L, nsmall = 2L, justify = "right"),
          "  NSE:", format(round(nse_best, 2), width = 6L, nsmall = 2L, justify = "right"),
          "  KGE:", format(round(kge_best, 2), width = 6L, nsmall = 2L, justify = "right")
        )
      }
    }
    message(progress)
  }

  log_progress(i, f_best[1L], 1L, p_best)

  worker_seeds_list <- list()
  worker_rejections <- stats::setNames(rep(list(integer()), length(my_cluster)),
                                        paste0("worker_", seq_along(my_cluster)))
  bounds_slim <- p_bounds[, c("name", "min", "max"), drop = FALSE]

  while (i < t_iter) {
    p_iter <- edds_chunk_length(i, t_iter)

    ep_dds_results <- parallel::clusterCall(
      cl = my_cluster,
      worker_dds_ctx,
      p_bounds = bounds_slim,
      f_best = f_best,
      p_best = p_best,
      c_iter = i,
      t_iter = t_iter,
      p_iter = p_iter,
      r = r
    )

    # All chains spend their scheduled trials, including chains that lose the check-in.
    worker_rejections <- Map(add_dds_rejections, worker_rejections,
                             lapply(ep_dds_results, function(x) x$rejections))
    f_best_values <- vapply(ep_dds_results, function(x) as.numeric(x$f_best[1L]), numeric(1L))
    par_best <- which.min(f_best_values)
    winner <- ep_dds_results[[par_best]]

    f_best <- winner$f_best
    p_best <- winner$p_best
    p_chunks[[length(p_chunks) + 1L]] <- winner$p_trace
    f_chunks[[length(f_chunks) + 1L]] <- winner$f_trace

    # Keep per-worker seeds un-flattened so distinctness can be verified per step
    worker_seeds_list[[as.character(i)]] <- lapply(ep_dds_results, function(x) x$seed)

    prev_i <- i
    i <- i + p_iter
    if ((i %/% 100L) > (prev_i %/% 100L) || i == t_iter) {
      log_progress(i, f_best[1L], p_iter, p_best)
    }
  }

  p_trace <- as.data.frame(do.call(rbind, p_chunks))
  names(p_trace) <- p_bounds$name
  f_trace <- data.frame(obj_fun = unlist(f_chunks, use.names = FALSE))

  list(
    f_best = f_best,
    p_best = p_best,
    f_trace = f_trace,
    p_trace = p_trace,
    seeds = worker_seeds_list,
    seed = seed,
    rejections = Reduce(add_dds_rejections, worker_rejections, init = initial$rejections),
    rejections_by_chain = c(list(master = initial$rejections), worker_rejections)
  )
}

#' Dynamically Dimensioned Search (DDS) chunk runner.
#'
#' Independent Apache-2.0 reimplementation of Tolson & Shoemaker (2007),
#' Equations 1-4:
#'
#'   Tolson, B. A. and Shoemaker, C. A. (2007). Dynamically dimensioned search
#'   algorithm for computationally efficient watershed model calibration.
#'   Water Resources Research, 43, W01413. doi:10.1029/2005WR004723.
#'
#' Runs `p_iter` iterations starting from global iteration offset `c_iter` out of
#' `t_iter` total iterations, storing traces in preallocated numeric arrays.
dds <- function(fn, p_bounds, f_best, p_best, c_iter = 0L,
                t_iter = 10000L, p_iter = 100L, r = 0.2, ...) {
  n_pars <- nrow(p_bounds)
  p_min <- as.numeric(p_bounds$min)
  p_max <- as.numeric(p_bounds$max)
  p_span <- p_max - p_min
  log_t <- if (t_iter > 1L) log(t_iter) else 1

  p_trace <- matrix(NA_real_, nrow = p_iter, ncol = n_pars)
  f_trace <- numeric(p_iter)
  rejections <- integer()

  # Capture worker RNG state at chunk entry for stream-uniqueness verification
  worker_seed <- globalenv()$.Random.seed

  for (step in seq_len(p_iter)) {
    # Eq. 1 (Tolson & Shoemaker 2007): probability of perturbing each dimension
    prob <- if (t_iter > 1L) 1 - log(step + c_iter) / log_t else 1
    idx <- which(stats::runif(n_pars) <= prob)
    if (length(idx) == 0L) {
      idx <- sample.int(n_pars, size = 1L)
    }

    # Eq. 2: Gaussian perturbation scaled by r * (max - min)
    p_cand <- p_best
    p_cand[idx] <- p_best[idx] + r * p_span[idx] * stats::rnorm(length(idx), mean = 0, sd = 1)

    # Eqs. 3-4: Reflection at lower and upper bounds, clamped on overshoot
    below <- idx[p_cand[idx] < p_min[idx]]
    if (length(below) > 0L) {
      p_cand[below] <- p_min[below] + (p_min[below] - p_cand[below])
      overshoot <- below[p_cand[below] > p_max[below]]
      if (length(overshoot) > 0L) {
        p_cand[overshoot] <- p_min[overshoot]
      }
    }

    above <- idx[p_cand[idx] > p_max[idx]]
    if (length(above) > 0L) {
      p_cand[above] <- p_max[above] - (p_cand[above] - p_max[above])
      overshoot <- above[p_cand[above] < p_min[above]]
      if (length(overshoot) > 0L) {
        p_cand[overshoot] <- p_max[overshoot]
      }
    }

    # Greedy acceptance
    trial <- dds_trial(fn, p_cand, ...)
    if (!is.null(trial$rejection)) {
      rejections <- add_dds_rejections(rejections, stats::setNames(1L, trial$rejection))
    } else if (trial$score[1L] <= f_best[1L]) {
      f_best <- trial$score
      p_best <- p_cand
    }

    p_trace[step, ] <- p_best
    f_trace[step] <- as.numeric(f_best[1L])
  }

  list(
    f_best = f_best,
    p_best = p_best,
    f_trace = f_trace,
    p_trace = p_trace,
    seed = worker_seed,
    rejections = rejections
  )
}
