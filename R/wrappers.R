# Model wrappers and Evolving Dynamically Dimensioned Search (EDDS) optimizer.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Dependencies: base R, nwsrfsr, and sibling modules in R/
# (cli.R, cluster.R, metrics.R, obj_fun.R).

# Update default parameter table with a vector of candidate parameter values.
update_params <- function(p, p_names, default_pars) {
  updated_pars <- as.data.frame(default_pars, stringsAsFactors = FALSE)
  updated_pars$p_name <- paste0(updated_pars$name, "_", updated_pars$zone)
  idx <- match(updated_pars$p_name, p_names)
  hit <- !is.na(idx)
  if (any(hit)) {
    updated_pars$value[hit] <- unname(p[idx[hit]])
  }
  updated_pars <- updated_pars[order(updated_pars$zone, updated_pars$name), , drop = FALSE]
  rownames(updated_pars) <- NULL
  updated_pars
}

#' Mirror Zone 1 parameters onto any consumptive-use (CU) zones, preserving
#' each CU zone's own area, `peadj_*` parameters, and `type == "consuse"` rows.
update_cu_params <- function(pars, zone1_name, cu_zones) {
  pars <- as.data.frame(pars, stringsAsFactors = FALSE)
  if (!"p_name" %in% names(pars)) {
    pars$p_name <- paste0(pars$name, "_", pars$zone)
  }
  zone1_pars <- pars[pars$zone == zone1_name, , drop = FALSE]

  for (cu_zone_name in cu_zones) {
    cu_zone_pars <- zone1_pars[substr(zone1_pars$name, 1L, 6L) != "peadj_", , drop = FALSE]
    cu_zone_area <- pars$value[pars$zone == cu_zone_name & pars$name == "zone_area"]
    cu_zone_peadj <- pars[
      substr(pars$name, 1L, 6L) == "peadj_" & pars$zone == cu_zone_name & pars$type == "sac",
      ,
      drop = FALSE
    ]

    cu_zone_pars$zone <- cu_zone_name
    cu_zone_pars$p_name <- paste0(cu_zone_pars$name, "_", cu_zone_pars$zone)

    keep_other <- pars$zone != cu_zone_name | pars$type == "consuse"
    pars <- rbind(pars[keep_other, , drop = FALSE], cu_zone_pars, cu_zone_peadj)
    pars$value[pars$zone == cu_zone_name & pars$name == "zone_area"] <- cu_zone_area
  }
  pars <- pars[order(pars$zone, pars$name), , drop = FALSE]
  rownames(pars) <- NULL
  pars
}

# Daily diagnostics use finite pairs from the already masked, post-warmup simulation.
daily_diagnostic_pairs <- function(daily) {
  keep <- is.finite(daily$sim_flow_cfs) & is.finite(daily$flow_cfs)
  daily[keep, c("sim_flow_cfs", "flow_cfs"), drop = FALSE]
}

#' Convert 6-hour instantaneous flow to 6-hour period average (and optionally daily mean).
inst_to_ave <- function(forcing, sim_flow_cfs, agg_to_daily = FALSE) {
  f1 <- forcing[[1L]]
  n <- length(sim_flow_cfs)
  ave <- if (n >= 2L) {
    c((sim_flow_cfs[-n] + sim_flow_cfs[-1L]) * 0.5, NA_real_)
  } else {
    sim_flow_cfs
  }
  if (n >= 2L) {
    if (!anyNA(sim_flow_cfs)) {
      ave[n] <- ave[n - 1L]
    } else {
      ave <- fill_na_locf(ave)
    }
  }

  if (agg_to_daily) {
    day_key <- make_date_key(f1, c("year", "month", "day"))
    uniq_days <- unique(day_key)
    day_id <- match(day_key, uniq_days)
    first_of_day <- match(uniq_days, day_key)
    day_means <- as.numeric(rowsum(ave, day_id, reorder = TRUE, na.rm = FALSE)) /
      tabulate(day_id, nbins = length(uniq_days))
    data.frame(
      year = f1$year[first_of_day],
      month = f1$month[first_of_day],
      day = f1$day[first_of_day],
      sim_flow_cfs = day_means,
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      year = f1$year,
      month = f1$month,
      day = f1$day,
      hour = f1$hour,
      sim_flow_cfs = ave,
      stringsAsFactors = FALSE
    )
  }
}

#' Precompute invariant indexing structures for fast repeated model_wrapper() calls.
#'
#' All parameter-name mappings, CU parameter mirroring indices, daily aggregation
#' indices, and observation-to-simulation timestamp alignments are fixed across
#' an entire calibration run. Precomputing them once removes per-iteration merges,
#' sorting, and data.frame reshaping from the optimizer hot loop.
prepare_model_context <- function(p_names, dt_hours, default_pars, obs_daily, obs_inst,
                                  forcing_raw, upflow, obj_fun, n_zones, cu_zones,
                                  obj_funs_env = NULL) {
  base_pars <- as.data.frame(default_pars, stringsAsFactors = FALSE)
  base_pars$p_name <- paste0(base_pars$name, "_", base_pars$zone)
  base_pars <- base_pars[order(base_pars$zone, base_pars$name), , drop = FALSE]
  rownames(base_pars) <- NULL

  has_cu <- length(cu_zones) > 0L
  zone1_name <- names(forcing_raw)[1L]

  # Build the canonical post-CU parameter table layout once so per-iteration
  # updates only copy the numeric `value` vector.
  if (has_cu) {
    pars_template <- update_cu_params(base_pars, zone1_name, cu_zones)
  } else {
    pars_template <- base_pars
  }
  base_values <- as.numeric(pars_template$value)

  # Direct map from candidate vector `p` -> rows of pars_template
  p_map <- match(pars_template$p_name, p_names)
  par_rows <- which(!is.na(p_map))
  par_src <- p_map[par_rows]

  # For CU zones, mirror zone1 rows (except zone_area, peadj_*, type == "consuse")
  cu_dst_idx <- integer(0L)
  cu_src_idx <- integer(0L)
  if (has_cu) {
    z1_rows <- which(pars_template$zone == zone1_name)
    z1_names <- pars_template$name[z1_rows]
    for (cu_z in cu_zones) {
      dst <- which(
        pars_template$zone == cu_z &
          pars_template$type != "consuse" &
          pars_template$name != "zone_area" &
          substr(pars_template$name, 1L, 6L) != "peadj_"
      )
      src <- z1_rows[match(pars_template$name[dst], z1_names)]
      keep <- !is.na(src)
      cu_dst_idx <- c(cu_dst_idx, dst[keep])
      cu_src_idx <- c(cu_src_idx, src[keep])
    }
  }

  # Precompute daily aggregation groups in sorted (year, month, day) order
  f1 <- forcing_raw[[1L]]
  n_inst <- nrow(f1)
  day_key <- as.integer(f1$year) * 10000L + as.integer(f1$month) * 100L + as.integer(f1$day)
  uniq_days <- sort(unique(day_key))
  n_days <- length(uniq_days)
  day_id <- match(day_key, uniq_days)
  day_counts <- tabulate(day_id, nbins = n_days)
  first_of_day <- match(uniq_days, day_key)

  sim_daily_dates <- data.frame(
    year = f1$year[first_of_day],
    month = f1$month[first_of_day],
    day = f1$day[first_of_day],
    .day_idx = seq_len(n_days),
    stringsAsFactors = FALSE
  )

  # Align daily observations once and always exclude the 1-year (365-day) cold-start
  # warmup by simulation day index (never silently calibrate against warmup).
  aligned_daily <- merge_by_date(sim_daily_dates, obs_daily, by = c("year", "month", "day"))
  warmup_daily <- 365L
  aligned_daily <- aligned_daily[aligned_daily$.day_idx > warmup_daily, , drop = FALSE]
  daily_sim_idx <- aligned_daily$.day_idx
  results_daily_template <- aligned_daily[, setdiff(names(aligned_daily), ".day_idx"), drop = FALSE]
  # Match original column order: year, month, day, sim_flow_cfs, flow_cfs, ...
  other_cols <- setdiff(names(results_daily_template), c("year", "month", "day"))
  results_daily_template$sim_flow_cfs <- numeric(nrow(results_daily_template))
  if (nrow(results_daily_template) > 0L) results_daily_template$sim_flow_cfs[] <- NA_real_
  results_daily_template <- results_daily_template[, c("year", "month", "day", "sim_flow_cfs", other_cols), drop = FALSE]
  rownames(results_daily_template) <- NULL

  # Align instantaneous observations once and always exclude the 1-year warmup by sim step
  warmup_inst <- as.integer(365L * (24L / dt_hours))
  if (!is.null(obs_inst)) {
    sim_inst_dates <- data.frame(
      year = f1$year,
      month = f1$month,
      day = f1$day,
      hour = f1$hour,
      .inst_idx = seq_len(n_inst),
      stringsAsFactors = FALSE
    )
    aligned_inst <- merge_by_date(sim_inst_dates, obs_inst, by = c("year", "month", "day", "hour"))
    aligned_inst <- aligned_inst[aligned_inst$.inst_idx > warmup_inst, , drop = FALSE]
    inst_sim_idx <- aligned_inst$.inst_idx
    results_inst_template <- aligned_inst[, setdiff(names(aligned_inst), ".inst_idx"), drop = FALSE]
    other_inst <- setdiff(names(results_inst_template), c("year", "month", "day", "hour"))
    results_inst_template$sim_flow_cfs <- numeric(nrow(results_inst_template))
    if (nrow(results_inst_template) > 0L) results_inst_template$sim_flow_cfs[] <- NA_real_
    results_inst_template <- results_inst_template[, c("year", "month", "day", "hour", "sim_flow_cfs", other_inst), drop = FALSE]
    rownames(results_inst_template) <- NULL
  } else {
    inst_sim_idx <- NULL
    results_inst_template <- NULL
  }

  # Reject insufficient post-warmup observations for active objective components
  # while allowing unused (NULL) components to remain empty.
  if (!is.null(obj_fun) && nzchar(obj_fun)) {
    uses_daily <- !grepl("^NULL_", obj_fun)
    uses_inst <- !grepl("_NULL$", obj_fun)
    if (uses_daily) {
      n_obs_daily <- if ("flow_cfs" %in% names(results_daily_template)) {
        sum(!is.na(results_daily_template$flow_cfs))
      } else {
        nrow(results_daily_template)
      }
      if (n_obs_daily <= 1L) {
        stop(
          "Insufficient post-warmup daily observations (", n_obs_daily,
          ") after excluding the ", warmup_daily, "-day warmup period",
          call. = FALSE
        )
      }
    }
    if (uses_inst) {
      n_obs_inst <- if (!is.null(results_inst_template) && "flow_cfs" %in% names(results_inst_template)) {
        sum(!is.na(results_inst_template$flow_cfs))
      } else if (!is.null(results_inst_template)) {
        nrow(results_inst_template)
      } else {
        0L
      }
      if (n_obs_inst <= 1L) {
        stop(
          "Insufficient post-warmup instantaneous observations (", n_obs_inst,
          ") after excluding the ", warmup_daily, "-day warmup period",
          call. = FALSE
        )
      }
    }
  }

  # CU daily input template (sorted by year, month, day)
  cu_daily_template <- if (has_cu) {
    data.frame(
      year = sim_daily_dates$year,
      month = sim_daily_dates$month,
      day = sim_daily_dates$day,
      flow = NA_real_,
      pet = NA_real_,
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }

  # Plain data.frames for forcing_raw / upflow
  forcing_df <- lapply(forcing_raw, function(x) as.data.frame(x, stringsAsFactors = FALSE))
  upflow_df <- if (!is.null(upflow)) {
    lapply(upflow, function(x) as.data.frame(x, stringsAsFactors = FALSE))
  } else {
    NULL
  }

  obj_fun_fn <- if (!is.null(obj_funs_env)) {
    obj_funs_env[[paste0(obj_fun, "_obj")]]
  } else {
    NULL
  }

  list(
    dt_hours = dt_hours,
    n_zones = n_zones,
    cu_zones = cu_zones,
    has_cu = has_cu,
    n_cu_zones = length(cu_zones),
    has_upflow = !is.null(upflow_df),
    obj_fun = obj_fun,
    obj_fun_fn = obj_fun_fn,
    pars_template = pars_template,
    base_values = base_values,
    par_rows = par_rows,
    par_src = par_src,
    cu_dst_idx = cu_dst_idx,
    cu_src_idx = cu_src_idx,
    forcing_raw = forcing_df,
    upflow = upflow_df,
    n_inst = n_inst,
    n_days = n_days,
    day_id = day_id,
    day_counts = day_counts,
    daily_sim_idx = daily_sim_idx,
    results_daily_template = results_daily_template,
    inst_sim_idx = inst_sim_idx,
    results_inst_template = results_inst_template,
    cu_daily_template = cu_daily_template
  )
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

# Prepare a scoring context from the controller's initialized model. Observation
# cleanup and fold discovery happen once here. Workers can reuse the context
# without accessing basin files or changing the baseline between candidates.
prepare_candidate_context <- function(model, basin_dir, obj_fun, obj_funs_env, fold = NULL) {
  basin <- basename(basin_dir)
  objective <- obj_funs_env[[paste0(obj_fun, "_obj")]]
  if (!is.function(objective)) stop("Unknown objective function: ", obj_fun, call. = FALSE)

  baseline <- model$run
  mapping <- model$mapping
  missing <- setdiff(mapping$midpoint$p_name[mapping$update_rows], baseline$pars$p_name)
  if (length(missing)) {
    stop("Basin ", basin, ": candidate parameters missing from the baseline: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  daily <- nwsrfsr::sim_to_daily(baseline, obs = FALSE, spinup_years = 0L)
  obs_daily <- clean_observed_outlet(baseline$daily_flow, basin,
                                    file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
  obs_inst <- clean_observed_outlet(baseline$inst_flow, basin,
                                   file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv")))
  fold_keys <- if (is.null(fold)) NULL else read_cv_fold(basin_dir, fold, model$grid)
  masks <- derive_scoring_masks(model$grid, model$dt_hours, daily$date, baseline,
                                obs_daily, obs_inst, fold_keys, obj_fun)
  day_cols <- c("year", "month", "day")
  list(baseline = baseline, mapping = mapping, objective = objective, masks = masks, basin = basin,
       daily = candidate_flow_template(daily[day_cols], masks$daily, obs_daily),
       instantaneous = if (is.null(obs_inst)) NULL else
         candidate_flow_template(model$grid, masks$instantaneous, obs_inst))
}

# Candidate rejections and accounting

# nwsrfsr 1.1.1 reports parameter-domain errors as plain errors. Match the
# verified messages exactly so a missing input or a failed package invariant
# still stops calibration. This is used only around an initialized model update.
reject_model_candidate <- function(error) {
  reason <- conditionMessage(error)
  known_constraints <- c(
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
  if (!reason %in% c(known_constraints, forcing_constraints)) stop(error)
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

# Score a single DDS candidate against the original midpoint run. The package
# applies the retained timing and forcing options and returns the final outlet.
# return_flow provides the calibration daily table used by progress and winner checks.
evaluate_candidate <- function(candidate, ctx, return_flow = FALSE) {
  updates <- parameter_updates(ctx$mapping, candidate)
  run <- tryCatch(nwsrfsr::update_pars(ctx$baseline, updates), error = reject_model_candidate)
  daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
  results_daily <- ctx$daily$template
  results_daily$sim_flow_cfs <- daily$sim_cfs[ctx$daily$rows]
  if (isTRUE(return_flow)) return(results_daily)

  results_inst <- ctx$instantaneous$template
  if (!is.null(results_inst)) {
    results_inst$sim_flow_cfs <- run$sim[ctx$instantaneous$rows]
  }
  score <- ctx$objective(results_daily, results_inst)
  c(obj_fun = validate_objective_score(score, require_finite = FALSE))
}

#' Evaluate the NWSRFS model chain for candidate parameter vector `p`.
#'
#' When `ctx` (from `prepare_model_context()`) is provided, uses precomputed
#' index maps to avoid per-iteration merges and copies. When `ctx` is omitted,
#' builds it on the fly for convenience.
model_wrapper <- function(p, p_names = NULL, dt_hours = 6, default_pars = NULL,
                          obs_daily = NULL, obs_inst = NULL,
                          forcing_raw = NULL, upflow = NULL, obj_fun = NULL,
                          n_zones = NULL, cu_zones = character(0L),
                          return_flow = FALSE, ctx = NULL, obj_funs_env = NULL) {
  if (is.null(ctx)) {
    ctx <- prepare_model_context(
      p_names = p_names, dt_hours = dt_hours, default_pars = default_pars,
      obs_daily = obs_daily, obs_inst = obs_inst,
      forcing_raw = forcing_raw, upflow = upflow, obj_fun = obj_fun,
      n_zones = n_zones, cu_zones = cu_zones, obj_funs_env = obj_funs_env
    )
  }

  # 1. Update parameters (and mirror zone 1 -> CU zones) in O(n_pars)
  vals <- ctx$base_values
  vals[ctx$par_rows] <- unname(p[ctx$par_src])
  if (ctx$has_cu && length(ctx$cu_dst_idx) > 0L) {
    vals[ctx$cu_dst_idx] <- vals[ctx$cu_src_idx]
  }
  pars <- ctx$pars_template
  pars$value <- vals

  # 2. Forcing adjustment
  if (ctx$n_zones > 0L) {
    forcing_adj <- nwsrfsr::fa_nwrfc(ctx$dt_hours, ctx$forcing_raw, pars)
  } else {
    forcing_adj <- ctx$forcing_raw
  }

  # 3. Core hydrologic model chain
  if (!ctx$has_upflow) {
    # Includes chanloss but not consuse
    sim <- nwsrfsr::sac_snow_uh(ctx$dt_hours, forcing_adj, pars)
  } else if (ctx$n_zones == 0L) {
    sim <- nwsrfsr::lagk(ctx$dt_hours, ctx$upflow, pars)
    sim <- nwsrfsr::chanloss(sim, forcing_adj, ctx$dt_hours, pars)
  } else {
    # Includes chanloss but not consuse
    sim <- nwsrfsr::sac_snow_uh_lagk(ctx$dt_hours, forcing_adj, ctx$upflow, pars)
  }

  # 4. 6-hour instantaneous -> 6-hour period average
  n <- ctx$n_inst
  ave <- if (n >= 2L) {
    c((sim[-n] + sim[-1L]) * 0.5, NA_real_)
  } else {
    sim
  }
  if (n >= 2L) {
    if (!anyNA(sim)) {
      ave[n] <- ave[n - 1L]
    } else {
      ave <- fill_na_locf(ave)
    }
  }

  # 5. Daily aggregation (and consumptive use adjustment if present)
  day_id <- ctx$day_id
  sim_daily_vec <- as.numeric(rowsum(ave, day_id, reorder = TRUE)) / ctx$day_counts
  sim_inst_vec <- sim

  if (ctx$has_cu) {
    # To match CHPS, PET is shifted back by one step so it falls in the previous day
    pet_raw <- forcing_adj[[1L]]$pet_mm
    pet_shifted <- if (n >= 2L) c(pet_raw[-1L], NA_real_) else pet_raw
    if (n >= 2L) {
      if (!anyNA(pet_raw)) {
        pet_shifted[n] <- pet_raw[n]
      } else {
        pet_shifted <- fill_na_locf(pet_shifted)
      }
    }

    cu_in <- ctx$cu_daily_template
    cu_in$flow <- sim_daily_vec
    cu_in$pet <- as.numeric(rowsum(pet_shifted, day_id, reorder = TRUE))

    cu_out <- nwsrfsr::consuse(cu_in, pars)

    if (ctx$n_cu_zones > 1L) {
      # Each CONSUSE zone's qadj includes the full basin qnat (qadj = qnat + qrfout - qdiv).
      # Sum net diversions (qdiv - qrfout) across CU zones and subtract from qnat once.
      cu_all <- rbind_dfs(cu_out)
      cu_key <- make_date_key(cu_all, c("year", "month", "day"))
      in_key <- make_date_key(cu_in, c("year", "month", "day"))
      gid <- match(cu_key, in_key)
      cu_mat <- rowsum(
        cbind(cu_all$qdiv, cu_all$qrfout),
        gid,
        reorder = TRUE,
        na.rm = FALSE
      )
      out_idx <- as.integer(rownames(cu_mat))
      cu_qnetdiv <- numeric(length(in_key))
      cu_qnetdiv[out_idx] <- as.numeric(cu_mat[, 1L] - cu_mat[, 2L])
      cu_qadj <- sim_daily_vec - cu_qnetdiv
    } else {
      cu_qadj <- cu_out$qadj
      cu_qnetdiv <- cu_out$qdiv - cu_out$qrfout
    }

    sim_daily_vec <- cu_qadj

    # Apply daily net diversion to 6-hour instantaneous flows; to match CHPS the
    # 00:00 value comes from the previous day (lag 1 step, fill first upward).
    qnetdiv_6hr <- cu_qnetdiv[day_id]
    if (n >= 2L) {
      if (!anyNA(qnetdiv_6hr)) {
        qnetdiv_6hr <- c(qnetdiv_6hr[1L], qnetdiv_6hr[-n])
      } else {
        qnetdiv_6hr <- fill_na_nocb(c(NA_real_, qnetdiv_6hr[-n]))
      }
    }
    sim_inst_vec <- sim_inst_vec - qnetdiv_6hr
  }

  # 6. Assemble pre-aligned daily and instantaneous frames (warmup already stripped)
  results_daily <- ctx$results_daily_template
  results_daily$sim_flow_cfs <- sim_daily_vec[ctx$daily_sim_idx]

  if (isTRUE(return_flow)) {
    return(results_daily)
  }

  if (!is.null(ctx$results_inst_template)) {
    results_inst <- ctx$results_inst_template
    results_inst$sim_flow_cfs <- sim_inst_vec[ctx$inst_sim_idx]
  } else {
    results_inst <- NULL
  }

  obj_fun_fn <- ctx$obj_fun_fn
  if (is.null(obj_fun_fn)) {
    if (!exists("obj_funs", inherits = TRUE)) {
      stop("obj_funs environment not found; pass obj_funs_env or load R/obj_fun.R", call. = FALSE)
    }
    obj_fun_fn <- get("obj_funs", inherits = TRUE)[[paste0(ctx$obj_fun, "_obj")]]
  }
  obj <- obj_fun_fn(results_daily, results_inst)

  c(obj_fun = validate_objective_score(obj, require_finite = FALSE))
}

#' Run EDDS optimization for a basin.
run_controller_edds <- function(lower, upper, basin, dt_hours, default_pars,
                                obs_daily, obs_inst, forcing, upflow = NULL,
                                obj_fun = "rmse", n_zones, cu_zones = character(0L),
                                n_cores, lite = FALSE, t_iter = NULL,
                                seed = NULL, r_dir = NULL, obj_funs_env) {
  if (is.null(t_iter) || is.na(t_iter)) t_iter <- if (isTRUE(lite)) 2500L else 5000L

  ctx <- prepare_model_context(
    p_names = names(lower),
    dt_hours = dt_hours,
    default_pars = default_pars,
    obs_daily = obs_daily,
    obs_inst = obs_inst,
    forcing_raw = forcing,
    upflow = upflow,
    obj_fun = obj_fun,
    n_zones = n_zones,
    cu_zones = cu_zones,
    obj_funs_env = obj_funs_env
  )
  ctx$basin <- basin

  # Probe the same masked, post-warmup records used by model_wrapper().
  test_daily <- ctx$results_daily_template
  test_inst <- ctx$results_inst_template
  test_daily$sim_flow_cfs <- test_daily$flow_cfs + 1
  if (!is.null(test_inst)) test_inst$sim_flow_cfs <- test_inst$flow_cfs + 1
  tryCatch(
    validate_objective_score(ctx$obj_fun_fn(test_daily, test_inst)),
    error = function(e) {
      stop("Objective Function had the following error, exiting: ", conditionMessage(e), call. = FALSE)
    }
  )

  ep_dds(
    p_bounds = data.frame(
      name = names(lower),
      min = unname(lower),
      max = unname(upper),
      stringsAsFactors = FALSE
    ),
    t_iter = as.integer(t_iter),
    n_cores = as.integer(n_cores),
    r = 0.2,
    seed = seed,
    r_dir = r_dir,
    ctx = ctx
  )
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

  # Bootstrap workers using absolute paths (works on Windows PSOCK and from any cwd)
  # Each worker loads its own copy of the objective function.
  ctx_ship <- ctx
  ctx_ship$obj_fun_fn <- NULL
  worker_init <- list(r_dir = r_dir, ctx = ctx_ship)
  parallel::clusterExport(my_cluster, "worker_init", envir = environment())
  parallel::clusterEvalQ(my_cluster, {
    sys.source(file.path(worker_init$r_dir, "cli.R"), envir = .GlobalEnv)
    sys.source(file.path(worker_init$r_dir, "metrics.R"), envir = .GlobalEnv)
    assign("obj_funs", load_obj_funs(worker_init$r_dir, parent_env = .GlobalEnv), envir = .GlobalEnv)
    sys.source(file.path(worker_init$r_dir, "wrappers.R"), envir = .GlobalEnv)
    .worker_ctx <- worker_init$ctx
    .worker_ctx$obj_fun_fn <- obj_funs[[paste0(.worker_ctx$obj_fun, "_obj")]]
    assign(".worker_ctx", .worker_ctx, envir = .GlobalEnv)
    NULL
  })

  # Step 2: Establish a finite incumbent on the master stream before logging.
  basin <- if (is.null(ctx$basin)) "unknown" else ctx$basin
  initial <- initialize_dds_best(model_wrapper, p_bounds, t_iter, basin, seed, ctx = ctx)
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
  can_report_daily <- sum(is.finite(ctx$results_daily_template$flow_cfs)) >= 2L

  log_progress <- function(iter_num, f_val, p_len, p_vec) {
    progress <- paste0(
      "iter:", format(iter_num, width = nchar(t_iter) + 1L, justify = "right"),
      "  Fbest:", format(round(f_val, ifelse(f_val <= -100, 2, 3)), width = 9L, nsmall = 3L, justify = "right"),
      "  Piter_Len:", format(as.integer(p_len), width = 6L, justify = "right")
    )
    if (can_report_daily) {
      sim <- daily_diagnostic_pairs(model_wrapper(p_vec, return_flow = TRUE, ctx = ctx))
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

  # Wrapper executed on workers when ctx is pre-exported
  worker_dds_ctx <- function(p_bounds, f_best, p_best, c_iter, t_iter, p_iter, r) {
    dds(
      fn = model_wrapper,
      p_bounds = p_bounds,
      f_best = f_best,
      p_best = p_best,
      c_iter = c_iter,
      t_iter = t_iter,
      p_iter = p_iter,
      r = r,
      ctx = get(".worker_ctx", envir = .GlobalEnv)
    )
  }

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

    i <- i + p_iter
    if (i %% 100L == 0L || i == t_iter) {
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
