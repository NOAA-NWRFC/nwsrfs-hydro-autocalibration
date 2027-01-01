# Prepare complete output tables for one saved model run. Later report helpers
# can reuse its model, native grid and masks without reopening or trimming it.

# New settings record the fold. Historical runs encode it in the directory name.
replay_fold_number <- function(run_dir, settings, settings_path) {
  saved <- settings$header[["cv_fold"]]
  named <- if (startsWith(run_dir, "results_cv_")) strsplit(run_dir, "_", fixed = TRUE)[[1L]][3L]
  if (is.null(saved) && is.null(named)) return(NULL)

  values <- c(saved, named)
  folds <- suppressWarnings(as.integer(values))
  if (anyNA(folds) || any(!grepl("^[0-9]+$", values)) || any(folds < 1L)) {
    stop("Invalid CV fold in ", settings_path, " or its results directory", call. = FALSE)
  }
  if (length(unique(folds)) != 1L) {
    stop("CV fold in ", settings_path, " disagrees with results directory ", run_dir, call. = FALSE)
  }
  folds[1L]
}

# Use the shared alignment indices as a left join from the model timeline.
# Rows with missing observations stay in the table for diagnostics and plots.
replay_outlet_table <- function(grid, simulated, observations, observation_rows) {
  grid$sim_flow_cfs <- simulated
  grid$flow_cfs <- if (is.null(observations)) rep(NA_real_, nrow(grid)) else
    as.numeric(observations$flow_cfs[observation_rows])
  grid
}

# Read and replay a single winner. Returns the daily and instantaneous CSV
# columns in full timeline order, with package daily dates and fold membership
# and scoring masks kept separately for callers that split or score the tables.
prepare_outlet_replay <- function(basin_dir, run_dir) {
  # Check the directory name before reading its settings. The shared runner
  # applies the same basin-relative requirement when reopening the winner.
  if (!is.character(run_dir) || length(run_dir) != 1L || is.na(run_dir) ||
      !nzchar(run_dir) || run_dir %in% c(".", "..") || grepl("[/\\\\]", run_dir)) {
    stop("Expected an explicit run directory name for basin ", basename(basin_dir), call. = FALSE)
  }
  settings_path <- file.path(basin_dir, run_dir, "run_settings.txt")
  settings <- read_run_settings(settings_path)
  fold <- replay_fold_number(run_dir, settings, settings_path)
  model <- reopen_model_run(basin_dir, run_dir, settings)
  run <- model$run

  # Take both outlet series from the package after all active components have
  # run. The package chooses the complete daily windows and their dates.
  daily <- nwsrfsr::sim_to_daily(run, obs = FALSE, spinup_years = 0L)
  basin <- basename(basin_dir)
  obs_daily <- clean_observed_outlet(run$daily_flow, basin,
                                    file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
  obs_inst <- clean_observed_outlet(run$inst_flow, basin,
                                   file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv")))
  fold_keys <- if (is.null(fold)) NULL else read_cv_fold(basin_dir, fold, model$grid)
  masks <- derive_scoring_masks(model$grid, model$dt_hours, daily$date, run,
                                obs_daily, obs_inst, fold_keys)
  daily_table <- replay_outlet_table(daily[c("year", "month", "day")], daily$sim_cfs,
                                     obs_daily, masks$daily$obs_index)
  # Preserve an explicit daily imputation flag. Legacy files identify imputed
  # values in Source, and rows without a matching observation have no flag.
  imputed <- obs_daily[["imputed"]]
  if (is.null(imputed)) {
    source <- obs_daily[["Source"]]
    imputed <- if (is.null(source)) rep(FALSE, NROW(obs_daily)) else
      ifelse(is.na(source), NA, grepl("Data_Ranger", source, fixed = TRUE))
  }
  daily_table$imputed <- imputed[masks$daily$obs_index]
  instantaneous <- replay_outlet_table(model$grid, run$sim, obs_inst,
                                       masks$instantaneous$obs_index)

  model$settings <- settings
  model["fold"] <- list(fold)  # Keep an explicit NULL for period-of-record runs.
  model$fold_keys <- fold_keys
  model$daily <- daily_table
  model$daily_dates <- daily$date
  model$instantaneous <- instantaneous
  model$masks <- masks
  model
}

# Component diagnostics --------------------------------------------------------

# The package numbers state columns in the order of the supplied zones or
# reaches. Replace those suffixes while keeping the timestamp columns intact.
label_report_states <- function(states, identifiers) {
  columns <- names(states)
  indexed <- grepl("_[0-9]+$", columns)
  index <- as.integer(sub("^.*_", "", columns[indexed]))
  columns[indexed] <- paste0(sub("_[0-9]+$", "", columns[indexed]), "_", identifiers[index])
  names(states) <- columns
  states
}

# Return the full local state table with one flow column per UH.
# Inactive local runs return NULL.
prepare_local_diagnostics <- function(replay) {
  run <- replay$run
  if (!isTRUE(run$localflow_logic)) return(NULL)

  states <- nwsrfsr::sac_snow_states(run$dt_hours, run$forcings, run$pars)
  if (!isTRUE(run$snow17_logic)) {
    # Rain-only runs still return dummy snow outputs from the combined routine.
    snow_fields <- c("ptps", "swe", "aesc", "neghs", "liqw", "raim", "psfall", "prain")
    states <- states[!sub("_[0-9]+$", "", names(states)) %in% snow_fields]
  }
  states <- label_report_states(states, run$zone_names)

  # Reuse the saved local flow whenever there is just one UH, including a
  # shared UH across several SAC zones. With multiple UHs, route the saved
  # TCI using the same timing option as the winning simulation.
  if (length(run$uh_zone_names) == 1L) {
    states[[paste0("flow_", run$uh_zone_names)]] <- run$sacsnow_sf
  } else {
    flows <- nwsrfsr::uh(run$dt_hours, run$sacsnow_tci, run$pars, sum_zones = FALSE,
                         start_of_timestep = replay$settings$shift_sf, return_inst = TRUE)
    states[paste0("flow_", colnames(flows))] <- as.data.frame(flows)
  }
  states
}

# One LAG-K call provides both the routing states and the per-reach flows.
# These flows are taken before any downstream channel loss or consumptive use.
prepare_routed_diagnostics <- function(replay) {
  run <- replay$run
  if (!isTRUE(run$upflow_logic)) return(NULL)

  reaches <- run$upflow_names
  states <- nwsrfsr::lagk(run$dt_hours, run$upflow[reaches], run$pars, return_states = TRUE)
  flows <- states[paste0("routed_", seq_along(reaches))]
  # The saved total may differ by floating-point roundoff in summation.
  if (!isTRUE(all.equal(rowSums(flows), run$lagk_route, tolerance = 1e-12))) {
    stop("Routed flows do not sum to the winning LAG-K total for reaches ",
         paste(reaches, collapse = ", "), call. = FALSE)
  }
  names(flows) <- reaches
  list(flow = cbind(states[c("year", "month", "day", "hour")], flows),
       states = label_report_states(states, reaches))
}

# Reconstruct the daily CONSUSE states that nwsrfsr 1.1.1 does not retain.
# Return the complete pre-CU dates with the existing variable-by-zone columns.
# The replayed daily and instantaneous outlet tables are left intact.
prepare_consuse_diagnostics <- function(replay) {
  run <- replay$run
  if (!isTRUE(run$consuse_logic)) return(NULL)

  # Start upstream of CONSUSE with the saved component flows. Channel losses
  # belong on this intermediate series before it is aggregated to daily flow.
  flow <- run$sacsnow_sf
  if (isTRUE(run$upflow_logic)) flow <- flow + run$lagk_route
  if (isTRUE(run$chanloss_logic)) {
    flow <- nwsrfsr::chanloss(flow, run$forcings[1L], run$dt_hours, run$pars)
  }
  daily <- nwsrfsr::sim_to_daily(flow, ts = replay$grid, obs = FALSE, spinup_years = 0L)
  day_cols <- c("year", "month", "day")
  states <- daily[day_cols]
  keys <- make_date_key(states)

  # The model grid uses whole hours. Moving timestamps back one hour moves
  # midnight PET to the preceding date. The package appends the final PET
  # sample again at its original timestamp before keeping complete flow days.
  grid <- replay$grid
  grid_day <- as.Date(sprintf("%04d-%02d-%02d", grid$year, grid$month, grid$day))
  pet_day <- c(grid_day - (grid$hour == 0L), tail(grid_day, 1L))
  keep_pet <- pet_day %in% daily$date
  pet_groups <- factor(pet_day[keep_pet], levels = daily$date)

  # The public crop coefficient table identifies the CU zones that ran.
  # Each zone receives the same pre-CU outlet and its own adjusted PET.
  zones <- setdiff(names(run$consuse_peadj_table), "month")
  pars <- run$pars
  by_zone <- lapply(zones, function(zone) {
    pet <- run$forcings[[zone]]$pet_mm
    pet <- c(pet, tail(pet, 1L))
    daily_pet <- as.numeric(tapply(pet[keep_pet], pet_groups, sum))
    valid <- !is.na(daily_pet) & !is.na(daily$sim_cfs)
    input <- cbind(daily[valid, day_cols, drop = FALSE],
                   pet = daily_pet[valid], flow = daily$sim_cfs[valid])
    zone_pars <- pars[pars$zone == zone &
                       (pars$type == "consuse" | (pars$type == "sac" & pars$name == "peadj")), ,
                     drop = FALSE]
    zone_states <- nwsrfsr::consuse(input, zone_pars, cfs = TRUE)
    zone_states[match(keys, make_date_key(zone_states)), setdiff(names(zone_states), day_cols),
                drop = FALSE]
  })

  # Preserve the existing order: all zones for qnat, then all zones for qadj,
  # and so on. A day omitted from a zone's calculation stays missing for it.
  for (variable in names(by_zone[[1L]])) {
    for (i in seq_along(zones)) {
      states[[paste0(variable, "_", zones[i])]] <- by_zone[[i]][[variable]]
    }
  }
  states
}

# Native lookup tables ---------------------------------------------------------

# Invert the three-parameter snow curve for the 11 We/Ai fractions used in
# the ADC CSV. Coefficients are ordered a, b, c for one SNOW-17 zone.
inverse_adc_table <- function(coefficients) {
  water_fraction <- seq(0, 1, by = 0.1)
  snow_area <- numeric(length(water_fraction))
  step <- 0.0001
  scale <- 1 / step
  area <- water <- 1 + step

  # Walk down the curve once and reuse the current area at the next target.
  # Compare at the legacy step precision and stop at the 5% area floor.
  for (i in rev(seq_along(water_fraction))) {
    while (as.integer(water * scale) > as.integer(water_fraction[i] * scale) &&
           as.integer(area * scale) > as.integer(0.05 * scale)) {
      area <- area - step
      water <- coefficients[1L] * area^coefficients[2L] +
        (1 - coefficients[1L]) * area^coefficients[3L]
    }
    snow_area[i] <- area
  }
  data.frame(We_Ai = water_fraction, As = snow_area)
}

# Return one reach's lookup columns from its winning LAG-K parameters.
# Discharge is in cfs and lag and K are in hours, independent of model timestep.
lagk_report_table <- function(pars, reach) {
  values <- setNames(pars$value, pars$name)
  fraction <- seq(0, 1, by = 0.1)
  discharge <- values[["lagk_qmin"]] + fraction * (values[["lagk_qmax"]] - values[["lagk_qmin"]])
  table <- data.frame(Q = discharge)

  # Evaluate each quadratic in normalized discharge. Clamp its result before
  # scaling it to the reach's configured limits in hours.
  for (kind in c("lag", "k")) {
    curve <- values[paste0(kind, "tbl_", letters[1:4])]
    entry <- curve[1L] * (fraction - curve[4L])^2 + curve[2L] * fraction + curve[3L]
    lower <- values[[paste0("lagk_", kind, "min")]]
    upper <- values[[paste0("lagk_", kind, "max")]]
    table[[kind]] <- ifelse(entry <= 0, lower,
                            ifelse(entry >= 1, upper, lower + entry * (upper - lower)))
  }
  names(table) <- paste0(reach, "_", names(table))
  table
}

# Recompute monthly factors from the original local-zone forcing using the
# winning parameters and requested selection. Return NULL when none apply.
prepare_forcing_factors <- function(run, selection) {
  adjustments <- effective_forcing_adjustments(run, selection)
  if (!length(adjustments)) return(NULL)

  # Keep the model's runoff-zone order, including any zones that also run CU.
  forcing <- run$forcing_raw[run$zone_names]
  if (isTRUE(run$area_elev_logic)) {
    # RSnwElev derives precipitation type before monthly adjustments. It
    # remains part of the model even when monthly factors are disabled.
    forcing <- nwsrfsr::rsnwelev(forcing, run$pars, run$area_elev)
  }
  factors <- nwsrfsr::fa_adj_nwrfc(run$dt_hours, forcing, run$pars, adjust = adjustments)

  # Keep all four columns at the existing four-decimal precision. The package
  # returns neutral factors for disabled adjustments: 0 for additive MAT
  # and 1 for multiplicative MAP, PET and PTPS.
  table <- data.frame(month = seq_len(12L))
  for (type in RUN_FORCING_TYPES) {
    table[[paste0(type, "_fac")]] <- round(factors[[paste0(type, "_adj")]], 4L)
  }
  table
}

# Return the active native tables keyed by output filename for one replay.
# The caller can write these directly alongside the split time-series tables.
prepare_native_report_tables <- function(replay) {
  run <- replay$run
  pars <- run$pars
  tables <- list()

  if (isTRUE(run$localflow_logic)) {
    # The package returns the winning UH ordinates at run$dt_hours by default.
    # Key files by UH ID so shared UHs appear once at their actual timestep.
    ordinates <- nwsrfsr::uh_ordinates(run)
    for (zone in run$uh_zone_names) {
      filename <- sprintf("uh_%dhr_%s.csv", run$dt_hours, zone)
      tables[[filename]] <- data.frame(y = ordinates[[zone]])
    }
    # Assigning NULL leaves the filename absent when no monthly factors apply.
    tables[["fa_factors.csv"]] <- prepare_forcing_factors(run, replay$settings$forcing_adj)
  }

  if (isTRUE(run$snow17_logic)) {
    for (zone in run$zone_names) {
      snow <- pars[pars$type == "snow" & pars$zone == zone, , drop = FALSE]
      # Read coefficients by name so their CSV row order cannot change the curve.
      coefficients <- snow$value[match(c("adc_a", "adc_b", "adc_c"), snow$name)]
      tables[[sprintf("adc_%s.csv", zone)]] <- inverse_adc_table(coefficients)
    }
  }

  if (isTRUE(run$upflow_logic)) {
    routing <- pars[pars$type == "lagk", , drop = FALSE]
    # Each reach contributes Q, lag and K columns in the model's reach order.
    by_reach <- lapply(run$upflow_names, function(reach) {
      lagk_report_table(routing[routing$zone == reach, , drop = FALSE], reach)
    })
    tables[["lagk_tables.csv"]] <- do.call(cbind, by_reach)
  }
  tables
}

# Name and split a complete diagnostic table for export. Absent components
# contribute no files. NULL fold keys denote a period-of-record replay,
# while an empty match for an active CV table still produces a CSV header.
split_report_table <- function(table, filenames, validation_keys, time_cols) {
  if (is.null(table)) return(list())
  if (is.null(validation_keys)) return(setNames(list(table), filenames[1L]))

  in_validation <- make_date_key(table, time_cols) %in% validation_keys
  setNames(list(table[!in_validation, , drop = FALSE], table[in_validation, , drop = FALSE]),
           filenames)
}

# Prepare all CSVs before the caller writes anything for this run. Component
# calculations use the entire record, including warmup and withheld dates.
prepare_replay_reports <- function(replay) {
  local <- prepare_local_diagnostics(replay)
  routed <- prepare_routed_diagnostics(replay)
  consuse <- prepare_consuse_diagnostics(replay)
  native <- prepare_native_report_tables(replay)

  # Split on the keys in each table. Routing and local states use timestamps;
  # CONSUSE uses daily dates from its own pre-diversion aggregation.
  filenames <- run_output_filenames(replay$dt_hours)
  split_daily <- function(table, filenames) {
    split_report_table(table, filenames, replay$fold_keys$daily, c("year", "month", "day"))
  }
  split_inst <- function(table, filenames) {
    split_report_table(table, filenames, replay$fold_keys$inst, names(replay$grid))
  }
  c(
    split_daily(replay$daily, c("optimal_daily.csv", "validation_daily.csv")),
    split_inst(replay$instantaneous, filenames[c("optimal_inst", "validation_inst")]),
    split_inst(local, filenames[c("optimal_states", "validation_states")]),
    split_inst(routed$flow, c("optimal_routed_flow.csv", "validation_routed_flow.csv")),
    split_inst(routed$states, c("optimal_routed_states.csv", "validation_routed_states.csv")),
    split_daily(consuse, c("optimal_consuse_states.csv", "validation_consuse_states.csv")),
    native
  )
}

# The performance plots need paired flows and dates. Use the full replay's
# warmup mask for both periods so withholding a fold never restarts spin-up.
report_plot_pairs <- function(replay, validation = FALSE) {
  daily <- replay$daily
  mask <- replay$masks$daily
  keep <- mask$eligible & mask$validation == validation &
    is.finite(daily$flow_cfs) & is.finite(daily$sim_flow_cfs)
  daily[keep, , drop = FALSE]
}
