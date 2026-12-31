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
