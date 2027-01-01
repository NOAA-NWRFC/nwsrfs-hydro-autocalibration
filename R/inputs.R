# Time series and cross-validation inputs shared by calibration and postprocessing.

WARMUP_DAYS <- 365L

# Clean one observed outlet series before alignment. The hour column identifies
# instantaneous data. Retained rows carry all their original metadata and stay
# in file order. The path identifies the source in diagnostics.
clean_observed_outlet <- function(observations, basin, path) {
  if (is.null(observations)) return(NULL)  # Instantaneous observations are optional.
  required <- c("year", "month", "day", "flow_cfs")
  if (!is.data.frame(observations) || !all(required %in% names(observations))) {
    stop("Expected year, month, day and flow_cfs for basin ", basin, " in ", path,
         call. = FALSE)
  }
  flow <- observations$flow_cfs
  # Base R reads an entirely missing CSV column as logical.
  if (!is.numeric(flow) && !(is.logical(flow) && all(is.na(flow)))) {
    stop("Expected numeric flow_cfs for basin ", basin, " in ", path, call. = FALSE)
  }
  if (!nrow(observations)) return(observations)

  # Use readable keys so duplicate selection and warning examples name the
  # same dates. Include the hour only for instantaneous records.
  keys <- sprintf("%04d-%02d-%02d", observations$year, observations$month, observations$day)
  if ("hour" %in% names(observations)) {
    keys <- paste0(keys, sprintf(" %02d:00", observations$hour))
  }
  negative <- !is.na(flow) & flow < 0
  duplicate <- duplicated(keys)
  if (!any(negative | duplicate)) return(observations)

  # A negative value must be missing before choosing which duplicate to keep.
  # Use a strict comparison with zero so an observed zero remains eligible.
  flow[negative] <- NA
  kept <- which(!duplicate)  # The first row provides the metadata for all-missing keys.
  conflicts <- list()
  if (any(duplicate)) {
    valid <- which(!is.na(flow))
    preferred <- valid[match(keys[kept], keys[valid])]
    has_value <- !is.na(preferred)
    kept[has_value] <- preferred[has_value]  # Match chooses the first valid row in file order.
    kept <- sort(kept)  # A later valid row can follow another key's retained row.

    # Inspect only valid values at duplicate keys. Repeated copies of a value
    # are harmless, even when other columns in the duplicate rows differ.
    duplicate_valid <- valid[keys[valid] %in% keys[duplicate]]
    values_by_key <- lapply(split(flow[duplicate_valid], keys[duplicate_valid]), unique)
    conflicts <- values_by_key[lengths(values_by_key) > 1L]
  }

  # Summarize the entire file in one warning and bound the number of example keys.
  affected <- utils::head(unique(keys[negative | duplicate]), 3L)
  conflict_examples <- utils::head(conflicts, 3L)
  conflict_detail <- if (length(conflict_examples)) {
    values <- vapply(conflict_examples, function(x) paste(x, collapse = ", "), character(1L))
    paste0(". Conflicting valid flows (cfs), examples: ",
           paste(paste0(names(values), " [", values, "]"), collapse = "; "))
  } else {
    ""
  }
  warning("Observed outlet flows for basin ", basin, " in ", path,
          ": negative flows converted to NA: ", sum(negative),
          "; duplicate rows removed: ", sum(duplicate),
          "; conflicting keys: ", length(conflicts),
          ". Affected key examples: ", paste(affected, collapse = ", "),
          conflict_detail, call. = FALSE)

  observations$flow_cfs <- flow
  observations[kept, , drop = FALSE]
}

read_basin_series <- function(basin_dir, zones) {
  forcing <- lapply(zones, function(z) {
    read_csv_df(file.path(basin_dir, paste0("forcing_por_", z, ".csv")))
  })
  names(forcing) <- zones

  paths <- sort(list.files(basin_dir, pattern = "^upflow_.*\\.csv$", full.names = TRUE))
  upflow <- NULL
  if (length(paths)) {
    upflow <- lapply(paths, read_csv_df)
    names(upflow) <- sub("^upflow_(.*)\\.csv$", "\\1", basename(paths))
  }

  # The routing-only model needs timestamps for CHANLOSS and flow aggregation.
  # Use the first upstream reach instead of requiring a dummy forcing file.
  time_cols <- c("year", "month", "day", "hour")
  if (!length(zones)) {
    if (is.null(upflow)) stop("No upstream flow files for routing reach in ", basin_dir, call. = FALSE)
    forcing <- list(upflow[[1L]][time_cols])
  }
  grid <- forcing[[1L]][time_cols]

  # The current low-level LAG-K call uses row positions. Keep the inputs
  # intact and guard against mismatched rows until nwsrfs_run handles this.
  for (reach in names(upflow)) {
    uf <- upflow[[reach]]
    if (!identical(make_date_key(uf, time_cols), make_date_key(grid, time_cols))) {
      stop("Upstream timestamps do not match the simulation grid for ", reach, call. = FALSE)
    }
    if (!is.numeric(uf$flow_cfs) || any(!is.finite(uf$flow_cfs))) {
      stop("Missing or invalid upstream flow_cfs for ", reach, call. = FALSE)
    }
  }
  list(forcing = forcing, upflow = upflow, grid = grid)
}

# A fold with multiple definitions must withhold the same observations in
# every zone. Only the timestamp columns participate, regardless of format.
read_cv_fold <- function(basin_dir, fold, grid) {
  if (is.na(fold) || fold < 1L) stop("Expected a positive CV fold number", call. = FALSE)
  paths <- list.files(
    basin_dir, full.names = TRUE,
    pattern = paste0("^(validation_cv_", fold, "|forcing_validation_cv_", fold, "_.+)\\.csv$")
  )
  if (!length(paths)) {
    stop("Missing validation_cv_", fold, ".csv or forcing_validation_cv_", fold,
         "_<zone>.csv in ", basin_dir, call. = FALSE)
  }

  cols <- c("year", "month", "day", "hour")
  grid_keys <- make_date_key(grid, cols)
  reference <- NULL
  for (path in paths) {
    df <- read_csv_df(path)
    if (!nrow(df) || !all(cols %in% names(df))) {
      stop("Expected validation rows with year,month,day,hour in ", path, call. = FALSE)
    }
    whole_numbers <- vapply(df[cols], function(x) {
      is.numeric(x) && all(is.finite(x)) && all(x == trunc(x))
    }, logical(1L))
    if (!all(whole_numbers) || any(!df$hour %in% 0:23) ||
        any(!df$day %in% 1:31) || any(!df$month %in% 1:12)) {
      stop("Invalid validation timestamp in ", path, call. = FALSE)
    }
    keys <- make_date_key(df, cols)
    if (any(!keys %in% grid_keys)) {
      stop("Validation timestamp outside the simulation grid in ", path, call. = FALSE)
    }
    if (is.null(reference)) {
      reference <- list(inst = unique(keys), daily = unique(make_date_key(df)))
    } else if (!setequal(reference$inst, keys)) {
      stop("Conflicting validation timestamps in ", paths[1L], " and ", path, call. = FALSE)
    }
  }
  reference
}

# Align one observation series to model rows. The indices refer to the cleaned
# input table, so callers can recover flow and metadata without joining again.
# Calibration eligibility and validation membership are independent of coverage.
outlet_scoring_mask <- function(keys, columns, observations, eligible, fold_keys) {
  obs_index <- rep(NA_integer_, length(keys))
  observed <- rep(FALSE, length(keys))
  if (!is.null(observations)) {
    obs_index <- match(keys, make_date_key(observations, columns))
    observed <- is.finite(observations$flow_cfs[obs_index])
  }
  validation <- keys %in% fold_keys
  list(obs_index = obs_index, observed = observed, eligible = eligible,
       validation = validation, calibration = eligible & !validation)
}

# Prepare masks on the full run. Supply daily_dates from sim_to_daily() with
# spinup_years = 0L, cleaned outlet tables, and optionally the keys returned
# by read_cv_fold(). Pass obj_fun for calibration coverage checks.
#
# The complete outlet dates also describe the CU input calendar for regular
# instantaneous runs. Callers with a different CU input calendar can supply
# its complete input dates explicitly as cu_input_dates.
derive_scoring_masks <- function(grid, dt_hours, daily_dates, components,
                                 obs_daily = NULL, obs_inst = NULL, fold_keys = NULL,
                                 obj_fun = NULL, cu_input_dates = daily_dates) {
  day_cols <- c("year", "month", "day")
  inst_cols <- c(day_cols, "hour")
  if (length(dt_hours) != 1L || !dt_hours %in% c(1L, 2L, 3L, 4L, 6L, 8L, 12L, 24L)) {
    stop("Expected a supported model timestep in hours", call. = FALSE)
  }
  if (!nrow(grid) || !all(inst_cols %in% names(grid))) {
    stop("Expected the full instantaneous model grid with year, month, day and hour",
         call. = FALSE)
  }
  dates <- as.Date(sprintf("%04d-%02d-%02d", grid$year, grid$month, grid$day),
                   format = "%Y-%m-%d")
  # Use elapsed hours on a UTC calendar so leap days and year boundaries leave
  # the fixed 365-day exclusion unchanged. Regular spacing also rejects overlaps.
  grid_hours <- as.numeric(dates) * 24 + grid$hour
  if (anyNA(grid_hours) || any(!grid$hour %in% 0:23) || any(diff(grid_hours) != dt_hours)) {
    stop("Expected a complete instantaneous model grid at dt_hours spacing", call. = FALSE)
  }
  daily_start <- match(daily_dates, dates)
  if (!inherits(daily_dates, "Date") || anyNA(daily_start) || is.unsorted(daily_start, strictly = TRUE)) {
    stop("Expected ordered complete daily model dates on the instantaneous grid", call. = FALSE)
  }

  # SAC-SMA and routing-only configurations share the same elapsed-time cutoff.
  warmup_steps <- WARMUP_DAYS * (24L %/% dt_hours)
  cutoff <- grid_hours[1L] + warmup_steps * dt_hours
  if (isTRUE(components$consuse_logic)) {
    if (!inherits(cu_input_dates, "Date") || any(!cu_input_dates %in% dates) ||
        is.unsorted(cu_input_dates, strictly = TRUE)) {
      stop("Expected ordered complete CU input dates on the instantaneous grid", call. = FALSE)
    }
    # CU starts with the first complete input day, which can follow a partial
    # first day of the instantaneous grid. Take the union of both warmup periods.
    cu_cutoff <- if (length(cu_input_dates) < WARMUP_DAYS) Inf else
      (as.numeric(cu_input_dates[WARMUP_DAYS]) + 1) * 24
    cutoff <- max(cutoff, cu_cutoff)
  }

  inst_eligible <- grid_hours >= cutoff
  # The package already chose complete days. Compare the start of each day
  # with the cutoff and leave every daily and instantaneous row in the result.
  inst <- outlet_scoring_mask(make_date_key(grid, inst_cols), inst_cols, obs_inst,
                              inst_eligible, fold_keys$inst)
  daily <- outlet_scoring_mask(make_date_key(grid)[daily_start], day_cols, obs_daily,
                               inst_eligible[daily_start], fold_keys$daily)
  daily$start_index <- daily_start  # Instantaneous row at the start of each complete day.

  if (!is.null(obj_fun)) {
    # Use the same calibration mask and finite observation counts for preflight
    # as callers will use for scoring. NULL components can have no observations.
    active <- c(daily = !grepl("^NULL_", obj_fun), instantaneous = !grepl("_NULL$", obj_fun))
    masks <- list(daily = daily, instantaneous = inst)
    for (series in names(active)[active]) {
      mask <- masks[[series]]
      count <- sum(mask$calibration & mask$observed)
      if (count < 2L) {
        stop("Insufficient post-warmup ", series, " observations (", count,
             ") in the calibration period after the ", WARMUP_DAYS, "-day warmup",
             call. = FALSE)
      }
    }
  }
  list(first_eligible_step = match(TRUE, inst_eligible), instantaneous = inst, daily = daily)
}

# Recover the full grid from POR output or the two instantaneous CV exports.
# Return eligible timestamp and date keys for filtering diagnostic tables.
recover_cv_scoring_grid <- function(optimal, dt_hours, components, validation = NULL) {
  columns <- c("year", "month", "day", "hour")
  has_timestamps <- function(table) all(columns %in% names(table))
  if (!has_timestamps(optimal) || (!is.null(validation) && !has_timestamps(validation))) {
    stop("Expected year, month, day and hour in instantaneous exports", call. = FALSE)
  }
  grid <- optimal[columns]
  if (!is.null(validation)) grid <- rbind(grid, validation[columns])
  whole_numbers <- vapply(grid, function(x) {
    is.numeric(x) && all(is.finite(x)) && all(x == trunc(x))
  }, logical(1L))
  if (!nrow(grid) || !all(whole_numbers) || any(!grid$hour %in% 0:23)) {
    stop("Expected nonempty instantaneous timestamps with valid whole hours", call. = FALSE)
  }

  # Keep every timestamp, including rows with missing observations. Sorting
  # reunites the periods, but duplicates must surface as overlaps.
  keys <- make_date_key(grid, columns)
  if (anyDuplicated(keys)) stop("Duplicate or overlapping instantaneous timestamps", call. = FALSE)
  ordered <- order(keys)
  grid <- grid[ordered, , drop = FALSE]

  # Ask the same public aggregator used by postprocessing for the complete
  # daily windows. Constant flows isolate the calendar from flow coverage.
  # The aggregator checks regular spacing, and the shared masks verify that
  # this spacing matches the saved timestep and apply SAC/CU warmup.
  daily <- nwsrfsr::sim_to_daily(numeric(nrow(grid)), obs = FALSE, ts = grid, spinup_years = 0L)
  masks <- derive_scoring_masks(grid, dt_hours, daily$date, components)
  list(inst = keys[ordered][masks$instantaneous$eligible],
       daily = make_date_key(daily)[masks$daily$eligible])
}
