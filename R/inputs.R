# Time series and cross-validation inputs shared by calibration and postprocessing.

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
