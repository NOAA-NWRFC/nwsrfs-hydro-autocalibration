# Time series and cross-validation inputs shared by calibration and postprocessing.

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
