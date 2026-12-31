# Load the high-level model from an explicit basin-relative run directory.
# Calibration supplies a private results stage. Replay supplies a saved winner.
# Both paths return the in-memory package run and its native timestep and grid.

run_basin_model <- function(basin_dir, run_dir, shift_sf, forcing_adj) {
  basin <- basename(basin_dir)
  if (!is.character(run_dir) || length(run_dir) != 1L || is.na(run_dir) ||
      !nzchar(run_dir) || run_dir %in% c(".", "..") || grepl("[/\\\\]", run_dir)) {
    stop("Expected an explicit run directory name for basin ", basin, call. = FALSE)
  }
  # Use the package's original input discovery and validation. Include basin
  # and run context while retaining its diagnostic about the affected input.
  tryCatch({
    run <- nwsrfsr::nwsrfs_run(autocalb_dir = basin_dir, run_dir = run_dir,
                              shift_sf = normalize_shift_sf(shift_sf),
                              forcing_adj = forcing_adj_argument(forcing_adj),
                              return_inst = TRUE)
    cu_zones <- unique(run$pars$zone[run$pars$type == "consuse"])
    if (length(cu_zones) && !isTRUE(run$consuse_logic)) {
      stop("CONSUSE is disabled for parameter zones: ", paste(cu_zones, collapse = ", "),
           call. = FALSE)
    }
    # Routing-only runs take their grid directly from the first upstream reach.
    series <- if (isTRUE(run$localflow_logic)) run$forcings else run$upflow
    grid <- series[[1L]][c("year", "month", "day", "hour")]
    list(run = run, dt_hours = normalize_dt_hours(run$dt_hours), grid = grid)
  }, error = function(e) {
    stop("Basin ", basin, ", run ", run_dir, ": ", conditionMessage(e), call. = FALSE)
  })
}

# A forcing limit is meaningful only when that type is adjusted in this run.
# RSnwElev inputs such as pxtemp and talr remain eligible when monthly PTPS
# adjustment is disabled. Classify bounds by parameter type as well as name.
# Return the mapping that DDS and winner export should use.
check_model_forcing_limits <- function(mapping, run, forcing_adj, basin) {
  table <- mapping$midpoint
  adjustments <- sub("_.*$", "", table$name)
  active <- if (isTRUE(run$localflow_logic)) forcing_adj_types(forcing_adj) else character()
  if (!isTRUE(run$snow17_logic) || !isTRUE(run$ptps_logic) || isTRUE(run$area_elev_logic)) {
    active <- setdiff(active, "ptps")
  }
  disabled <- table$type %in% c("fa", "fa_limit") & adjustments %in% RUN_FORCING_TYPES &
    !adjustments %in% active
  suppressed <- disabled[mapping$free_rows]
  if (any(suppressed)) {
    warning("Basin ", basin, ": optimization suppressed for these pars_limits.csv parameters ",
            "with --forcing_adj ", normalize_forcing_adj(forcing_adj),
            " and this model configuration: ", paste(mapping$limits$name[suppressed], collapse = ", "),
            ". Disabled adjustments use neutral coefficients and -999 monthly forcing bounds.",
            call. = FALSE)

    # Keep only optimized parameters in their original limits order.
    mapping$limits <- mapping$limits[!suppressed, , drop = FALSE]
    mapping$free_rows <- mapping$free_rows[!suppressed]
    mapping$update_rows <- c(mapping$free_rows, mapping$inherited_rows)
  }
  mapping$reported_limits <- mapping$limits

  # Match the values nwsrfsr substitutes internally for disabled adjustments.
  # Also neutralize unbounded rows so the exported forcing configuration is explicit.
  neutral <- c(scale = 1, p_redist = 0, std = 10, shift = 0)
  coefficient <- sub("^[^_]+_", "", table$name)
  rows <- which(disabled & table$type == "fa" & coefficient %in% names(neutral))
  table$value[rows] <- unname(neutral[coefficient[rows]])
  table$value[disabled & table$type == "fa_limit"] <- -999
  table$value[mapping$inherited_rows] <- table$value[mapping$source_rows]
  mapping$midpoint <- table
  mapping
}

# Initialize once inside the controller's existing .tmp_ results stage. The
# caller creates it and registers cleanup before calling this helper. The
# midpoint CSV stays private in the stage until the controller replaces it
# with the winner and publishes the completed run. Use the returned mapping
# for DDS bounds, candidate updates, and winner export. Its reported_limits
# lists only the calibration bounds used by DDS for the run settings file.
initialize_model_run <- function(basin_dir, stage_dir, mapping, shift_sf = FALSE,
                                 forcing_adj = "all") {
  basin_dir <- normalizePath(basin_dir, winslash = "/", mustWork = TRUE)
  basin <- basename(basin_dir)
  name <- basename(stage_dir)
  stage <- normalizePath(stage_dir, winslash = "/", mustWork = FALSE)
  if (!dir.exists(stage_dir) || !startsWith(name, ".tmp_") ||
      !identical(stage, file.path(basin_dir, name))) {
    stop("Expected an existing .tmp_ staging directory directly under basin ", basin,
         call. = FALSE)
  }
  midpoint <- parameter_table(mapping)
  path <- file.path(stage, "pars_optimal.csv")
  if (file.exists(path) || isTRUE(nzchar(Sys.readlink(path), keepNA = TRUE))) {
    stop("Basin ", basin, ": staging parameter path already exists: ", path, call. = FALSE)
  }
  write_parameters <- function(table) {
    tryCatch(write_csv_df(table, path), error = function(e) {
      stop("Basin ", basin, ": cannot write midpoint parameters to ", path, ": ",
           conditionMessage(e), call. = FALSE)
    })
  }
  write_parameters(midpoint)
  model <- run_basin_model(basin_dir, name, shift_sf, forcing_adj)
  model$mapping <- check_model_forcing_limits(mapping, model$run, forcing_adj, basin)
  neutralized <- parameter_table(model$mapping)
  changed <- which(neutralized$value != midpoint$value)
  if (length(changed)) {
    write_parameters(neutralized)
    # The simulation already used these neutral values internally. Sync the
    # stored parameters by ID so baseline updates and the CSV agree.
    rows <- match(neutralized$p_name[changed], model$run$pars$p_name)
    model$run$pars$value[rows] <- neutralized$value[changed]
  }
  model
}

# The caller reads the settings for the named winner. Replay uses only its
# saved parameters, so the basin can be replayed without calibration bounds.
reopen_model_run <- function(basin_dir, run_dir, settings) {
  expected <- normalize_dt_hours(settings$dt_hours)
  model <- run_basin_model(basin_dir, run_dir, settings$shift_sf, settings$forcing_adj)
  if (model$dt_hours != expected) {
    stop("Basin ", basename(basin_dir), ", run ", run_dir, ": saved dt_hours ", expected,
         " differs from inferred dt_hours ", model$dt_hours, call. = FALSE)
  }
  model
}
