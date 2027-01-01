# Per-run options, saved metadata, and timestep-dependent output names.
#
# New runs build metadata from the resolved controller options and model result.
# The writer appends those fields to the readable run header. Replay reads one
# run's settings file and uses its own timing, forcing selection, and timestep.
# CV analysis compares this metadata before ranking runs within a basin.

# Canonical order for forcing selections, regardless of the order entered.
RUN_FORCING_TYPES <- c("map", "mat", "pet", "ptps")
# Flags that describe active components, precipitation typing, and UH sharing.
RUN_COMPONENT_FLAGS <- c("localflow_logic", "upflow_logic", "chanloss_logic",
                         "consuse_logic", "snow17_logic", "ptps_logic",
                         "area_elev_logic", "shared_uh_logic")
# The model supplies these identifiers in the order used for its outputs.
RUN_IDENTIFIER_FIELDS <- c("zone_names", "uh_zone_names", "upflow_names")

# Option normalization --------------------------------------------------------

# The controller supplies a logical flag. Settings files carry its text form.
parse_run_flag <- function(value, key) {
  if (is.logical(value) && length(value) == 1L && !is.na(value)) return(value)
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    token <- tolower(trimws(value))
    if (token %in% c("true", "false")) return(token == "true")
  }
  stop(key, " must be TRUE or FALSE", call. = FALSE)
}

normalize_shift_sf <- function(value = FALSE) {
  parse_run_flag(value, "shift_sf")  # The default here applies to new runs.
}

split_run_setting_list <- function(value) {
  # strsplit drops the last empty token. A final comma exposes any empty item.
  trimws(strsplit(paste0(value, ","), ",", fixed = TRUE)[[1L]])
}

normalize_forcing_adj <- function(value = "all") {
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    types <- split_run_setting_list(tolower(value))
    # The two shortcuts can each appear on their own.
    if (length(types) == 1L && types %in% c("all", "none")) return(types)
    if (length(types) && all(types %in% RUN_FORCING_TYPES)) {
      # Filtering the canonical list also collapses repeated individual types.
      return(paste(RUN_FORCING_TYPES[RUN_FORCING_TYPES %in% types], collapse = ","))
    }
  }
  stop("forcing_adj must be all, none, or a comma-separated subset of map, mat, pet, ptps",
       call. = FALSE)
}

# Convert the saved selection into the logical or character argument nwsrfsr accepts.
forcing_adj_argument <- function(value = "all") {
  selection <- normalize_forcing_adj(value)
  if (selection == "all") return(TRUE)
  if (selection == "none") return(FALSE)
  split_run_setting_list(selection)
}

# Expand both shortcuts into sets for filtering and comparison.
forcing_adj_types <- function(selection) {
  argument <- forcing_adj_argument(selection)
  if (identical(argument, TRUE)) return(RUN_FORCING_TYPES)
  if (identical(argument, FALSE)) return(character())
  argument
}

# Derive the active set from the requested selection and model component flags.
# Routing-only runs have no local adjustments. Monthly PTPS adjustment applies
# to supplied precipitation typing with snow active. RSnwElev can still derive
# PTPS independently of the monthly adjustments.
effective_forcing_adjustments <- function(run, selection) {
  if (!isTRUE(run$localflow_logic)) return(character())
  adjustments <- forcing_adj_types(selection)
  if (!isTRUE(run$snow17_logic) || !isTRUE(run$ptps_logic) || isTRUE(run$area_elev_logic)) {
    adjustments <- setdiff(adjustments, "ptps")
  }
  adjustments
}

normalize_dt_hours <- function(value) {
  # These intervals are supported by the model. Saved values use whole-hour text.
  supported <- c(1L, 2L, 3L, 4L, 6L, 8L, 12L, 24L)
  if (is.character(value) && length(value) == 1L && !is.na(value) &&
      grepl("^[0-9]+$", trimws(value))) {
    value <- as.numeric(value)
  }
  if (!is.numeric(value) || length(value) != 1L || !value %in% supported) {
    stop("dt_hours must be one of ", paste(supported, collapse = ", "), call. = FALSE)
  }
  as.integer(value)  # Use the same type for model results and saved settings.
}

# Metadata for new runs --------------------------------------------------------

# Build metadata for a new calibration from the resolved controller options
# and the public result returned by nwsrfsr_run().
run_settings_from_run <- function(run, objective_function, shift_sf = FALSE, forcing_adj = "all") {
  # The objective occupies one header line and keeps its original case.
  if (!is.character(objective_function) || length(objective_function) != 1L ||
      is.na(objective_function) || !nzchar(trimws(objective_function)) ||
      grepl("[\r\n]", objective_function)) {
    stop("A new run needs a nonempty Objective Function", call. = FALSE)
  }
  objective_function <- trimws(objective_function)
  settings <- list(objective_function = objective_function, dt_hours = normalize_dt_hours(run$dt_hours),
                   shift_sf = normalize_shift_sf(shift_sf),
                   forcing_adj = normalize_forcing_adj(forcing_adj))
  # The package uses NULL for inactive snow and UH flags on routing-only runs.
  for (key in RUN_COMPONENT_FLAGS) settings[[key]] <- isTRUE(run[[key]])
  # Save the requested selection for replay and derive the active set separately.
  settings$forcing_adj_effective <- effective_forcing_adjustments(run, settings$forcing_adj)

  settings$uh_type <- if (is.null(run$uh_type)) "none" else run$uh_type  # No local UH on routing-only runs.
  # Keep identifier case and order, including shared UH and upstream reach IDs.
  for (key in RUN_IDENTIFIER_FIELDS) settings[[key]] <- as.character(run[[key]])
  # Record the installed version when creating metadata for a new run.
  settings$nwsrfsr_version <- as.character(utils::packageVersion("nwsrfsr"))
  settings
}

# Reading saved settings -------------------------------------------------------

# Parse the key/value header. The reader handles the parameter limits separately.
parse_run_settings_header <- function(lines) {
  lines <- lines[nzchar(trimws(lines))]  # Allow blank lines between header entries.
  keys <- sub(":.*$", "", lines)
  # Human-readable labels such as Objective Function map to snake_case keys.
  keys <- gsub("[[:space:]]+", "_", tolower(trimws(keys)))
  malformed <- !grepl(":", lines, fixed = TRUE) | !grepl("^[a-z][a-z0-9_-]*$", keys)
  if (any(malformed)) {
    stop("Malformed setting line: ", lines[which(malformed)[1L]], call. = FALSE)
  }
  duplicate <- unique(keys[duplicated(keys)])  # Catch duplicates across spelling case and spacing.
  if (length(duplicate)) stop("Duplicate setting: ", duplicate[1L], call. = FALSE)

  # Split once so values such as Windows drive paths keep their colons.
  values <- trimws(sub("^[^:]*:", "", lines))
  if (any(!nzchar(values))) stop("Missing value for ", keys[which(!nzchar(values))[1L]], call. = FALSE)
  stats::setNames(as.list(values), keys)
}

parse_run_identifiers <- function(value, key) {
  if (identical(value, "[]")) return(character())  # The file explicitly records an empty list.
  identifiers <- split_run_setting_list(value)
  if (any(!nzchar(identifiers)) || anyDuplicated(identifiers)) {
    stop(key, " must contain unique, nonempty identifiers", call. = FALSE)
  }
  identifiers
}

read_run_settings <- function(path) {
  lines <- readLines(path, warn = FALSE)
  # Without a limits marker, treat the whole file as the header.
  limit_marker <- match("--PARAMETER LIMITS--", toupper(trimws(lines)), nomatch = length(lines) + 1L)
  # Attach the file path to errors from either header parsing or value validation.
  parsed <- tryCatch({
    fields <- parse_run_settings_header(lines[seq_len(limit_marker - 1L)])
    # Use exact lookup so forcing_adj_effective never substitutes for forcing_adj.
    objective <- fields[["objective_function"]]
    timestep <- fields[["dt_hours"]]
    timing <- fields[["shift_sf"]]
    requested <- fields[["forcing_adj"]]
    # Missing historical values stay unknown except for the three replay defaults.
    settings <- list(
      objective_function = if (is.null(objective)) NA_character_ else objective,
      dt_hours = if (is.null(timestep)) 6L else normalize_dt_hours(timestep),
      shift_sf = if (is.null(timing)) TRUE else normalize_shift_sf(timing),  # Match legacy UH timing.
      forcing_adj = if (is.null(requested)) "all" else normalize_forcing_adj(requested)
    )
    for (key in RUN_COMPONENT_FLAGS) {
      # NA represents an unrecorded flag. FALSE represents an inactive component.
      settings[[key]] <- if (is.null(fields[[key]])) NA else parse_run_flag(fields[[key]], key)
    }
    effective <- fields[["forcing_adj_effective"]]
    # A missing effective set cannot be recovered from the requested selection alone.
    settings$forcing_adj_effective <- if (is.null(effective)) {
      NA_character_
    } else {
      tryCatch(forcing_adj_types(effective), error = function(e) {
        stop("Invalid forcing_adj_effective: ", conditionMessage(e), call. = FALSE)
      })
    }
    uh_type <- fields[["uh_type"]]  # "none" records that this run had no UH.
    if (!is.null(uh_type) && !tolower(uh_type) %in% c("none", "gamma", "ordinate")) {
      stop("uh_type must be none, gamma, or ordinate", call. = FALSE)
    }
    settings$uh_type <- if (is.null(uh_type)) NA_character_ else tolower(uh_type)
    for (key in RUN_IDENTIFIER_FIELDS) {
      settings[[key]] <- if (is.null(fields[[key]])) NA_character_ else parse_run_identifiers(fields[[key]], key)
    }
    version <- fields[["nwsrfsr_version"]]
    # Keep the file's recorded version. A historical file may have no version entry.
    settings$nwsrfsr_version <- if (is.null(version)) {
      NA_character_
    } else {
      tryCatch(as.character(package_version(version)), error = function(e) {
        stop("Invalid nwsrfsr_version: ", version, call. = FALSE)
      })
    }
    settings$header <- fields[setdiff(names(fields), names(settings))]  # Seed, run time, and other labels.
    settings$parameter_limits <- lines[seq_along(lines) > limit_marker]  # Keep the printed table as text.
    list(settings = settings, legacy_timing = is.null(timing))
  }, error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
  if (parsed$legacy_timing) warning(path, ": missing shift_sf; using TRUE for legacy timing", call. = FALSE)
  parsed$settings
}

# CV compatibility -------------------------------------------------------------

# Compare parsed settings keyed by results directory. Preserve the order of
# zone and reach identifiers because it describes the model's output layout.
# Return a diagnostic for every unknown or differing field.
cv_run_settings_issues <- function(settings_by_run) {
  fields <- c("objective_function", "dt_hours", "shift_sf", "forcing_adj_effective",
              RUN_COMPONENT_FLAGS, "uh_type", RUN_IDENTIFIER_FIELDS, "nwsrfsr_version")
  settings_by_run <- lapply(settings_by_run, function(settings) {
    # Old headers default to requested "all". Recover the effective set only
    # when recorded flags establish which adjustments the model can apply.
    flags <- c("localflow_logic", "snow17_logic", "ptps_logic", "area_elev_logic")
    effective <- settings$forcing_adj_effective
    if (anyNA(effective) && !anyNA(unlist(settings[flags]))) {
      effective <- effective_forcing_adjustments(settings, settings$forcing_adj)
    }
    if (!anyNA(effective)) effective <- RUN_FORCING_TYPES[RUN_FORCING_TYPES %in% effective]
    settings$forcing_adj_effective <- effective
    settings
  })

  issues <- lapply(fields, function(key) {
    values <- lapply(settings_by_run, `[[`, key)
    unknown <- vapply(values, anyNA, logical(1L))
    if (!any(unknown) && length(unique(values)) == 1L) return(NULL)

    # Distinguish an explicitly empty identifier/adjustment list from a
    # missing field. Show the saved values for all runs in the comparison.
    display <- vapply(values, function(value) {
      if (anyNA(value)) return("<unknown>")
      if (!length(value)) return(if (key == "forcing_adj_effective") "none" else "[]")
      paste(value, collapse = ",")
    }, character(1L))
    paste0(key, " (", if (any(unknown)) "unverified" else "conflict", "): ",
           paste(paste0(names(values), "=", display), collapse = ", "))
  })
  unlist(issues, use.names = FALSE)
}

# Writing run settings ---------------------------------------------------------

# header accepts the controller's existing newline-delimited settings message.
# Keep its labels and layout, then append model metadata above the limits table.
format_run_settings <- function(settings, header = character(), limits = NULL) {
  header <- unlist(strsplit(header, "\n", fixed = TRUE), use.names = FALSE)
  existing <- parse_run_settings_header(header)  # Normalize keys for validation only.
  metadata <- c("dt_hours", "shift_sf", "forcing_adj", "forcing_adj_effective",
                RUN_COMPONENT_FLAGS, "uh_type", RUN_IDENTIFIER_FIELDS, "nwsrfsr_version")
  # Unknown historical fields can be omitted. An explicitly empty set is known.
  metadata <- intersect(metadata, names(settings))
  known <- !vapply(settings[metadata], anyNA, logical(1L))
  metadata <- metadata[known]
  overlap <- intersect(names(existing), metadata)  # Each model field has one entry in the file.
  if (length(overlap)) stop("Duplicate setting: ", overlap[1L], call. = FALSE)
  objective <- settings[["objective_function"]]
  # Reuse the objective line in the controller header when it agrees with the metadata.
  if (!is.null(objective) && !is.na(objective)) {
    if (is.null(existing[["objective_function"]])) {
      header <- c(header, paste("Objective Function:", objective))
    } else if (!identical(existing[["objective_function"]], objective)) {
      stop("Objective Function in the header does not match the run settings", call. = FALSE)
    }
  }
  # Empty sets are explicit so they stay distinguishable from missing metadata.
  values <- vapply(metadata, function(key) {
    value <- settings[[key]]
    if (!length(value)) return(if (key == "forcing_adj_effective") "none" else "[]")
    paste(value, collapse = ",")  # Lists of adjustments and IDs each occupy one line.
  }, character(1L))
  lines <- c(header, paste0(metadata, ": ", values))
  if (!is.null(limits)) {
    # Match the controller's printed table and its zone/name sort order.
    sorted <- limits[order(limits$zone, limits$name), , drop = FALSE]
    lines <- c(lines, "", "--PARAMETER LIMITS--", utils::capture.output(print(as.matrix(sorted))))
  }
  lines
}

write_run_settings <- function(path, settings, header = character(), limits = NULL) {
  # Format and validate the content before opening the output file.
  writeLines(format_run_settings(settings, header, limits), path)
}

# Daily outputs have fixed names. Only instantaneous flow and state names use hours.
run_output_filenames <- function(dt_hours) {
  hours <- normalize_dt_hours(dt_hours)
  c(optimal_inst = sprintf("optimal_%dhr_inst.csv", hours),
    optimal_states = sprintf("optimal_states_%dhr.csv", hours),
    validation_inst = sprintf("validation_%dhr_inst.csv", hours),
    validation_states = sprintf("validation_states_%dhr.csv", hours))
}
