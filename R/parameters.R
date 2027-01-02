# Parameter tables for model initialization, candidate updates, and export.

check_parameter_columns <- function(table, columns, file) {
  if (!is.data.frame(table) || anyDuplicated(names(table)) ||
      !all(columns %in% names(table))) {
    stop(file, " must have unique columns including ", paste(columns, collapse = ", "),
         call. = FALSE)
  }
}

parameter_numbers <- function(values) {
  if (is.numeric(values)) return(values)  # Preserve the precision of numeric inputs.
  # Keep failed conversions as NA so validation can name the affected rows.
  suppressWarnings(as.numeric(as.character(values)))
}

# Build the row indices once. Zone 1 defaults to the first non-CU SAC zone
# in the existing sorted zone order. Callers can supply the actual source zone.
build_parameter_map <- function(defaults, limits, zone1_name = NULL) {
  check_parameter_columns(defaults, c("name", "type", "zone", "value"), "pars_default.csv")
  check_parameter_columns(limits, c("name", "zone", "lower", "upper"), "pars_limits.csv")
  if (!nrow(defaults)) stop("pars_default.csv must contain parameters", call. = FALSE)

  defaults <- as.data.frame(defaults)
  limits <- as.data.frame(limits)
  for (column in c("name", "type", "zone")) {
    defaults[[column]] <- as.character(defaults[[column]])  # Use labels for matching factors.
    bad <- which(is.na(defaults[[column]]) | !nzchar(trimws(defaults[[column]])))
    if (length(bad)) {
      stop("Missing ", column, " in pars_default.csv row(s) ", paste(bad, collapse = ", "),
           call. = FALSE)
    }
  }
  # Defaults store the name and zone separately. The limits file and
  # nwsrfsr::update_pars() use the combined identifier.
  defaults$p_name <- paste0(defaults$name, "_", defaults$zone)
  duplicates <- unique(defaults$p_name[duplicated(defaults$p_name)])
  if (length(duplicates)) {
    stop("Duplicate parameters in pars_default.csv: ", paste(duplicates, collapse = ", "),
         call. = FALSE)
  }

  limits$name <- as.character(limits$name)  # Already contains both the name and zone.
  limits$zone <- as.character(limits$zone)
  if (anyNA(limits$name) || any(!nzchar(trimws(limits$name)))) {
    stop("Missing parameter identifier in pars_limits.csv", call. = FALSE)
  }
  duplicates <- unique(limits$name[duplicated(limits$name)])
  if (length(duplicates)) {
    stop("Duplicate parameters in pars_limits.csv: ", paste(duplicates, collapse = ", "),
         call. = FALSE)
  }

  defaults$value <- parameter_numbers(defaults$value)
  cu_zones <- unique(defaults$zone[defaults$type == "consuse"])  # Identify CU from the table.
  inherited_rows <- source_rows <- integer(0L)  # Each CU row is paired with one source row.
  ordinates <- defaults$type == "uh" & grepl("^uh_[0-9]+$", defaults$name)  # Gamma rows stay eligible.
  monthly_sac <- defaults$type == "sac" & grepl("^peadj_(0[1-9]|1[0-2])$", defaults$name)
  # CU zones keep their own area, monthly SAC factors, and CONSUSE parameters.
  # Scalar SAC peadj follows zone 1. Ordinates and n_clmods stay as supplied.
  eligible <- which(!ordinates & !monthly_sac & defaults$type != "consuse" &
                      !defaults$name %in% c("zone_area", "n_clmods"))

  if (length(cu_zones)) {
    sac_zones <- sort(setdiff(unique(defaults$zone[defaults$type == "sac"]), cu_zones))
    if (is.null(zone1_name)) zone1_name <- sac_zones[1L]
    if (length(zone1_name) != 1L || !zone1_name %in% sac_zones) {
      stop("Invalid zone 1 source for CU zone(s) ", paste(cu_zones, collapse = ", "),
           call. = FALSE)
    }
    sources <- eligible[defaults$zone[eligible] == zone1_name]  # Same source set for every CU zone.
    for (zone in cu_zones) {
      targets <- eligible[defaults$zone[eligible] == zone]  # Inheritable rows already in this zone.
      unmatched <- targets[!defaults$name[targets] %in% defaults$name[sources]]
      if (length(unmatched)) {
        stop("No CU inheritance source in ", zone1_name, " for ",
             paste(defaults$p_name[unmatched], collapse = ", "), call. = FALSE)
      }
      target_ids <- paste0(defaults$name[sources], "_", zone, recycle0 = TRUE)
      target_rows <- match(target_ids, defaults$p_name)  # Positions in the full table.
      present <- which(!is.na(target_rows))  # Positions in the paired source and target vectors.
      bad <- present[!target_rows[present] %in% targets |
                       defaults$type[target_rows[present]] != defaults$type[sources[present]]]
      if (length(bad)) {
        stop("CU inheritance type conflict between ", target_ids[bad[1L]], " and ",
             defaults$p_name[sources[bad[1L]]], call. = FALSE)
      }
      # Older files may omit inherited CU rows. Give each missing row its CU
      # identifier before matching bounds, and retain its zone 1 source index.
      missing <- is.na(target_rows)
      if (any(missing)) {
        new_rows <- defaults[sources[missing], , drop = FALSE]  # Copy the source row metadata.
        new_rows$zone <- zone
        new_rows$p_name <- target_ids[missing]
        target_rows[missing] <- nrow(defaults) + seq_len(nrow(new_rows))  # Indices after the append.
        defaults <- rbind(defaults, new_rows)
      }
      inherited_rows <- c(inherited_rows, target_rows)
      source_rows <- c(source_rows, sources)
    }
  }
  rownames(defaults) <- NULL  # The p_name column carries row identity.

  # Match in the limits file's order so each DDS vector position lands on
  # the same parameter even when the rows in the defaults file are reordered.
  free_rows <- match(limits$name, defaults$p_name)
  if (anyNA(free_rows)) {
    stop("No pars_default.csv match for ", paste(limits$name[is.na(free_rows)], collapse = ", "),
         call. = FALSE)
  }
  # Check the separately supplied zone field against the row found by identifier.
  bad_zone <- is.na(limits$zone) | limits$zone != defaults$zone[free_rows]
  if (any(bad_zone)) {
    i <- which(bad_zone)[1L]
    stop("Zone mismatch in pars_limits.csv for ", limits$name[i], ": expected ",
         defaults$zone[free_rows[i]], ", got ", limits$zone[i], call. = FALSE)
  }
  bounded_ordinates <- limits$name[free_rows %in% which(ordinates)]
  if (length(bounded_ordinates)) {
    stop("Supplied UH ordinates cannot be bounded: ", paste(bounded_ordinates, collapse = ", "),
         ". Remove their entries from pars_limits.csv and retain them in pars_default.csv.",
         call. = FALSE)
  }
  inherited <- match(free_rows, inherited_rows)  # A hit also indexes the paired source row.
  if (any(!is.na(inherited))) {
    i <- which(!is.na(inherited))[1L]
    stop("Cannot bound inherited parameter ", limits$name[i], " in pars_limits.csv. It uses ",
         defaults$p_name[source_rows[inherited[i]]], call. = FALSE)
  }
  if (any(defaults$name[free_rows] == "n_clmods")) {
    # The model uses this bookkeeping row during initialization, then drops it.
    stop("n_clmods is a bookkeeping parameter and cannot be bounded in pars_limits.csv",
         call. = FALSE)
  }

  limits$lower <- parameter_numbers(limits$lower)
  limits$upper <- parameter_numbers(limits$upper)
  invalid <- !is.finite(limits$lower) | !is.finite(limits$upper) | limits$lower > limits$upper
  if (any(invalid)) {
    stop("Expected finite bounds with lower <= upper in pars_limits.csv for ",
         paste(limits$name[invalid], collapse = ", "), call. = FALSE)
  }

  # Replace free placeholders before copying inherited values from zone 1.
  # Halve each bound first when adding two finite bounds would overflow.
  midpoint <- (limits$lower + limits$upper) / 2
  overflow <- !is.finite(midpoint)
  midpoint[overflow] <- limits$lower[overflow] / 2 + limits$upper[overflow] / 2
  defaults$value[free_rows] <- midpoint
  defaults$value[inherited_rows] <- defaults$value[source_rows]
  invalid <- !is.finite(defaults$value)  # Check values after replacing free and CU placeholders.
  if (any(invalid)) {
    stop("Expected finite parameter values in the midpoint table for ",
         paste(defaults$p_name[invalid], collapse = ", "), call. = FALSE)
  }

  list(midpoint = defaults, limits = limits, free_rows = free_rows,
       inherited_rows = inherited_rows, source_rows = source_rows,
       update_rows = c(free_rows, inherited_rows[source_rows %in% free_rows]))  # Only send free parameters and their dependent CU rows.
}

parameter_candidate_values <- function(mapping, candidate) {
  if (!is.numeric(candidate) || !is.null(dim(candidate)) ||
      length(candidate) != nrow(mapping$limits) || any(!is.finite(candidate)) ||
      (!is.null(names(candidate)) && !identical(names(candidate), mapping$limits$name))) {
    stop("Expected one finite candidate value per parameter in pars_limits.csv order",
         call. = FALSE)
  }

  # Use the same assignment order for the update pairs and the winner table.
  # This keeps the CU values in memory and in the exported CSV in sync.
  values <- mapping$midpoint$value  # Start each candidate from the initialized values.
  values[mapping$free_rows] <- candidate  # Assign in limits order.
  values[mapping$inherited_rows] <- values[mapping$source_rows]  # Copy the newly assigned sources.
  values
}

# With no candidate, return the complete initialization table. With a DDS
# candidate, return the same layout with the fitted values for pars_optimal.csv.
parameter_table <- function(mapping, candidate = NULL) {
  table <- mapping$midpoint
  if (!is.null(candidate)) table$value <- parameter_candidate_values(mapping, candidate)
  table
}

# Positional update values in mapping$update_rows order for nwsrfsr::nwsrfs_eval().
parameter_update_values <- function(mapping, candidate) {
  unname(parameter_candidate_values(mapping, candidate)[mapping$update_rows])
}

# Free parameters come first in DDS order, followed by inherited CU rows whose zone 1 source is free.
parameter_updates <- function(mapping, candidate) {
  rows <- mapping$update_rows
  data.frame(p_name = mapping$midpoint$p_name[rows],
             value = parameter_update_values(mapping, candidate))
}
