cat("\n=== test-parameters.R ===\n")

read_test_parameters <- function(parent, collection, basin) {
  path <- copy_basin_inputs(REPO_ROOT, collection, basin, parent)
  list(defaults = read_csv_df(file.path(path, "pars_default.csv")),
       limits = read_csv_df(file.path(path, "pars_limits.csv")))
}

test_that("SAKW1 uses every midpoint and preserves the seeded draw in limits order", {
  tmp <- tempfile("sakw1_parameters_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  inputs <- read_test_parameters(tmp, "2zone", "SAKW1")
  defaults <- inputs$defaults
  limits <- inputs$limits
  ids <- paste0(defaults$name, "_", defaults$zone)
  free <- match(limits$name, ids)
  fixed <- setdiff(seq_along(ids), free)
  map <- build_parameter_map(defaults, limits)
  midpoint <- parameter_table(map)

  expect_identical(midpoint$p_name, ids)
  expect_identical(map$limits, limits)
  expect_identical(midpoint$value[fixed], defaults$value[fixed])
  expect_identical(midpoint$value[free], (limits$lower + limits$upper) / 2)
  expect_identical(midpoint$value[midpoint$name == "pxtemp"], c(1.5, 1.5))
  expect_equal(midpoint$value[midpoint$name == "talr"], c(0.6, 0.6))
  for (placeholder in c(-99, -9999, NA_real_, Inf)) {
    altered <- defaults
    altered$value[free] <- placeholder
    expect_identical(parameter_table(build_parameter_map(altered, limits)), midpoint)
  }
  altered$value[free] <- limits$lower
  expect_identical(parameter_table(build_parameter_map(altered, limits)), midpoint)

  # Recreate the unchanged master draw without running calibration or scoring.
  set.seed(42, kind = "L'Ecuyer-CMRG")
  legacy_draw <- stats::runif(nrow(limits), min = limits$lower, max = limits$upper)
  set.seed(42, kind = "L'Ecuyer-CMRG")
  reversed <- rev(seq_len(nrow(defaults)))
  remapped <- build_parameter_map(defaults[reversed, ], limits)
  candidate <- stats::runif(nrow(remapped$limits), min = remapped$limits$lower,
                            max = remapped$limits$upper)
  updates <- parameter_updates(remapped, stats::setNames(candidate, limits$name))
  expect_identical(updates$p_name, limits$name)
  expect_identical(updates$value, legacy_draw)
  expect_identical(parameter_table(remapped, candidate)$value[
    match(limits$name, remapped$midpoint$p_name)], legacy_draw)
})

test_that("Parameter mapping reports malformed identifiers, defaults, bounds, and candidates", {
  defaults <- data.frame(name = c("a", "b", "n_clmods"), type = c("sac", "sac", "chanloss"),
                         zone = c("Z-1", "Z-1", "Z"), value = c(-99, 5, 12))
  limits <- data.frame(name = "a_Z-1", zone = "Z-1", lower = 1, upper = 3)
  expect_error(build_parameter_map(defaults[-4L], limits), "pars_default.csv.*value")
  expect_error(build_parameter_map(defaults, limits[-4L]), "pars_limits.csv.*upper")
  expect_error(build_parameter_map(rbind(defaults, defaults[1L, ]), limits),
               "Duplicate.*a_Z-1")
  expect_error(build_parameter_map(defaults, rbind(limits, limits)), "Duplicate.*a_Z-1")
  expect_error(build_parameter_map(defaults, transform(limits, name = "")), "Missing.*identifier")
  expect_error(build_parameter_map(defaults, transform(limits, name = "x_Z-1")),
               "No pars_default.csv match.*x_Z-1")
  for (invalid_zone in c(NA_character_, "", "OTHER")) {
    expect_error(build_parameter_map(defaults, transform(limits, zone = invalid_zone)),
                 "Zone mismatch.*a_Z-1.*Z-1")
  }
  expect_error(build_parameter_map(transform(defaults, zone = c("", "Z-1", "Z")), limits),
               "Missing zone.*row.*1")
  for (invalid_lower in c("Inf", "NaN", NA_character_, "oops", "4")) {
    expect_error(build_parameter_map(defaults, transform(limits, lower = invalid_lower)),
                 "finite bounds.*a_Z-1")
  }
  expect_error(build_parameter_map(defaults, transform(limits, upper = Inf)),
               "finite bounds.*a_Z-1")
  expect_error(build_parameter_map(transform(defaults, value = c(NA, Inf, 12)), limits),
               "midpoint table.*b_Z-1")
  expect_error(build_parameter_map(defaults, transform(limits, name = "n_clmods_Z", zone = "Z")),
               "n_clmods.*bookkeeping")

  map <- build_parameter_map(defaults, transform(limits, lower = 3))
  expect_identical(parameter_table(map)$value, c(3, 5, 12))
  expect_identical(parameter_updates(map, 3), data.frame(p_name = "a_Z-1", value = 3))
  expect_identical(parameter_update_values(map, 3), 3)
  expect_true(is.null(names(parameter_update_values(map, c("a_Z-1" = 3)))))
  for (candidate in list(c(a = 3), c(2, 3), NA_real_, Inf, "3", matrix(3))) {
    expect_error(parameter_updates(map, candidate), "finite candidate.*pars_limits.csv order")
    expect_error(parameter_update_values(map, candidate), "finite candidate.*pars_limits.csv order")
  }
  max_value <- .Machine$double.xmax
  map <- build_parameter_map(defaults, transform(limits, lower = max_value, upper = max_value))
  expect_identical(parameter_table(map)$value[1L], max_value)
  fixed <- build_parameter_map(defaults, limits[FALSE, ])
  expect_identical(parameter_table(fixed)$value, defaults$value)
  expect_identical(parameter_updates(fixed, numeric()), data.frame(p_name = character(), value = numeric()))
  expect_identical(parameter_update_values(fixed, numeric()), numeric())
})

test_that("SFLN2 inherits zone 1 values and exports independent CU parameters", {
  tmp <- tempfile("sfln2_parameters_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  inputs <- read_test_parameters(tmp, "2zone", "SFLN2")
  defaults <- inputs$defaults
  limits <- inputs$limits
  ids <- paste0(defaults$name, "_", defaults$zone)
  source <- "uztwm_SFLN2-1"
  target <- "uztwm_SFLN2-CU"
  cu_free <- c("irr_eff_SFLN2-CU", "rf_accum_rate_SFLN2-CU")
  cu_fixed <- c("zone_area_SFLN2-CU", paste0(sprintf("peadj_%02d", 1:12), "_SFLN2-CU"),
                ids[defaults$type == "consuse" & !ids %in% cu_free])
  defaults$value[match(c("peadj_SFLN2-1", "peadj_SFLN2-CU"), ids)] <- c(1.1, 9)

  map <- build_parameter_map(defaults, limits)
  midpoint <- parameter_table(map)
  mid_values <- stats::setNames(midpoint$value, midpoint$p_name)
  expect_identical(unname(mid_values[c(source, target)]), c(128.5, 128.5))
  expect_identical(unname(mid_values[c("peadj_SFLN2-1", "peadj_SFLN2-CU")]), c(1.1, 1.1))
  expect_identical(unname(mid_values[cu_fixed]), defaults$value[match(cu_fixed, ids)])
  expect_equal(unname(mid_values[cu_free]), c(0.55, 0.15))

  candidate <- stats::setNames(limits$lower + 0.6 * (limits$upper - limits$lower), limits$name)
  updates <- parameter_updates(map, candidate)
  winner <- parameter_table(map, candidate)
  expect_identical(names(updates), c("p_name", "value"))
  expect_identical(anyDuplicated(updates$p_name), 0L)
  expect_identical(head(updates$p_name, nrow(limits)), limits$name)
  free_inherited <- map$inherited_rows[map$source_rows %in% map$free_rows]
  expect_identical(updates$p_name[-seq_len(nrow(limits))], winner$p_name[free_inherited])
  expect_identical(updates$value, winner$value[match(updates$p_name, winner$p_name)])
  expect_identical(unname(updates$value[match(c(source, target), updates$p_name)]),
                   rep(unname(candidate[source]), 2L))
  expect_false("peadj_SFLN2-CU" %in% updates$p_name)
  expect_identical(winner$value[match("peadj_SFLN2-CU", winner$p_name)], 1.1)
  expect_identical(updates$value[match(cu_free, updates$p_name)], unname(candidate[cu_free]))
  expect_false(any(c(cu_fixed, "n_clmods_SFLN2") %in% updates$p_name))

  path <- file.path(tmp, "pars_optimal.csv")
  write_csv_df(winner, path)
  reloaded <- read_csv_df(path)
  saved <- stats::setNames(reloaded$value, reloaded$p_name)
  expect_identical(reloaded$p_name, winner$p_name)
  expect_equal(unname(saved[c(source, target)]), rep(unname(candidate[source]), 2L))
  expect_equal(unname(saved[cu_free]), unname(candidate[cu_free]))
  expect_identical(unname(saved[cu_fixed]), unname(mid_values[cu_fixed]))
  expect_identical(unname(saved["n_clmods_SFLN2"]), 12)
  expect_error(build_parameter_map(defaults, rbind(limits, data.frame(
    name = target, zone = "SFLN2-CU", lower = 1, upper = 2))),
    "inherited parameter uztwm_SFLN2-CU.*uztwm_SFLN2-1")

  extra <- data.frame(name = c("zone_area_SFLN2-CU", "peadj_05_SFLN2-CU", "peadj_SFLN2-1"),
                      zone = c("SFLN2-CU", "SFLN2-CU", "SFLN2-1"),
                      lower = c(72, 0.1, 1.2), upper = c(74, 0.3, 1.4))
  independent <- build_parameter_map(defaults, rbind(limits, extra))
  midpoint <- parameter_table(independent)
  expect_equal(midpoint$value[match(c(extra$name, "peadj_SFLN2-CU"), midpoint$p_name)],
               c(73, 0.2, 1.3, 1.3))
})

test_that("Parameter mapping fills missing inherited rows for each CU zone", {
  defaults <- data.frame(name = c("uztwm", "uztwm", "irr_eff", "irr_eff", "peadj"),
                         type = c("sac", "sac", "consuse", "consuse", "sac"),
                         zone = c("Z-1", "Z-2", "Z-1-CU", "Z-2-CU", "Z-1"),
                         value = c(-99, 30, 0.3, 0.7, 1.1))
  limits <- data.frame(name = "uztwm_Z-1", zone = "Z-1", lower = 10, upper = 20)
  map <- build_parameter_map(defaults, limits)
  updates <- parameter_updates(map, 17)
  expect_identical(updates$p_name, c("uztwm_Z-1", "uztwm_Z-1-CU", "uztwm_Z-2-CU"))
  expect_identical(updates$value, c(17, 17, 17))
  winner <- parameter_table(map, 17)
  expect_identical(winner$value[match(c("peadj_Z-1-CU", "peadj_Z-2-CU"), winner$p_name)],
                   c(1.1, 1.1))
  expect_error(build_parameter_map(defaults, limits, zone1_name = "Z-1-CU"),
               "Invalid zone 1 source.*Z-1-CU")
  bad <- rbind(defaults, data.frame(name = "unknown", type = "sac", zone = "Z-2-CU", value = 1))
  expect_error(build_parameter_map(bad, limits), "No CU inheritance source in Z-1.*unknown_Z-2-CU")
})

test_that("DSBT2 and shared WGCM8 ordinates stay fixed through a winner CSV round trip", {
  tmp <- tempfile("ordinate_parameters_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  for (basin in c("DSBT2", "WGCM8")) {
    inputs <- read_test_parameters(tmp, if (basin == "DSBT2") "1zone" else "2zone", basin)
    defaults <- inputs$defaults
    limits <- inputs$limits
    rows <- which(defaults$type == "uh" & grepl("^uh_[0-9]+$", defaults$name))
    ids <- paste0(defaults$name[rows], "_", defaults$zone[rows])
    expect_identical(length(rows), if (basin == "DSBT2") 8L else 16L)
    expect_identical(unique(defaults$zone[rows]), if (basin == "DSBT2") "DSBT2-1" else "WGCM8")

    mapping <- build_parameter_map(defaults, limits)
    midpoint <- parameter_table(mapping)
    candidate <- limits$lower + 0.6 * (limits$upper - limits$lower)
    expect_identical(midpoint$value[rows], defaults$value[rows])
    expect_false(any(ids %in% parameter_updates(mapping, candidate)$p_name))
    path <- file.path(tmp, basin, "pars_optimal.csv")
    write_csv_df(parameter_table(mapping, candidate), path)
    reloaded <- read_csv_df(path)
    expect_identical(reloaded$p_name[rows], ids)
    expect_identical(reloaded$value[rows], defaults$value[rows])

    bad <- data.frame(name = ids[1L], zone = defaults$zone[rows[1L]], lower = 0, upper = 1)
    expect_error(build_parameter_map(defaults, rbind(limits, bad)),
                 paste0("Supplied UH ordinates.*", ids[1L], ".*pars_limits.csv.*pars_default.csv"))
  }
})

test_that("WCHW1 updates the two shared gamma parameters once each", {
  tmp <- tempfile("gamma_parameters_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  inputs <- read_test_parameters(tmp, "2zone", "WCHW1")
  limits <- inputs$limits
  map <- build_parameter_map(inputs$defaults, limits)
  gamma <- c("unit_shape_WCHW1", "unit_toc_adj_WCHW1")
  midpoint <- parameter_table(map)
  expect_identical(midpoint$p_name[midpoint$name %in% c("unit_shape", "unit_toc_adj")], gamma)
  updates <- parameter_updates(map, limits$upper)
  expect_identical(updates$p_name[updates$p_name %in% gamma], gamma)
  expect_identical(updates$value[match(gamma, updates$p_name)], limits$upper[match(gamma, limits$name)])
})
