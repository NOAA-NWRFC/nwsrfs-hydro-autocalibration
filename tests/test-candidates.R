cat("\n=== test-candidates.R ===\n")

# Use different fractions of every free range to exercise updates and reloads
# independently of the optimizer's random draws.
candidate_at_fraction <- function(mapping, fraction) {
  bounds <- mapping$limits
  stats::setNames(bounds$lower + fraction * (bounds$upper - bounds$lower), bounds$name)
}

fresh_candidate_run <- function(basin, mapping, candidate, shift_sf, forcing_adj) {
  with_model_test_stage(basin, function(stage) {
    write_csv_df(parameter_table(mapping, candidate), file.path(stage, "pars_optimal.csv"))
    nwsrfsr::nwsrfs_run(basin, basename(stage), forcing_adj = forcing_adj_argument(forcing_adj),
                        shift_sf = shift_sf, return_inst = TRUE)
  })
}

test_that("Candidate scoring matches A, B, A fresh runs on four basins under both timing settings", {
  tmp <- tempfile("candidate_parity_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  configurations <- c(DSBT2 = "1zone", FSSO3 = "1zone", SFLN2 = "2zone", SNAI1 = "routing_reach")
  objectives <- c(DSBT2 = "kge_NULL", FSSO3 = "NULL_kge", SFLN2 = "lognse_kge", SNAI1 = "kge_NULL")
  for (basin_name in names(configurations)) {
    for (shift_sf in c(FALSE, TRUE)) {
      basin <- copy_basin_inputs(REPO_ROOT, configurations[[basin_name]], basin_name, tmp)
      forcing_adj <- if (basin_name == "DSBT2") "none" else "all"
      model <- with_model_test_stage(basin, function(stage) {
        initialize_model_run(basin, stage, test_model_mapping(basin),
                             shift_sf = shift_sf, forcing_adj = forcing_adj)
      })
      snapshot <- serialize(model$run, NULL)
      objective_name <- objectives[[basin_name]]
      objective_key <- paste0(objective_name, "_obj")
      objective <- obj_funs[[objective_key]]
      fold <- if (basin_name == "SNAI1") 1L else NULL
      # Capture the exact tables received by the objective, including instants
      # for daily-only metrics that otherwise would never inspect them.
      captured <- NULL
      probe <- new.env(parent = emptyenv())
      probe[[objective_key]] <- function(results_daily, results_inst) {
        captured <<- list(daily = results_daily, instantaneous = results_inst)
        objective(results_daily, results_inst)
      }
      ctx <- suppressWarnings(prepare_candidate_context(model, basin, objective_name, probe, fold))
      plan_snapshot <- serialize(ctx$plan, NULL)
      candidates <- lapply(c(0.4, 0.6), function(fraction) candidate_at_fraction(ctx$mapping, fraction))
      fresh <- lapply(candidates, function(p) {
        fresh_candidate_run(basin, ctx$mapping, p, shift_sf, forcing_adj)
      })

      grid <- model$grid
      day_cols <- c("year", "month", "day")
      inst_keys <- make_date_key(grid, names(grid))
      cutoff_inst <- if (basin_name == "DSBT2") 2001093012 else 1980093000
      cutoff_day <- if (basin_name == "DSBT2") 20011001 else 19800930
      validation <- if (is.null(fold)) NULL else read_cv_fold(basin, fold, grid)
      expected_inst <- which(inst_keys >= cutoff_inst & !inst_keys %in% validation$inst)
      expect_identical(ctx$instantaneous$rows, expected_inst, basin_name)
      # Delete this disposable copy after preparing both fresh runs. Candidate
      # evaluation must continue with only the in-memory baseline and context.
      unlink(basin, recursive = TRUE)
      expect_false(dir.exists(basin), basin_name)
      previous <- NULL
      scores <- numeric(3L)
      for (i in seq_along(scores)) {
        j <- c(1L, 2L, 1L)[i]
        p <- candidates[[j]]
        reference <- fresh[[j]]
        updated <- nwsrfsr::update_pars(ctx$baseline, parameter_updates(ctx$mapping, p))
        evaluated_sim <- nwsrfsr::nwsrfs_eval(ctx$plan, parameter_update_values(ctx$mapping, p))
        expect_identical(evaluated_sim, updated$sim, basin_name)
        # Fresh CSVs can round fractional bounds. Compare flows to a tight relative tolerance.
        expect_equal(updated$sim, reference$sim, tolerance = 1e-10, info = basin_name)
        expect_identical(is.na(updated$sim), is.na(reference$sim), basin_name)
        daily <- nwsrfsr::sim_to_daily(reference, obs = FALSE, spinup_years = 0L)
        predicted <- nwsrfsr::sim_to_daily(updated, obs = FALSE, spinup_years = 0L)
        expect_identical(predicted$date, daily$date, basin_name)
        expect_equal(predicted$sim_cfs, daily$sim_cfs, tolerance = 1e-10, info = basin_name)
        if (basin_name == "DSBT2") {
          expect_identical(range(daily$date), as.Date(c("2000-10-01", "2025-09-29")))
        }
        day_keys <- make_date_key(daily)
        expected_daily <- which(day_keys >= cutoff_day & !day_keys %in% validation$daily)
        expect_identical(ctx$daily$rows, expected_daily, basin_name)

        score <- evaluate_candidate(p, ctx)
        expect_identical(names(score), "obj_fun")
        expect_true(is.finite(score), basin_name)
        scores[i] <- score
        expect_equal(captured$daily$sim_flow_cfs, daily$sim_cfs[expected_daily],
                     tolerance = 1e-10, info = basin_name)
        expect_equal(captured$instantaneous$sim_flow_cfs, reference$sim[expected_inst],
                     tolerance = 1e-10, info = basin_name)
        expect_identical(make_date_key(captured$daily), day_keys[expected_daily])
        expect_identical(make_date_key(captured$instantaneous, names(grid)), inst_keys[expected_inst])
        if (basin_name == "DSBT2") {
          affected_day <- match(20170307, make_date_key(captured$daily))
          expect_false(is.na(affected_day))
          expect_true(is.na(captured$daily$flow_cfs[affected_day]))
        }
        expect_identical(evaluate_candidate(p, ctx, return_flow = TRUE), captured$daily)
        for (series in c("daily", "instantaneous")) {
          mask <- ctx$masks[[series]]
          expect_equal(sum(is.finite(captured[[series]]$flow_cfs)),
                       sum(mask$observed & mask$calibration), info = basin_name)
        }
        if (basin_name == "FSSO3" && i == 1L) previous <- updated$forcings[[1L]]$ptps
        if (basin_name == "FSSO3" && i == 2L) {
          expect_false(identical(previous, updated$forcings[[1L]]$ptps))
          expect_equal(updated$forcings[[1L]]$ptps, reference$forcings[[1L]]$ptps)
        }
        if (basin_name %in% c("SFLN2", "SNAI1")) {
          expect_true(updated$chanloss_logic && reference$chanloss_logic)
          expect_false("n_clmods" %in% updated$pars$name)
          expect_true("n_clmods" %in% parameter_table(ctx$mapping, p)$name)
          expect_equal(updated$chanloss_table, reference$chanloss_table, tolerance = 1e-10)
        }
      }
      expect_identical(scores[1L], scores[3L], basin_name)
      expect_false(identical(scores[1L], scores[2L]), basin_name)
      expect_identical(serialize(ctx$baseline, NULL), snapshot, basin_name)
      expect_identical(serialize(ctx$plan, NULL), plan_snapshot, basin_name)
    }
  }
})

test_that("Candidate preflight ignores unused observations and checks the rows presented to scoring", {
  tmp <- tempfile("candidate_coverage_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  basin <- copy_basin_inputs(REPO_ROOT, "routing_reach", "SNAI1", tmp)
  model <- with_model_test_stage(basin, function(stage) {
    initialize_model_run(basin, stage, test_model_mapping(basin))
  })
  # A warmup value and a validation value cannot rescue calibration coverage.
  rows <- c(1L, 1461L, nrow(model$grid) - 1L, nrow(model$grid))
  model$run$inst_flow <- transform(model$grid[rows, ], flow_cfs = c(3, 6, 9, 0))
  model$run$daily_flow <- NULL
  ctx <- prepare_candidate_context(model, basin, "NULL_kge", obj_funs, fold = 1L)
  expect_identical(ctx$instantaneous$template$flow_cfs[!is.na(ctx$instantaneous$template$flow_cfs)],
                   c(9, 0))
  expect_true(all(is.na(ctx$daily$template$flow_cfs)))
  expect_error(prepare_candidate_context(model, basin, "lognse_kge", obj_funs, fold = 1L),
               "Insufficient post-warmup daily observations [(]0[)]")
  model$run$inst_flow$flow_cfs[4L] <- NA_real_
  expect_error(prepare_candidate_context(model, basin, "NULL_kge", obj_funs, fold = 1L),
               "Insufficient post-warmup instantaneous observations [(]1[)]")
})
