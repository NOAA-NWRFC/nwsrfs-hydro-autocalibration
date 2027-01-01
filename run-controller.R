#!/usr/bin/env Rscript

# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

# Calibrate one basin for the period of record or a cross-validation fold.
# Resolve the command-line settings, initialize the model at parameter
# midpoints, and prepare the observations used to score candidates. Run EDDS
# against that baseline, then publish the winner and its calibration reports
# together under the basin directory.

# Script paths and shared helpers ----------------------------------------------

# Resolve helper paths relative to the script so the controller and worker
# processes can find the same modules from a different working directory.
.script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    normalizePath(dirname(sub("^--file=", "", file_arg[1L])), winslash = "/", mustWork = FALSE)
  } else {
    # Interactive use from the repository root has no Rscript --file argument.
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
})
R_DIR <- file.path(.script_dir, "R")

# Load the helpers for input validation, model setup, optimization and reports.
# The objective registry maps the CLI name to the function used for scoring.
source(file.path(R_DIR, "cli.R"))
source(file.path(R_DIR, "inputs.R"))
source(file.path(R_DIR, "parameters.R"))
source(file.path(R_DIR, "run_settings.R"))
source(file.path(R_DIR, "model_run.R"))
source(file.path(R_DIR, "cluster.R"))
source(file.path(R_DIR, "metrics.R"))
source(file.path(R_DIR, "optimizer.R"))
source(file.path(R_DIR, "plots.R"))
obj_funs <- load_obj_funs(R_DIR)

# Command-line options ---------------------------------------------------------

cli_spec <- list(
  list(name = "por", long = "--por", short = "-p", flag = TRUE,
       help = "Do a period of record run [default]"),
  list(name = "overwrite", long = "--overwrite", short = "-ov", flag = TRUE,
       help = "Don't create new results dir, overwrite the first existing one (_01)"),
  list(name = "lite", long = "--lite", short = "-l", flag = TRUE,
       help = "Testing run with 1/2 the total optimizer iterations (2500)"),
  list(name = "dir", long = "--dir", short = "-d", type = "character", default = NA_character_,
       help = "Input directory path"),
  list(name = "basin", long = "--basin", short = "-b", type = "character", default = NA_character_,
       help = "Basin name"),
  list(name = "objfun", long = "--objfun", short = "-o", type = "character", default = "nselognse_NULL",
       help = "Objective function name"),
  list(name = "cvfold", long = "--cvfold", short = "-c", type = "integer", default = NA_integer_,
       help = "CV fold to run (positive integer)"),
  list(name = "num_cores", long = "--num_cores", short = "-n", type = "character", default = "FULL",
       help = "Number of cores to allocate for run, FULL uses all available cores - 2"),
  list(name = "iterations", long = "--iterations", short = "-i", type = "integer", default = NA_integer_,
       help = "Override optimizer iteration count (for smoke tests only; not a usable calibration)"),
  list(name = "shift_sf", long = "--shift_sf", flag = TRUE,
       help = "Shift local unit hydrograph flow by one model timestep"),
  list(name = "forcing_adj", long = "--forcing_adj", type = "character", default = "all",
       help = "Monthly forcing adjustments: all, none, or a comma-separated subset of map, mat, pet, ptps"),
  list(name = "seed", long = "--seed", short = "-s", type = "integer", default = NA_integer_,
       help = "Integer RNG seed for reproducible runs (default: random integer logged in run_settings.txt)")
)

args <- parse_cli_args(cli_spec, description = "Auto-calibration run controller", prog = "run-controller.R")

output_dir <- args$dir
basin <- args$basin
fold <- args$cvfold
por <- args$por
obj_fun <- args$objfun
optimizer <- "edds"
overwrite <- args$overwrite
lite <- args$lite

# Resolve flow timing and monthly forcing choices once. Both the baseline
# and its saved settings use these values so postprocessing can replay them.
shift_sf <- normalize_shift_sf(args$shift_sf)
forcing_adj <- normalize_forcing_adj(args$forcing_adj)

if (is.na(output_dir) || !nzchar(output_dir)) stop("--dir is required, exiting", call. = FALSE)
if (is.na(basin) || !nzchar(basin)) stop("--basin is required, exiting", call. = FALSE)

# An explicit iteration count takes priority over the full and lite defaults.
t_iter <- args$iterations
if (!is.na(t_iter) && t_iter < 1L) stop("iterations must be a positive integer, exiting", call. = FALSE)
if (is.na(t_iter)) t_iter <- if (lite) 2500L else 5000L

# Always resolve a seed and record it in the run header. This makes a run
# reproducible with the same inputs, options and worker count.
seed <- args$seed
if (is.na(seed)) {
  seed <- sample.int(.Machine$integer.max, 1L)
}
seed <- as.integer(seed)

n_cores <- resolve_num_cores(args$num_cores)

# Check that the requested basin and objective exist before creating a stage.
basin_dir <- file.path(output_dir, basin)
if (!dir.exists(basin_dir)) {
  stop(basin_dir, " does not exist, exiting", call. = FALSE)
}

if (is.null(obj_funs[[paste0(obj_fun, "_obj")]])) {
  stop("objective function argument chosen does not exist, exiting", call. = FALSE)
}

# A fold selects cross-validation unless --por explicitly takes precedence.
# Without a fold the default is to score across the period of record.
cv <- !(is.na(fold) || por)
if (is.na(fold)) por <- TRUE

# Print the resolved options now and reuse the same header in run_settings.txt.
settings_message <- paste0(
  "Basin: ", basin, "\n",
  "Input Directory: ", output_dir, "\n",
  "Objective Function: ", obj_fun, "\n",
  "Optimizer: ", optimizer, "\n",
  "Iterations: ", t_iter, "\n",
  "Cores Utilized for Parallelization: ", n_cores, "\n",
  "Seed: ", seed, "\n",
  "Cross-Validation: ", cv, "\n",
  if (cv) paste0("CV fold: ", fold, "\n") else "Period of Record Run: TRUE\n"
)
message("")
message(
  settings_message,
  "Shift SF: ", shift_sf, "\n",
  "Forcing Adjustments: ", forcing_adj, "\n"
)

# Results directory selection --------------------------------------------------

# Keep separate numbering for period-of-record runs and for each CV fold.
results_dir_prefix <- "results"
if (cv) results_dir_prefix <- paste0(results_dir_prefix, "_cv_", fold)
if (por) results_dir_prefix <- paste0(results_dir_prefix, "_por")

plot_dir <- "plots"

results_dirs <- list.files(basin_dir, pattern = paste0("^", results_dir_prefix, "_"))
results_dir <- ""
postfix_i <- 0L
# Choose the first unused suffix. --overwrite targets _01 in the selected
# series. The target is only a path at this point; publication happens later.
while (!nzchar(results_dir)) {
  postfix_i <- postfix_i + 1L
  postfix <- sprintf("_%02d", postfix_i)
  potential_dir <- paste0(results_dir_prefix, postfix)
  if (!(potential_dir %in% results_dirs) || overwrite) results_dir <- potential_dir
}

target_path <- file.path(basin_dir, results_dir)

# Calibration and publication -------------------------------------------------

# Run one calibration using the options resolved above. The function owns the
# temporary directory and publishes it after the required outputs are complete.
run_calibration <- function() {
  # Stage underneath the basin so the model can open it by name and the
  # finished directory can be renamed into place under the same parent.
  output_path <- tempfile(paste0(".tmp_", results_dir, "_"), basin_dir)
  if (!dir.create(output_path)) stop("Cannot create staging directory: ", output_path)
  # Register cleanup immediately so any later error only removes this stage.
  on.exit(unlink(output_path, recursive = TRUE, expand = FALSE), add = TRUE)
  plot_path <- file.path(output_path, plot_dir)
  if (!dir.create(plot_path)) stop("Cannot create plot directory: ", plot_path)
  cat("Outputting results to:", target_path, "\n")

  # Baseline and objective preflight

  # The mapping joins bounds to the full parameter table and records which
  # entries are fixed, optimized or inherited. The initializer writes the
  # midpoint CSV in the stage and opens the baseline outside the DDS budget.
  ptm <- proc.time()
  mapping <- build_parameter_map(read_csv_df(file.path(basin_dir, "pars_default.csv")),
                                 read_csv_df(file.path(basin_dir, "pars_limits.csv")))
  model <- initialize_model_run(basin_dir, output_path, mapping, shift_sf, forcing_adj)
  # Use the mapping returned by initialization. Disabled forcing adjustments
  # have neutral values in the export table and are excluded from the bounds.
  mapping <- model$mapping
  limits <- mapping$limits
  if (!nrow(limits)) stop("Basin ", basin, " has no parameters to optimize", call. = FALSE)

  # Clean and align the observations once, withhold the CV fold if applicable,
  # and exclude warmup from scoring. The complete baseline remains available
  # for every candidate so the model runs continuously across fold boundaries.
  ctx <- prepare_candidate_context(model, basin_dir, obj_fun, obj_funs,
                                   fold = if (cv) fold else NULL)
  # Record the inferred timestep, active components and effective adjustments
  # alongside the requested settings that replay will read later.
  run_settings <- run_settings_from_run(model$run, obj_fun, shift_sf, forcing_adj)

  # Probe the objective on the already masked calibration rows using mock
  # simulated flows. This catches objective filters that leave no usable
  # observations before worker startup and consumes no candidate evaluations.
  test_daily <- ctx$daily$template
  test_inst <- ctx$instantaneous$template
  test_daily$sim_flow_cfs <- test_daily$flow_cfs + 1
  if (!is.null(test_inst)) test_inst$sim_flow_cfs <- test_inst$flow_cfs + 1
  tryCatch(validate_objective_score(ctx$objective(test_daily, test_inst)), error = function(e) {
    stop("Objective Function had the following error, exiting: ", conditionMessage(e), call. = FALSE)
  })
  # Save the objective definition with the run so the score can be audited.
  dput(ctx$objective, file = file.path(output_path, "objfun_code.R"))

  # Keep the search bounds in mapping order. Candidate positions refer to
  # this order when the evaluator builds parameter updates.
  bounds <- data.frame(name = limits$name, min = limits$lower, max = limits$upper)

  # Search and winner checks

  # EDDS shares the prepared context with workers and scores candidate updates
  # against the baseline. The returned traces track the incumbent and the
  # rejection counts include failed trials across the parallel chains.
  out <- ep_dds(ctx, bounds, t_iter = t_iter, n_cores = n_cores, seed = seed, r_dir = R_DIR)

  # Require a finite winning score before generating reports.
  validate_objective_score(out$f_best)
  p_optimal <- out$p_best
  f_trace <- out$f_trace
  p_trace <- out$p_trace

  # Check for reused RNG streams within a parallel round. Workers in the same
  # round should explore independently even when they start from the same best.
  for (iter_lbl in names(out$seeds)) {
    iter_seeds <- vapply(out$seeds[[iter_lbl]], function(s) paste(s, collapse = ","), character(1L))
    if (length(unique(iter_seeds)) != length(iter_seeds)) {
      stop("Parallel workers shared an RNG stream at iteration ", iter_lbl, ", exiting", call. = FALSE)
    }
  }

  # Plot the objective and parameter traces recorded by EDDS. Number the
  # objective trace by row for the plot and matching CSV.
  f_trace$iter <- seq_len(nrow(f_trace))
  plot_objfun_trace(f_trace, file.path(plot_path, "objfun_trace.pdf"))
  plot_param_trajectories(p_trace, file.path(plot_path, "trajectories_best.pdf"))

  # Winner export and calibration summary

  # Rebuild the complete winner table with stable parameter IDs, including
  # fixed and inherited values. It replaces the staged midpoint CSV and
  # becomes the input for postprocess.R.
  optimal_pars <- parameter_table(mapping, p_optimal)
  optimal_pars <- optimal_pars[order(optimal_pars$zone, optimal_pars$name), , drop = FALSE]
  # Regenerate the winning daily flows using the same evaluator and calibration
  # mask used during the search so the summary uses the same eligible period.
  optimal_sim_daily <- evaluate_candidate(p_optimal, ctx, return_flow = TRUE)

  write_csv_df(optimal_pars, file.path(output_path, "pars_optimal.csv"))
  utils::write.csv(f_trace, file = file.path(output_path, "objfun_trace.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(p_trace, file = file.path(output_path, "pars_trace.csv"), row.names = FALSE, quote = FALSE)

  # Daily metrics are optional. An instantaneous objective can have enough
  # data to calibrate even when there are fewer than two finite daily pairs.
  daily_pairs <- daily_diagnostic_pairs(optimal_sim_daily)
  daily_stats <- if (nrow(daily_pairs) >= 2L) {
    utils::capture.output(print(gof(daily_pairs$sim_flow_cfs, daily_pairs$flow_cfs)))
  } else {
    sprintf("Daily statistics unavailable: %d paired post-warmup calibration observations (2 required).",
            nrow(daily_pairs))
  }
  end <- (proc.time() - ptm)["elapsed"]
  hr <- floor(end / 3600)
  min <- floor((end - hr * 3600) / 60)
  sec <- round(end - hr * 3600 - min * 60)
  settings_message <- paste0(settings_message, "Run Time: ", round(end / 60, 1), "min\n")

  # The summary lists the optimized dimensions. The full parameter CSV also
  # contains the values needed to run the model outside the optimizer.
  opt_table <- data.frame(
    parameter = names(p_optimal),
    value = unname(p_optimal),
    stringsAsFactors = FALSE
  )
  opt_table_sorted <- opt_table[order(opt_table$parameter), , drop = FALSE]

  # Scope the summary's output redirection so it is restored even if writing
  # fails. Log candidate rejection reasons alongside the winner's statistics.
  local({
    sink(file.path(output_path, "run_summary.txt"))
    on.exit(sink(), add = TRUE)
    cat("Objective Function Score:", as.character(round(utils::tail(f_trace$obj_fun, n = 1L), 3)))
    cat("\n\n--CANDIDATE REJECTIONS--\n")
    cat("Rejected candidate attempts:", sum(out$rejections), "\n")
    for (reason in names(out$rejections)) {
      cat(sprintf("%s: %d\n", reason, out$rejections[[reason]]))
    }
    cat("\n--STATISTICS--\n")
    cat(daily_stats, sep = "\n")
    cat("\n--OPTIMAL PARAMETERS--\n")
    print(opt_table_sorted, row.names = FALSE)
  })

  # Save the run metadata and the bounds that actually took part in the search.
  write_run_settings(file.path(output_path, "run_settings.txt"), run_settings,
                     header = settings_message, limits = mapping$reported_limits)

  # Check the staged inventory before publication. A plot or table that was
  # never written or ended up empty should stop the whole run from publishing.
  required <- c(
    "objfun_code.R", "pars_optimal.csv", "objfun_trace.csv", "pars_trace.csv",
    "run_summary.txt", "run_settings.txt",
    file.path(plot_dir, c("objfun_trace.pdf", "trajectories_best.pdf"))
  )
  info <- file.info(file.path(output_path, required))
  invalid <- is.na(info$size) | info$isdir | info$size == 0
  if (any(invalid)) {
    stop("Missing or empty calibration outputs: ", paste(required[invalid], collapse = ", "), call. = FALSE)
  }
  # Publish by renaming the stage. For --overwrite, the helper backs up the
  # previous results and attempts to restore them if publication fails.
  publish_results(output_path, target_path, overwrite)

  # Print the winner and statistics after the directory has been published.
  print(opt_table, row.names = FALSE)
  cat(daily_stats, sep = "\n")
  cat(sprintf("Run took %d hr %d min %d sec\n", as.integer(hr), as.integer(min), as.integer(sec)))
}

run_calibration()
