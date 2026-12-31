#!/usr/bin/env Rscript

# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

# Resolve repository root relative to this script so it can run from any working directory.
.script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    normalizePath(dirname(sub("^--file=", "", file_arg[1L])), winslash = "/", mustWork = FALSE)
  } else {
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
})
R_DIR <- file.path(.script_dir, "R")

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
shift_sf <- normalize_shift_sf(args$shift_sf)
forcing_adj <- normalize_forcing_adj(args$forcing_adj)

if (is.na(output_dir) || !nzchar(output_dir)) stop("--dir is required, exiting", call. = FALSE)
if (is.na(basin) || !nzchar(basin)) stop("--basin is required, exiting", call. = FALSE)

# NA means use the standard count, 5000, or 2500 with --lite
t_iter <- args$iterations
if (!is.na(t_iter) && t_iter < 1L) stop("iterations must be a positive integer, exiting", call. = FALSE)
if (is.na(t_iter)) t_iter <- if (lite) 2500L else 5000L

seed <- args$seed
if (is.na(seed)) {
  seed <- sample.int(.Machine$integer.max, 1L)
}
seed <- as.integer(seed)

n_cores <- resolve_num_cores(args$num_cores)

basin_dir <- file.path(output_dir, basin)
if (!dir.exists(basin_dir)) {
  stop(basin_dir, " does not exist, exiting", call. = FALSE)
}

if (is.null(obj_funs[[paste0(obj_fun, "_obj")]])) {
  stop("objective function argument chosen does not exist, exiting", call. = FALSE)
}

# If a fold was specified do CV unless --por was also specified (then ignore CV)
cv <- !(is.na(fold) || por)
if (is.na(fold)) por <- TRUE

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
message(settings_message)

##########################################################################
#################### Determine Run Directory
##########################################################################

results_dir_prefix <- "results"
if (cv) results_dir_prefix <- paste0(results_dir_prefix, "_cv_", fold)
if (por) results_dir_prefix <- paste0(results_dir_prefix, "_por")

plot_dir <- "plots"

results_dirs <- list.files(basin_dir, pattern = paste0("^", results_dir_prefix, "_"))
results_dir <- ""
postfix_i <- 0L
while (!nzchar(results_dir)) {
  postfix_i <- postfix_i + 1L
  postfix <- sprintf("_%02d", postfix_i)
  potential_dir <- paste0(results_dir_prefix, postfix)
  if (!(potential_dir %in% results_dirs) || overwrite) results_dir <- potential_dir
}

target_path <- file.path(basin_dir, results_dir)

##########################################################################
#################### Autocalb Run Function Start
##########################################################################

# Run calibration with the basin inputs and settings prepared above.
# Write results to a temporary directory, then publish them after checking
# that all required files exist and are nonempty. Clean up the temporary
# directory on exit, including if the run fails.
run_calibration <- function() {
  output_path <- tempfile(paste0(".tmp_", results_dir, "_"), basin_dir)
  if (!dir.create(output_path)) stop("Cannot create staging directory: ", output_path)
  on.exit(unlink(output_path, recursive = TRUE, expand = FALSE), add = TRUE)
  plot_path <- file.path(output_path, plot_dir)
  if (!dir.create(plot_path)) stop("Cannot create plot directory: ", plot_path)
  cat("Outputting results to:", target_path, "\n")

  # Keep initialization and preflight outside the DDS budget. The stage owns
  # the parameter CSV until the complete winner is ready to replace it.
  ptm <- proc.time()
  mapping <- build_parameter_map(read_csv_df(file.path(basin_dir, "pars_default.csv")),
                                 read_csv_df(file.path(basin_dir, "pars_limits.csv")))
  model <- initialize_model_run(basin_dir, output_path, mapping, shift_sf, forcing_adj)
  mapping <- model$mapping
  limits <- mapping$limits
  if (!nrow(limits)) stop("Basin ", basin, " has no parameters to optimize", call. = FALSE)
  ctx <- prepare_candidate_context(model, basin_dir, obj_fun, obj_funs,
                                   fold = if (cv) fold else NULL)
  run_settings <- run_settings_from_run(model$run, obj_fun, shift_sf, forcing_adj)

  # Probe the objective on the same calibration rows used by DDS. This catches
  # setup problems such as an objective filter that leaves no usable observations.
  test_daily <- ctx$daily$template
  test_inst <- ctx$instantaneous$template
  test_daily$sim_flow_cfs <- test_daily$flow_cfs + 1
  if (!is.null(test_inst)) test_inst$sim_flow_cfs <- test_inst$flow_cfs + 1
  tryCatch(validate_objective_score(ctx$objective(test_daily, test_inst)), error = function(e) {
    stop("Objective Function had the following error, exiting: ", conditionMessage(e), call. = FALSE)
  })
  dput(ctx$objective, file = file.path(output_path, "objfun_code.R"))

  bounds <- data.frame(name = limits$name, min = limits$lower, max = limits$upper)


 ####Run Calibration###
  out <- ep_dds(ctx, bounds, t_iter = t_iter, n_cores = n_cores, seed = seed, r_dir = R_DIR)


  validate_objective_score(out$f_best)
  p_optimal <- out$p_best
  f_trace <- out$f_trace
  p_trace <- out$p_trace

  # Verify workers had distinct RNG streams within every outer check-in
  for (iter_lbl in names(out$seeds)) {
    iter_seeds <- vapply(out$seeds[[iter_lbl]], function(s) paste(s, collapse = ","), character(1L))
    if (length(unique(iter_seeds)) != length(iter_seeds)) {
      stop("Parallel workers shared an RNG stream at iteration ", iter_lbl, ", exiting", call. = FALSE)
    }
  }

  ####Create Output Plots####
  
  f_trace$iter <- seq_len(nrow(f_trace))
  plot_objfun_trace(f_trace, file.path(plot_path, "objfun_trace.pdf"))
  plot_param_trajectories(p_trace, file.path(plot_path, "trajectories_best.pdf"))

  ####Write Output Files####
  
  optimal_pars <- parameter_table(mapping, p_optimal)
  optimal_pars <- optimal_pars[order(optimal_pars$zone, optimal_pars$name), , drop = FALSE]
  optimal_sim_daily <- evaluate_candidate(p_optimal, ctx, return_flow = TRUE)

  write_csv_df(optimal_pars, file.path(output_path, "pars_optimal.csv"))
  utils::write.csv(f_trace, file = file.path(output_path, "objfun_trace.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(p_trace, file = file.path(output_path, "pars_trace.csv"), row.names = FALSE, quote = FALSE)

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

  opt_table <- data.frame(
    parameter = names(p_optimal),
    value = unname(p_optimal),
    stringsAsFactors = FALSE
  )
  opt_table_sorted <- opt_table[order(opt_table$parameter), , drop = FALSE]

  # Write run_summary.txt safely (guaranteed sink close on error/Windows)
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

  write_run_settings(file.path(output_path, "run_settings.txt"), run_settings,
                     header = settings_message, limits = mapping$reported_limits)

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
  publish_results(output_path, target_path, overwrite)

  ####Final Screen Output####
  
  print(opt_table, row.names = FALSE)
  cat(daily_stats, sep = "\n")
  cat(sprintf("Run took %d hr %d min %d sec\n", as.integer(hr), as.integer(min), as.integer(sec)))
}
##########################################################################
#################### Autocalb Run Function End
##########################################################################

####Execute autocalb function.  
#1) create run directories 
#2) Optimize Parameters
#3) Export results
run_calibration()
