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
source(file.path(R_DIR, "cluster.R"))
source(file.path(R_DIR, "metrics.R"))
source(file.path(R_DIR, "wrappers.R"))
source(file.path(R_DIR, "plots.R"))
obj_funs <- load_obj_funs(R_DIR)

##############################################################################
# !!To ensure correct parameter/forcings/upstream flow get mapped correctly to
# intended zone/process. The default or optimal parameter file, forcing list, and
# upstream flow list MUST be alphabetized by zone or basin names prior to calling
# wrappers.R or nwsrfsr functions.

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
       help = "CV fold to run (integer 1-4)"),
  list(name = "num_cores", long = "--num_cores", short = "-n", type = "character", default = "FULL",
       help = "Number of cores to allocate for run, FULL uses all available cores - 2"),
  list(name = "iterations", long = "--iterations", short = "-i", type = "integer", default = NA_integer_,
       help = "Override optimizer iteration count (for smoke tests only; not a usable calibration)"),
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
dt_hours <- 6L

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

inst_flow_file <- file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv"))
logic_inst <- file.exists(inst_flow_file)
if (!grepl("_NULL$", obj_fun) && !logic_inst) {
  stop("cannot use instantaneous flow in objective function if data does not exist, exiting", call. = FALSE)
}

# If a fold was specified do CV unless --por was also specified (then ignore CV)
cv <- !(is.na(fold) || por)
if (is.na(fold)) por <- TRUE

# Resolve CV validation forcing file explicitly (avoid relying on loop variables)
cv_forcing_file <- NULL
if (cv) {
  cv_candidates <- sort(list.files(
    basin_dir,
    pattern = paste0("^forcing_validation_cv_", fold, "_.*\\.csv$"),
    full.names = TRUE
  ))
  if (length(cv_candidates) == 0L) {
    stop("fold cv_", fold, " does not exist, exiting", call. = FALSE)
  }
  cv_forcing_file <- cv_candidates[1L]
}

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

#######################################################################
#################### Input Setup
#######################################################################

default_pars <- read_csv_df(file.path(basin_dir, "pars_default.csv"))
default_pars <- default_pars[order(default_pars$zone, default_pars$name), , drop = FALSE]
rownames(default_pars) <- NULL
zones <- sort(grep("-", as.character(unique(default_pars$zone)), fixed = TRUE, value = TRUE))
n_zones <- length(zones)
if (n_zones == 0L) zones <- paste0(basin, "-1")

cu_zones <- sort(grep("-CU", zones, fixed = TRUE, value = TRUE))
n_cu_zones <- length(cu_zones)
cu <- n_cu_zones > 0L

limits <- read_csv_df(file.path(basin_dir, "pars_limits.csv"))
lower <- stats::setNames(limits$lower, limits$name)
upper <- stats::setNames(limits$upper, limits$name)

forcing_raw <- lapply(zones, function(z) {
  read_csv_df(file.path(basin_dir, paste0("forcing_por_", z, ".csv")))
})
names(forcing_raw) <- zones

# Canonical date grids from first forcing zone
f1_df <- forcing_raw[[1L]]
inst_grid <- f1_df[, c("year", "month", "day", "hour"), drop = FALSE]
f1_day_keys <- make_date_key(f1_df, c("year", "month", "day"))
first_day_idx <- match(unique(f1_day_keys), f1_day_keys)
daily_grid <- f1_df[first_day_idx, c("year", "month", "day"), drop = FALSE]
rownames(daily_grid) <- NULL

# Daily observed flow
obs_daily <- read_csv_df(file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
if ("Source" %in% names(obs_daily)) obs_daily$Source <- NULL
obs_daily <- merge_by_date(obs_daily, daily_grid, by = c("year", "month", "day"), all.y = TRUE)

# Instantaneous observed flow (if present)
if (logic_inst) {
  obs_inst <- read_csv_df(inst_flow_file)
  if ("Source" %in% names(obs_inst)) obs_inst$Source <- NULL
  obs_inst <- merge_by_date(obs_inst, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
} else {
  obs_inst <- NULL
}

# Upstream flow data to route down (if present)
upflow_files <- sort(list.files(basin_dir, pattern = "^upflow_.*\\.csv$", full.names = TRUE))
n_upstream <- length(upflow_files)
upflow <- NULL
if (n_upstream > 0L) {
  upstream_lids <- sub("\\.csv$", "", sub("^upflow_", "", basename(upflow_files)))
  upflow <- vector("list", n_upstream)
  names(upflow) <- upstream_lids
  for (u in seq_len(n_upstream)) {
    uf <- read_csv_df(upflow_files[u])
    uf <- merge_by_date(uf, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
    uf$flow_cfs <- fill_na_locf(uf$flow_cfs, max_fill = 4L)
    upflow[[upstream_lids[u]]] <- uf
  }
}

# For cross-validation, mask observations inside the validation fold to NA
if (cv) {
  fold_df <- read_csv_df(cv_forcing_file)
  if (!is.null(obs_inst)) {
    fold_inst_keys <- unique(make_date_key(fold_df, c("year", "month", "day", "hour")))
    in_fold_inst <- make_date_key(obs_inst, c("year", "month", "day", "hour")) %in% fold_inst_keys
    obs_inst$flow_cfs[in_fold_inst] <- NA_real_
  }
  fold_daily_keys <- unique(make_date_key(fold_df, c("year", "month", "day")))
  in_fold_daily <- make_date_key(obs_daily, c("year", "month", "day")) %in% fold_daily_keys
  obs_daily$flow_cfs[in_fold_daily] <- NA_real_
}

# If no zones, run is a routing reach only; revert dummy zone back to NULL
if (n_zones == 0L) {
  zones <- NULL
}

# Verify post-warmup observed flow exists in the calibration period for active components
warmup_daily <- 365L
warmup_inst <- as.integer(365L * (24L / dt_hours))
if (!grepl("_NULL$", obj_fun)) {
  post_inst <- if (!is.null(obs_inst) && nrow(obs_inst) > warmup_inst) {
    obs_inst$flow_cfs[-seq_len(warmup_inst)]
  } else {
    numeric(0L)
  }
  if (sum(!is.na(post_inst)) <= 1L) {
    stop("There is no observed instantaneous flow data within post-warmup calibration period, exiting", call. = FALSE)
  }
}
if (!grepl("^NULL_", obj_fun)) {
  post_daily <- if (nrow(obs_daily) > warmup_daily) {
    obs_daily$flow_cfs[-seq_len(warmup_daily)]
  } else {
    numeric(0L)
  }
  if (sum(!is.na(post_daily)) <= 1L) {
    stop("There is no observed daily flow data within post-warmup calibration period, exiting", call. = FALSE)
  }
}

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
 
  ####Directory Setup####
   output_path <- tempfile(paste0(".tmp_", results_dir, "_"), basin_dir)
  if (!dir.create(output_path)) stop("Cannot create staging directory: ", output_path)
  on.exit(unlink(output_path, recursive = TRUE, expand = FALSE), add = TRUE)
  plot_path <- file.path(output_path, plot_dir)
  if (!dir.create(plot_path)) stop("Cannot create plot directory: ", plot_path)
  cat("Outputting results to:", target_path, "\n")

  # Export chosen objective function source
  dput(obj_funs[[paste0(obj_fun, "_obj")]], file = file.path(output_path, "objfun_code.R"))

  ####Optimization####
  
  ptm <- proc.time()

  out <- run_controller_edds(
    lower = lower, upper = upper, basin = basin, dt_hours = dt_hours,
    default_pars = default_pars, obs_daily = obs_daily, obs_inst = obs_inst,
    forcing = forcing_raw, upflow = upflow, obj_fun = obj_fun,
    n_zones = n_zones, cu_zones = cu_zones, n_cores = n_cores,
    lite = lite, t_iter = t_iter, seed = seed,
    r_dir = R_DIR, obj_funs_env = obj_funs
  )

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
  
  optimal_pars <- update_params(p_optimal, names(lower), default_pars)
  if (cu) {
    zone1_name <- names(forcing_raw)[1L]
    optimal_pars <- update_cu_params(optimal_pars, zone1_name, cu_zones)
  }
  optimal_pars <- optimal_pars[order(optimal_pars$zone, optimal_pars$name), , drop = FALSE]
  rownames(optimal_pars) <- NULL

  optimal_sim_daily <- model_wrapper(
    p = p_optimal, p_names = names(lower), dt_hours = dt_hours,
    default_pars = optimal_pars, obs_daily = obs_daily, obs_inst = obs_inst,
    forcing_raw = forcing_raw, upflow = upflow, obj_fun = obj_fun,
    n_zones = n_zones, cu_zones = cu_zones, return_flow = TRUE,
    obj_funs_env = obj_funs
  )

  utils::write.csv(optimal_pars, file = file.path(output_path, "pars_optimal.csv"), row.names = FALSE, quote = FALSE)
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
    cat("\n\n--STATISTICS--\n")
    cat(daily_stats, sep = "\n")
    cat("\n--OPTIMAL PARAMETERS--\n")
    print(opt_table_sorted, row.names = FALSE)
  })

  # Write run_settings.txt safely
  cat(settings_message, file = file.path(output_path, "run_settings.txt"))
  local({
    sink(file.path(output_path, "run_settings.txt"), append = TRUE)
    on.exit(sink(), add = TRUE)
    cat("\n--PARAMETER LIMITS--\n")
    print(as.matrix(limits[order(limits$zone, limits$name), , drop = FALSE]))
  })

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
