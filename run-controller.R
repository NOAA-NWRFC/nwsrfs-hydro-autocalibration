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
       help = "Integer RNG seed for reproducible runs (default: random integer logged in run_settings.txt)"),
  list(name = "plot_backend", long = "--plot_backend", type = "character", default = "ggplot2",
       help = "Plotting backend: ggplot2 or base")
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
plot_backend <- resolve_plot_backend(args$plot_backend)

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

##########################################################################
#################### Directory Setup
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

output_path <- file.path(basin_dir, results_dir)
if (overwrite && dir.exists(output_path)) {
  unlink(output_path, recursive = TRUE, force = TRUE)
}

plot_path <- file.path(output_path, plot_dir)
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_path, showWarnings = FALSE, recursive = TRUE)

cat("Outputting results to:", output_path, "\n")

#######################################################################
#################### Input Setup
#######################################################################

default_pars <- data.table::fread(file.path(basin_dir, "pars_default.csv"))
default_pars <- default_pars[order(zone, name)]
zones <- sort(grep("-", as.character(unique(default_pars$zone)), fixed = TRUE, value = TRUE))
n_zones <- length(zones)
if (n_zones == 0L) zones <- paste0(basin, "-1")

cu_zones <- sort(grep("-CU", zones, fixed = TRUE, value = TRUE))
n_cu_zones <- length(cu_zones)
cu <- n_cu_zones > 0L

limits <- data.table::fread(file.path(basin_dir, "pars_limits.csv"))
lower <- stats::setNames(limits$lower, limits$name)
upper <- stats::setNames(limits$upper, limits$name)

forcing_raw <- lapply(zones, function(z) {
  data.table::fread(file.path(basin_dir, paste0("forcing_por_", z, ".csv")))
})
names(forcing_raw) <- zones

# Canonical date grids from first forcing zone
f1_dt <- data.table::as.data.table(forcing_raw[[1L]])
inst_grid <- f1_dt[, .(year, month, day, hour)]
daily_grid <- unique(f1_dt[, .(year, month, day)])

# Daily observed flow
obs_daily <- data.table::fread(file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
if ("Source" %in% names(obs_daily)) obs_daily[, Source := NULL]
obs_daily <- data.table::merge.data.table(obs_daily, daily_grid, by = c("year", "month", "day"), all.y = TRUE)
data.table::setorder(obs_daily, year, month, day)

# Instantaneous observed flow (if present)
if (logic_inst) {
  obs_inst <- data.table::fread(inst_flow_file)
  if ("Source" %in% names(obs_inst)) obs_inst[, Source := NULL]
  obs_inst <- data.table::merge.data.table(obs_inst, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
  data.table::setorder(obs_inst, year, month, day, hour)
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
    uf <- data.table::fread(upflow_files[u])
    uf <- data.table::merge.data.table(uf, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
    data.table::setorder(uf, year, month, day, hour)
    uf[, flow_cfs := fill_na_locf(flow_cfs, max_fill = 4L)]
    upflow[[upstream_lids[u]]] <- as.data.frame(uf, stringsAsFactors = FALSE)
  }
}

# For cross-validation, mask observations inside the validation fold to NA
if (cv) {
  fold_tsadj_inst <- data.table::fread(cv_forcing_file)[, .(year, month, day, hour, set_na = TRUE)]

  if (!is.null(obs_inst)) {
    obs_inst <- data.table::merge.data.table(
      obs_inst, fold_tsadj_inst,
      by = c("year", "month", "day", "hour"),
      all = TRUE
    )
    obs_inst[set_na == TRUE, flow_cfs := NA_real_]
    obs_inst[, set_na := NULL]
  }

  fold_tsadj_daily <- unique(fold_tsadj_inst[, .(year, month, day, set_na = TRUE)])
  obs_daily <- data.table::merge.data.table(
    obs_daily, fold_tsadj_daily,
    by = c("year", "month", "day"),
    all = TRUE
  )
  obs_daily[set_na == TRUE, flow_cfs := NA_real_]
  obs_daily[, set_na := NULL]
}

# If no zones, run is a routing reach only; revert dummy zone back to NULL
if (n_zones == 0L) {
  zones <- NULL
}

# Verify observed flow exists in the calibration period
if (!grepl("_NULL$", obj_fun) && sum(!is.na(obs_inst$flow_cfs)) <= 1L) {
  stop("There is no observed instantaneous flow data within calibration period, exiting", call. = FALSE)
} else if (!grepl("^NULL_", obj_fun) && sum(!is.na(obs_daily$flow_cfs)) <= 1L) {
  stop("There is no observed daily flow data within calibration period, exiting", call. = FALSE)
}

# Test objective function before starting workers
tryCatch(
  {
    obj_fun_fn <- obj_funs[[paste0(obj_fun, "_obj")]]
    test_daily <- data.table::copy(obs_daily)
    test_daily[, sim_flow_cfs := flow_cfs + 1]
    test_inst <- if (logic_inst) {
      ti <- data.table::copy(obs_inst)
      ti[, sim_flow_cfs := flow_cfs + 1]
      ti
    } else {
      NULL
    }
    obj_fun_fn(test_daily, test_inst)
  },
  error = function(e) {
    stop(paste("Objective Function had the following error, exiting:", conditionMessage(e)), call. = FALSE)
  }
)

# Export chosen objective function source
dput(obj_funs[[paste0(obj_fun, "_obj")]], file = file.path(output_path, "objfun_code.R"))

########################################################################
#################### Optimization
########################################################################

ptm <- proc.time()

out <- run_controller_edds(
  lower = lower, upper = upper, basin = basin, dt_hours = dt_hours,
  default_pars = default_pars, obs_daily = obs_daily, obs_inst = obs_inst,
  forcing = forcing_raw, upflow = upflow, obj_fun = obj_fun,
  n_zones = n_zones, cu_zones = cu_zones, n_cores = n_cores,
  lite = lite, t_iter = t_iter, seed = seed,
  r_dir = R_DIR, obj_funs_env = obj_funs
)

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

#############################################################################
#################### Create Output Plots
#############################################################################

f_trace$iter <- seq_len(nrow(f_trace))
plot_objfun_trace(f_trace, file.path(plot_path, "objfun_trace.pdf"), backend = plot_backend)
plot_param_trajectories(p_trace, f_trace, file.path(plot_path, "trajectories_best.pdf"), backend = plot_backend)

##########################################################################
#################### Write Output Files
##########################################################################

optimal_pars <- update_params(p_optimal, names(lower), default_pars)
if (cu) {
  zone1_name <- names(forcing_raw)[1L]
  optimal_pars <- update_cu_params(optimal_pars, zone1_name, cu_zones)
}
optimal_pars <- optimal_pars[order(zone, name)]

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

optimal_gof <- gof(optimal_sim_daily$sim_flow_cfs, optimal_sim_daily$flow_cfs)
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
  print(optimal_gof)
  cat("\n--OPTIMAL PARAMETERS--\n")
  print(opt_table_sorted, row.names = FALSE)
})

# Write run_settings.txt safely
cat(settings_message, file = file.path(output_path, "run_settings.txt"))
local({
  sink(file.path(output_path, "run_settings.txt"), append = TRUE)
  on.exit(sink(), add = TRUE)
  cat("\n--PARAMETER LIMITS--\n")
  print(as.matrix(limits[order(zone, name)]))
})

##############################################################################
#################### Final Screen Output
##############################################################################

print(opt_table, row.names = FALSE)
print(optimal_gof)
cat(sprintf("Run took %d hr %d min %d sec\n", as.integer(hr), as.integer(min), as.integer(sec)))
