#!/usr/bin/env Rscript

# Written by Geoffrey Walters and Cameron Bracken (2025-2026)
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
source(file.path(R_DIR, "cv_metrics.R"))
source(file.path(R_DIR, "plots.R"))

cli_spec <- list(
  list(name = "cleanup", long = "--cleanup", short = "-c", flag = TRUE,
       help = "Delete results directories that are not selected as best for CV analysis"),
  list(name = "dir", long = "--dir", short = "-d", type = "character", default = NA_character_,
       help = "Input directory path containing basin directories"),
  list(name = "basins", long = "--basins", short = "-b", type = "character", default = NA_character_,
       nargs = Inf, help = "Basins to run"),
  list(name = "num_cores", long = "--num_cores", short = "-n", type = "character", default = "FULL",
       help = "Number of worker cores (integer or FULL; FULL caps at 8)"),
  list(name = "n_boot", long = "--n_boot", type = "integer", default = 8000L,
       help = "Total stationary bootstrap iterations split across workers"),
  list(name = "seed", long = "--seed", short = "-s", type = "integer", default = NA_integer_,
       help = "Integer RNG seed for reproducible bootstrap draws (default: random integer)"),
  list(name = "plot_backend", long = "--plot_backend", type = "character", default = "ggplot2",
       help = "Plotting backend: ggplot2 or base")
)

args <- parse_cli_args(cli_spec, description = "Create CV Plots", prog = "cv-plots.R")

runs_dir <- args$dir
basins <- args$basins
delete_dir <- args$cleanup
n_boot <- args$n_boot
plot_backend <- resolve_plot_backend(args$plot_backend)

if (is.na(runs_dir) || !nzchar(runs_dir)) stop("--dir is required, exiting", call. = FALSE)
if (!dir.exists(runs_dir)) stop(runs_dir, " does not exist, exiting", call. = FALSE)
if (is.na(n_boot) || n_boot < 1L) stop("--n_boot must be a positive integer, exiting", call. = FALSE)

n_cores <- resolve_num_cores(args$num_cores, max_default = 8L)
base_seed <- if (is.na(args$seed)) sample.int(.Machine$integer.max, 1L) else as.integer(args$seed)
cat(sprintf("CV bootstrap settings: n_boot = %d, cores = %d, seed = %d, backend = %s\n",
            n_boot, n_cores, base_seed, plot_backend))

plot_dir <- file.path(runs_dir, "cv_plots")
results_dir_prefix <- "results"

basins <- if (all(is.na(basins))) {
  dirs <- list.dirs(runs_dir, full.names = FALSE, recursive = FALSE)
  dirs[dirs != "cv_plots"]
} else {
  basins[basins != "cv_plots"]
}

#' Extract the Objective Function setting from run_settings.txt cleanly.
#' Works on Windows paths containing drive-letter colons (e.g. C:\runs).
read_run_objfun <- function(settings_path) {
  lines <- readLines(settings_path, warn = FALSE)
  hit <- grep("^Objective Function:", lines, value = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  trimws(sub("^Objective Function:", "", hit[1L]))
}

#' Distribute total bootstrap iterations across `n_workers` cleanly (sum == n_boot).
split_boot_counts <- function(total, n_workers) {
  base_n <- total %/% n_workers
  rem <- total %% n_workers
  counts <- rep(base_n, n_workers)
  if (rem > 0L) counts[seq_len(rem)] <- counts[seq_len(rem)] + 1L
  counts[counts > 0L]
}

process_basin_cv <- function(basin, basin_seed) {
  cat(basin, "\n")

  basin_dir <- file.path(runs_dir, basin)
  results_dirs <- list.files(basin_dir, pattern = paste0("^", results_dir_prefix, "_"))

  cv_results_dir <- grep("_cv_", results_dirs, fixed = TRUE, value = TRUE)
  if (length(cv_results_dir) > 0L) {
    keep_cv <- vapply(cv_results_dir, function(d) {
      files <- list.files(file.path(basin_dir, d))
      ok <- all(c(
        "optimal_daily.csv",
        "validation_daily.csv",
        "optimal_6hr_inst.csv",
        "validation_6hr_inst.csv",
        "run_settings.txt"
      ) %in% files)
      if (!ok) cat("\tNot using ", d, " as no postprocessing files\n", sep = "")
      ok
    }, logical(1L))
    cv_results_dir <- cv_results_dir[keep_cv]
  }

  if (length(cv_results_dir) == 0L) {
    cat("\t!!Skipping ", basin, " as no CV runs available!!\n", sep = "")
    return(invisible(NULL))
  }
  unique_cv <- unique(vapply(strsplit(cv_results_dir, "_", fixed = TRUE), function(x) x[3L], character(1L)))

  cat("\n")

  por_results_dir <- grep("_por_", results_dirs, fixed = TRUE, value = TRUE)
  if (length(por_results_dir) > 0L) {
    # Fix: index by each POR directory (previously used stale CV loop index `i`)
    keep_por <- vapply(por_results_dir, function(d) {
      files <- list.files(file.path(basin_dir, d))
      ok <- all(c("optimal_daily.csv", "optimal_6hr_inst.csv", "run_settings.txt") %in% files)
      if (!ok) cat("\tNot using ", d, " as no postprocessing files\n", sep = "")
      ok
    }, logical(1L))
    por_results_dir <- por_results_dir[keep_por]
  }

  if (length(por_results_dir) == 0L) {
    cat("\t!!Skipping ", basin, " as no POR runs available!!\n", sep = "")
    return(invisible(NULL))
  }

  obj_fun_check <- vapply(
    c(cv_results_dir, por_results_dir),
    function(d) read_run_objfun(file.path(basin_dir, d, "run_settings.txt")),
    character(1L)
  )
  if (length(unique(obj_fun_check)) > 1L) {
    cat("\t!!Skipping ", basin, " because not all runs used the same objective function!!\n", sep = "")
    return(invisible(NULL))
  }

  logic_inst <- !grepl("_NULL$", unique(obj_fun_check)[1L])

  #########################################
  # Identify best performing CV and POR runs
  #########################################

  cv_results_runs_list <- list()
  for (fold in unique_cv) {
    fold_results_dir <- grep(paste0("_cv_", fold, "_"), cv_results_dir, fixed = TRUE, value = TRUE)
    for (fold_run in fold_results_dir) {
      calib <- data.table::fread(file.path(basin_dir, fold_run, "optimal_daily.csv"))[-(1:366)]
      if ("imputed" %in% names(calib)) calib[, imputed := NULL]
      calib[, `:=`(period = "calb", run = fold_run, fold = fold)]

      valid <- data.table::fread(file.path(basin_dir, fold_run, "validation_daily.csv"))
      if ("imputed" %in% names(valid)) valid[, imputed := NULL]
      valid[, `:=`(period = "valid", run = fold_run, fold = fold)]
      if (identical(fold, "1")) {
        valid <- valid[-(1:366)]
      }
      cv_results_runs_list[[fold_run]] <- rbind(calib, valid)
    }
  }
  cv_results_runs <- data.table::rbindlist(cv_results_runs_list)

  cv_scores <- cv_results_runs[, list(
    nkge = 1 / (2 - KGE(sim_flow_cfs, flow_cfs))
  ), by = .(month, run, fold, period)][, list(
    nkge_sum = sum(nkge)
  ), by = .(run, fold)]
  cv_best_dt <- cv_scores[, .SD[which.max(nkge_sum)], by = fold]
  # Order best runs aligned with unique_cv
  cv_results_best <- cv_best_dt$run[match(unique_cv, cv_best_dt$fold)]
  cv_results_runs_best <- cv_results_runs[run %in% cv_results_best]

  cat("\tUsing the following CV best runs: ", paste(cv_results_best, collapse = ", "), "\n")

  if (delete_dir) {
    for (d_dir in setdiff(cv_results_dir, cv_results_best)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
  }

  por_results_runs_list <- lapply(por_results_dir, function(por_run) {
    calib <- data.table::fread(file.path(basin_dir, por_run, "optimal_daily.csv"))[-(1:366)]
    if ("imputed" %in% names(calib)) calib[, imputed := NULL]
    calib[, `:=`(period = "calb", run = por_run)]
    calib
  })
  por_results_runs <- data.table::rbindlist(por_results_runs_list)

  por_scores <- por_results_runs[, list(
    nkge = 1 / (2 - KGE(sim_flow_cfs, flow_cfs))
  ), by = .(month, run)][, list(
    nkge_sum = sum(nkge)
  ), by = run]
  por_results_best <- por_scores$run[which.max(por_scores$nkge_sum)]
  por_results_runs_best <- por_results_runs[run == por_results_best]
  por_results_runs_best[, wyear := ifelse(month >= 10L, year + 1L, year)]

  cat("\tUsing the following POR best run: ", por_results_best, "\n\n")

  if (delete_dir) {
    for (d_dir in setdiff(por_results_dir, por_results_best)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
  }

  #########################################
  # Format 95th percentile stats
  #########################################

  peak_file <- file.path(
    basin_dir,
    paste0(if (logic_inst) "flow_instantaneous_" else "flow_daily_", basin, ".csv")
  )
  peak_dt <- data.table::fread(peak_file)
  peak_wy <- ifelse(peak_dt$month >= 10L, peak_dt$year + 1L, peak_dt$year)
  peak_th <- stats::quantile(peak_dt$flow_cfs[peak_wy > 1981L], 0.95, na.rm = TRUE, names = FALSE)

  if (logic_inst) {
    cv_95_list <- vector("list", length(unique_cv))
    for (k in seq_along(unique_cv)) {
      fold <- unique_cv[k]
      fold_run <- cv_results_best[k]
      subdaily_valid <- data.table::fread(file.path(basin_dir, fold_run, "validation_6hr_inst.csv"))
      subdaily_valid[, wyear := ifelse(month >= 10L, year + 1L, year)]
      subdaily_valid <- subdaily_valid[wyear > 1981L & flow_cfs >= peak_th]
      subdaily_valid[, `:=`(period = "valid", run = fold_run, fold = fold)]
      subdaily_valid[, wyear := NULL]
      cv_95_list[[k]] <- subdaily_valid
    }
    cv_results_runs_best_95th <- data.table::rbindlist(cv_95_list)

    por_results_runs_best_95th <- data.table::fread(file.path(basin_dir, por_results_best, "optimal_6hr_inst.csv"))
    por_results_runs_best_95th[, wyear := ifelse(month >= 10L, year + 1L, year)]
    por_results_runs_best_95th <- por_results_runs_best_95th[wyear > 1981L & flow_cfs >= peak_th]
    por_results_runs_best_95th[, `:=`(period = "calb", run = por_results_best)]
  } else {
    cv_results_runs_best_95th <- cv_results_runs_best[flow_cfs >= peak_th]
    por_results_runs_best_95th <- por_results_runs_best[flow_cfs >= peak_th]
  }

  ##############################################
  # CV validation metrics
  ##############################################

  cv_performance <- compute_cv_performance(cv_results_runs_best, cv_results_runs_best_95th, logic_inst)

  ##############################################
  # POR Stationary Bootstrap (vectorized + parallel)
  ##############################################

  wy_counts <- por_results_runs_best[, .N, by = wyear]
  wy_population <- sort(wy_counts[N > 360L]$wyear)

  cv_wy_counts <- cv_results_runs_best[
    period == "valid" & month == 1L & day == 1L & year %in% wy_population,
    .N,
    by = fold
  ]
  cv_avg_length <- as.integer(round(mean(cv_wy_counts$N), 0))

  bs_stats <- prepare_bootstrap_stats(
    sim_daily = por_results_runs_best,
    sim_95th = por_results_runs_best_95th,
    wy_pool = wy_population,
    inst_logic = logic_inst
  )

  boot_counts <- split_boot_counts(n_boot, n_cores)
  n_workers <- length(boot_counts)

  cat("\tPerforming Stationary Bootstrapping (", n_boot, " draws on ", n_workers, " worker(s))..... ", sep = "")

  if (n_workers == 1L) {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(basin_seed)
    bs_performance <- run_bootstrap_chunk(bs_stats, sample_size = cv_avg_length, bs_iter = boot_counts[1L])
  } else {
    my_cluster <- make_worker_cluster(n_workers)
    on.exit(try(parallel::stopCluster(my_cluster), silent = TRUE), add = TRUE)

    RNGkind("L'Ecuyer-CMRG")
    set.seed(basin_seed)
    master_stream <- globalenv()$.Random.seed
    assign(".Random.seed", parallel::nextRNGStream(master_stream), envir = .GlobalEnv)
    parallel::clusterSetRNGStream(cl = my_cluster, iseed = NULL)
    assign(".Random.seed", master_stream, envir = .GlobalEnv)

    r_dir_local <- R_DIR
    parallel::clusterExport(my_cluster, "r_dir_local", envir = environment())
    parallel::clusterEvalQ(my_cluster, {
      sys.source(file.path(r_dir_local, "metrics.R"), envir = .GlobalEnv)
      sys.source(file.path(r_dir_local, "cv_metrics.R"), envir = .GlobalEnv)
      NULL
    })

    bs_parallel <- parallel::clusterApply(
      cl = my_cluster,
      x = boot_counts,
      fun = function(iters, stats_obj, samp_sz) {
        run_bootstrap_chunk(stats_obj, sample_size = samp_sz, bs_iter = iters)
      },
      stats_obj = bs_stats,
      samp_sz = cv_avg_length
    )
    bs_performance <- data.table::rbindlist(bs_parallel)
  }

  bs_performance <- as.data.frame(bs_performance, stringsAsFactors = FALSE)
  bs_performance$fold <- "BS"
  cat("Done\n")

  ##############
  # Plot figure
  ##############

  if (!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  filename <- paste0(basin, "_CV_Plot.png")
  out_png <- file.path(plot_dir, filename)
  caption <- paste(c(cv_results_best, por_results_best), collapse = ", ")

  plot_cv_summary(
    bs_performance = bs_performance,
    cv_performance = cv_performance,
    basin = basin,
    caption = caption,
    filepath = out_png,
    backend = plot_backend
  )
  cat("\t", out_png, " saved\n", sep = "")
  invisible(out_png)
}

for (bi in seq_along(basins)) {
  # Derive deterministic per-basin seed from base_seed
  basin_seed <- as.integer(((as.numeric(base_seed) + bi - 1) %% (.Machine$integer.max - 1)) + 1)
  process_basin_cv(basins[bi], basin_seed)
}
