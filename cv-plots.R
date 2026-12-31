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
       help = "Integer RNG seed for reproducible bootstrap draws (default: random integer)")
)

args <- parse_cli_args(cli_spec, description = "Create CV Plots", prog = "cv-plots.R")

runs_dir <- args$dir
basins <- args$basins
delete_dir <- args$cleanup
n_boot <- args$n_boot

if (is.na(runs_dir) || !nzchar(runs_dir)) stop("--dir is required, exiting", call. = FALSE)
if (!dir.exists(runs_dir)) stop(runs_dir, " does not exist, exiting", call. = FALSE)
if (is.na(n_boot) || n_boot < 1L) stop("--n_boot must be a positive integer, exiting", call. = FALSE)

n_cores <- resolve_num_cores(args$num_cores, max_default = 8L)
base_seed <- if (is.na(args$seed)) sample.int(.Machine$integer.max, 1L) else as.integer(args$seed)
cat(sprintf("CV bootstrap settings: n_boot = %d, cores = %d, seed = %d\n",
            n_boot, n_cores, base_seed))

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

monthly_nkge_sum <- function(df) {
  if (!nrow(df)) return(NA_real_)
  sum(vapply(unique(df$month), function(m) {
    sm <- df[df$month == m, , drop = FALSE]
    1 / (2 - KGE(sm$sim_flow_cfs, sm$flow_cfs))
  }, numeric(1L)))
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
  # Postprocessing retains the full forcing timeline in the POR six-hour file,
  # including simulation steps without an observed flow.
  grid <- cv_scoring_grid(read_csv_df(file.path(basin_dir, por_results_dir[1L], "optimal_6hr_inst.csv")))

  #########################################
  # Identify best performing CV and POR runs
  #########################################

  cv_results_runs_list <- list()
  for (fold in unique_cv) {
    fold_results_dir <- grep(paste0("_cv_", fold, "_"), cv_results_dir, fixed = TRUE, value = TRUE)
    for (fold_run in fold_results_dir) {
      calib <- read_csv_df(file.path(basin_dir, fold_run, "optimal_daily.csv"))
      if ("imputed" %in% names(calib)) calib$imputed <- NULL
      calib$period <- rep("calb", nrow(calib))
      calib$run <- rep(fold_run, nrow(calib))
      calib$fold <- rep(fold, nrow(calib))

      valid <- read_csv_df(file.path(basin_dir, fold_run, "validation_daily.csv"))
      if ("imputed" %in% names(valid)) valid$imputed <- NULL
      valid$period <- rep("valid", nrow(valid))
      valid$run <- rep(fold_run, nrow(valid))
      valid$fold <- rep(fold, nrow(valid))
      cv_results_runs_list[[fold_run]] <- rbind(calib, valid)
    }
  }
  cv_results_runs <- cv_after_warmup(rbind_dfs(cv_results_runs_list), grid)

  # Select best run per fold by sum of monthly NKGE across calibration + validation periods
  cv_results_best <- character(length(unique_cv))
  for (k in seq_along(unique_cv)) {
    f <- unique_cv[k]
    f_runs <- grep(paste0("_cv_", f, "_"), cv_results_dir, fixed = TRUE, value = TRUE)
    scores <- vapply(f_runs, function(r_name) {
      sub_r <- cv_results_runs[cv_results_runs$fold == f & cv_results_runs$run == r_name, , drop = FALSE]
      cal <- monthly_nkge_sum(sub_r[sub_r$period == "calb", , drop = FALSE])
      val <- monthly_nkge_sum(sub_r[sub_r$period == "valid", , drop = FALSE])
      c(total = cal + val, calibration = cal)
    }, numeric(2L))
    totals <- scores["total", ]
    finite_idx <- which(is.finite(totals))
    if (length(finite_idx) == 0L) {
      cat("\t!!Skipping ", basin, " as CV fold ", f, " has no finite KGE score!!\n", sep = "")
      return(invisible(NULL))
    }
    # For equal totals prefer higher calibration NKGE, then the first listed run.
    tied <- finite_idx[totals[finite_idx] == max(totals[finite_idx])]
    cv_results_best[k] <- f_runs[tied[which.max(scores["calibration", tied])]]
  }
  cv_results_runs_best <- cv_results_runs[cv_results_runs$run %in% cv_results_best, , drop = FALSE]
  rownames(cv_results_runs_best) <- NULL

  por_results_runs_list <- lapply(por_results_dir, function(por_run) {
    calib <- read_csv_df(file.path(basin_dir, por_run, "optimal_daily.csv"))
    if ("imputed" %in% names(calib)) calib$imputed <- NULL
    calib$period <- rep("calb", nrow(calib))
    calib$run <- rep(por_run, nrow(calib))
    calib
  })
  por_results_runs <- cv_after_warmup(rbind_dfs(por_results_runs_list), grid)

  por_run_names <- unique(por_results_runs$run)
  por_scores <- vapply(por_run_names, function(r_name) {
    sub_r <- por_results_runs[por_results_runs$run == r_name, , drop = FALSE]
    monthly_nkge_sum(sub_r)
  }, numeric(1L))
  por_finite_idx <- which(is.finite(por_scores))
  if (length(por_finite_idx) == 0L) {
    cat("\t!!Skipping ", basin, " as no finite POR KGE score exists!!\n", sep = "")
    return(invisible(NULL))
  }
  por_results_best <- por_run_names[por_finite_idx[which.max(por_scores[por_finite_idx])]]
  por_results_runs_best <- por_results_runs[por_results_runs$run == por_results_best, , drop = FALSE]
  por_results_runs_best$wyear <- ifelse(
    por_results_runs_best$month >= 10L, por_results_runs_best$year + 1L, por_results_runs_best$year
  )
  rownames(por_results_runs_best) <- NULL

  cat("\tUsing the following CV best runs: ", paste(cv_results_best, collapse = ", "), "\n")
  cat("\tUsing the following POR best run: ", por_results_best, "\n\n")

  #########################################
  # Format 95th percentile stats
  #########################################

  peak_file <- file.path(
    basin_dir,
    paste0(if (logic_inst) "flow_instantaneous_" else "flow_daily_", basin, ".csv")
  )
  peak_df <- read_csv_df(peak_file)
  peak_th <- cv_high_flow_threshold(peak_df, grid, instantaneous = logic_inst)

  if (logic_inst) {
    cv_95_list <- vector("list", length(unique_cv))
    for (k in seq_along(unique_cv)) {
      fold <- unique_cv[k]
      fold_run <- cv_results_best[k]
      subdaily_valid <- read_csv_df(file.path(basin_dir, fold_run, "validation_6hr_inst.csv"))
      subdaily_valid <- cv_after_warmup(subdaily_valid, grid, instantaneous = TRUE)
      keep <- which(subdaily_valid$flow_cfs >= peak_th)
      subdaily_valid <- subdaily_valid[keep, , drop = FALSE]
      n_sub <- nrow(subdaily_valid)
      subdaily_valid$period <- rep("valid", n_sub)
      subdaily_valid$run <- rep(fold_run, n_sub)
      subdaily_valid$fold <- rep(fold, n_sub)
      cv_95_list[[k]] <- subdaily_valid
    }
    cv_results_runs_best_95th <- rbind_dfs(cv_95_list)

    por_results_runs_best_95th <- read_csv_df(file.path(basin_dir, por_results_best, "optimal_6hr_inst.csv"))
    por_results_runs_best_95th <- cv_after_warmup(por_results_runs_best_95th, grid, instantaneous = TRUE)
    por_results_runs_best_95th$wyear <- ifelse(
      por_results_runs_best_95th$month >= 10L,
      por_results_runs_best_95th$year + 1L,
      por_results_runs_best_95th$year
    )
    keep_por95 <- which(por_results_runs_best_95th$flow_cfs >= peak_th)
    por_results_runs_best_95th <- por_results_runs_best_95th[keep_por95, , drop = FALSE]
    n_por95 <- nrow(por_results_runs_best_95th)
    por_results_runs_best_95th$period <- rep("calb", n_por95)
    por_results_runs_best_95th$run <- rep(por_results_best, n_por95)
    rownames(por_results_runs_best_95th) <- NULL
  } else {
    cv_results_runs_best_95th <- cv_results_runs_best[
      which(cv_results_runs_best$flow_cfs >= peak_th),
      ,
      drop = FALSE
    ]
    por_results_runs_best_95th <- por_results_runs_best[
      which(por_results_runs_best$flow_cfs >= peak_th),
      ,
      drop = FALSE
    ]
  }

  ##############################################
  # CV validation metrics
  ##############################################

  cv_performance <- compute_cv_performance(cv_results_runs_best, cv_results_runs_best_95th, logic_inst)

  ##############################################
  # POR Stationary Bootstrap (vectorized + parallel)
  ##############################################

  wy_tab <- table(por_results_runs_best$wyear)
  wy_population <- sort(as.integer(names(wy_tab)[wy_tab > 360L]))

  cv_wy_sub <- cv_results_runs_best[
    cv_results_runs_best$period == "valid" &
      cv_results_runs_best$month == 1L &
      cv_results_runs_best$day == 1L &
      cv_results_runs_best$year %in% wy_population,
    ,
    drop = FALSE
  ]
  cv_avg_length <- as.integer(round(mean(as.numeric(table(cv_wy_sub$fold))), 0))

  if (!is.finite(cv_avg_length) || cv_avg_length < 1L) {
    cat("\t!!Skipping ", basin, " as no complete post-warmup water years are available for bootstrap!!\n", sep = "")
    return(invisible(NULL))
  }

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
      sys.source(file.path(r_dir_local, "cli.R"), envir = .GlobalEnv)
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
    bs_performance <- rbind_dfs(bs_parallel)
  }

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
    filepath = out_png
  )
  cat("\t", out_png, " saved\n", sep = "")
  # Only perform --cleanup after both CV and POR winners are verified valid
  if (delete_dir) {
    for (d_dir in setdiff(cv_results_dir, cv_results_best)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
    for (d_dir in setdiff(por_results_dir, por_results_best)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
  }
  invisible(out_png)
}

for (bi in seq_along(basins)) {
  # Derive deterministic per-basin seed from base_seed
  basin_seed <- as.integer(((as.numeric(base_seed) + bi - 1) %% (.Machine$integer.max - 1)) + 1)
  process_basin_cv(basins[bi], basin_seed)
}
