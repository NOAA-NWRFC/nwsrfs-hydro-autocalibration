#!/usr/bin/env Rscript

# Written by Geoffrey Walters and Cameron Bracken (2025-2026)
# Please see the LICENSE file for license information

# Run after postprocess.R with --dir pointing to a directory of basins.
# For each basin, check the saved settings, choose a winner for each CV fold
# and for the period of record (POR), then compare validation metrics against
# bootstrap samples from the POR winner. Write one plot per basin. With
# --cleanup, remove losing runs only after this comparison succeeds.

# Script paths and options -----------------------------------------------------

# Locate shared modules relative to the script so the main process and local
# workers can load the same code when the command runs outside the repository.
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

source(file.path(R_DIR, "cli.R"))
source(file.path(R_DIR, "inputs.R"))
source(file.path(R_DIR, "run_settings.R"))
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
# Resolve the base seed once and print it so the same command can be repeated.
base_seed <- if (is.na(args$seed)) sample.int(.Machine$integer.max, 1L) else as.integer(args$seed)
cat(sprintf("CV bootstrap settings: n_boot = %d, cores = %d, seed = %d\n",
            n_boot, n_cores, base_seed))

plot_dir <- file.path(runs_dir, "cv_plots")

# Without --basins, use the immediate children of --dir. Exclude the shared
# plot output directory whether discovery is automatic or explicit.
basins <- if (all(is.na(basins))) {
  dirs <- list.dirs(runs_dir, full.names = FALSE, recursive = FALSE)
  dirs[dirs != "cv_plots"]
} else {
  basins[basins != "cv_plots"]
}

# Run discovery and scoring helpers -------------------------------------------

# Inspect a run directory beneath basin_dir. Return parsed settings and
# timestep-specific filenames for a complete run, NULL for an incomplete
# run, or an issue message when the exports exist but metadata is unusable.
read_cv_results_run <- function(basin_dir, run_dir) {
  path <- file.path(basin_dir, run_dir)
  # A CV run needs both calibration and validation exports. A POR run has
  # only the optimal tables. Header-only CSVs still describe an empty split.
  cv <- startsWith(run_dir, "results_cv_")
  daily <- c("optimal_daily.csv", if (cv) "validation_daily.csv")
  settings_path <- file.path(path, "run_settings.txt")
  files <- list.files(path)
  info <- file.info(file.path(path, files))
  csvs <- files[!is.na(info$isdir) & !info$isdir & info$size > 0L]

  # Detect the presence of instantaneous exports before parsing settings, so
  # a malformed header in a still-incomplete run does not block other runs.
  optimal <- sub("^optimal_", "", grep("^optimal_[0-9]+hr_inst[.]csv$", csvs, value = TRUE))
  validation <- sub("^validation_", "", grep("^validation_[0-9]+hr_inst[.]csv$", csvs, value = TRUE))
  has_inst <- if (cv) length(intersect(optimal, validation)) > 0L else length(optimal) > 0L
  if (!all(daily %in% csvs) || !has_inst || !file.exists(settings_path)) {
    cat("\tNot using ", run_dir, " as no postprocessing files\n", sep = "")
    return(NULL)
  }

  settings <- tryCatch(read_run_settings(settings_path), error = identity)
  if (inherits(settings, "error")) return(list(issue = conditionMessage(settings)))
  # Use the same filename convention as postprocess.R, including the legacy
  # six-hour default applied by the settings reader.
  filenames <- run_output_filenames(settings$dt_hours)
  required <- filenames[c("optimal_inst", if (cv) "validation_inst")]
  if (!all(required %in% csvs)) {
    # A full set of exports exists at another cadence. Treat this as a
    # metadata mismatch so a stale set of reports cannot bypass the guard.
    found <- if (cv) intersect(optimal, validation) else optimal
    return(list(issue = paste0(run_dir, ": saved dt_hours=", settings$dt_hours,
                              "; instantaneous exports use ", paste(found, collapse = ", "))))
  }
  list(settings = settings, filenames = filenames)
}

# Divide the requested draws as evenly as possible. If there are fewer draws
# than requested workers, drop zero-draw assignments before starting workers.
split_boot_counts <- function(total, n_workers) {
  base_n <- total %/% n_workers
  rem <- total %% n_workers
  counts <- rep(base_n, n_workers)
  if (rem > 0L) counts[seq_len(rem)] <- counts[seq_len(rem)] + 1L
  counts[counts > 0L]
}

# Score one run and period by adding the normalized Kling–Gupta efficiency
# (NKGE) for each calendar month. An empty period has no ranking score.
monthly_nkge_sum <- function(df) {
  if (!nrow(df)) return(NA_real_)
  sum(vapply(unique(df$month), function(m) {
    sm <- df[df$month == m, , drop = FALSE]
    1 / (2 - KGE(sm$sim_flow_cfs, sm$flow_cfs))
  }, numeric(1L)))
}

# Compare the saved runs for one basin using its bootstrap seed. Return the
# plot path on success or NULL when no comparison can be made for the basin.
process_basin_cv <- function(basin, basin_seed) {
  cat(basin, "\n")

  basin_dir <- file.path(runs_dir, basin)
  results_dirs <- list.files(basin_dir, pattern = "^results_(por_|cv_[0-9]+_)")
  results_dirs <- results_dirs[dir.exists(file.path(basin_dir, results_dirs))]
  runs <- setNames(lapply(results_dirs, function(d) read_cv_results_run(basin_dir, d)), results_dirs)
  runs <- Filter(Negate(is.null), runs)

  # Compare every complete run before choosing winners. A conflict in a second
  # run for the same fold is just as important as a conflict with the POR run.
  issues <- unlist(lapply(runs, `[[`, "issue"), use.names = FALSE)
  if (!length(issues) && length(runs)) {
    issues <- cv_run_settings_issues(lapply(runs, `[[`, "settings"))
  }
  if (length(issues)) {
    # Exit before ranking, plotting or cleanup. The outer loop continues with
    # the next basin, whose runs can have a different compatible configuration.
    warning("Skipping basin ", basin, " because run compatibility could not be verified for ",
            paste(names(runs), collapse = ", "), ". Preserving all results directories.\n  ",
            paste(issues, collapse = "\n  "), call. = FALSE, immediate. = TRUE)
    return(invisible(NULL))
  }

  cv_results_dir <- grep("^results_cv_", names(runs), value = TRUE)
  if (!length(cv_results_dir)) {
    cat("\t!!Skipping ", basin, " as no CV runs available!!\n", sep = "")
    return(invisible(NULL))
  }
  unique_cv <- unique(vapply(strsplit(cv_results_dir, "_", fixed = TRUE), function(x) x[3L], character(1L)))

  por_results_dir <- grep("^results_por_", names(runs), value = TRUE)
  if (!length(por_results_dir)) {
    cat("\t!!Skipping ", basin, " as no POR runs available!!\n", sep = "")
    return(invisible(NULL))
  }

  # Resolve an instantaneous export using the settings for its own run.
  read_inst <- function(run_dir, key) {
    read_csv_df(file.path(basin_dir, run_dir, runs[[run_dir]]$filenames[[key]]))
  }
  # An objective ending in _NULL has its instantaneous component disabled.
  logic_inst <- !grepl("_NULL$", runs[[por_results_dir[1L]]]$settings$objective_function)

  # Recover each run's full timeline before ranking any of them. A bad grid
  # in a competitor would make selection and cleanup unsafe for this basin.
  grids <- setNames(lapply(names(runs), function(run_dir) {
    tryCatch({
      settings <- runs[[run_dir]]$settings
      optimal <- read_inst(run_dir, "optimal_inst")
      validation <- if (run_dir %in% cv_results_dir) read_inst(run_dir, "validation_inst")
      recover_cv_scoring_grid(optimal, settings$dt_hours, settings, validation)
    }, error = identity)
  }), names(runs))
  invalid <- vapply(grids, inherits, logical(1L), "error")
  if (any(invalid)) {
    invalid_grids <- grids[invalid]
    details <- paste0(names(invalid_grids), ": ", vapply(invalid_grids, conditionMessage, character(1L)))
    warning("Skipping basin ", basin, " because of invalid instantaneous grids. ",
            "Preserving all results directories.\n  ", paste(details, collapse = "\n  "),
            call. = FALSE, immediate. = TRUE)
    return(invisible(NULL))
  }

  # Rank CV and period-of-record runs

  # Keep the run, fold and period labels when stacking the daily tables. The
  # imputation flag is report metadata and is not an input to these metrics.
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
      # Both periods use the cutoff from this run's reconstructed timeline.
      cv_results_runs_list[[fold_run]] <- cv_after_warmup(rbind(calib, valid), grids[[fold_run]])
    }
  }
  cv_results_runs <- rbind_dfs(cv_results_runs_list)

  # Rank competitors within each fold by the sum of calibration and validation
  # monthly NKGE scores. With multiple competitors, the validation period
  # contributes to selecting the run whose validation metrics are reported.
  cv_results_best <- character(length(unique_cv))
  cv_losing_runs <- vector("list", length(unique_cv))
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
    cv_losing_runs[[k]] <- setdiff(f_runs[finite_idx], cv_results_best[k])
  }
  cv_results_runs_best <- cv_results_runs[cv_results_runs$run %in% cv_results_best, , drop = FALSE]
  rownames(cv_results_runs_best) <- NULL

  por_results_runs_list <- lapply(por_results_dir, function(por_run) {
    calib <- read_csv_df(file.path(basin_dir, por_run, "optimal_daily.csv"))
    if ("imputed" %in% names(calib)) calib$imputed <- NULL
    calib$period <- rep("calb", nrow(calib))
    calib$run <- rep(por_run, nrow(calib))
    cv_after_warmup(calib, grids[[por_run]])
  })
  por_results_runs <- rbind_dfs(por_results_runs_list)

  # POR has no withheld period. Select the highest finite monthly NKGE sum on
  # its eligible daily record to serve as the bootstrap reference.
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

  # Select high flows and calculate validation metrics

  # Estimate one observed 95th-percentile threshold on the eligible POR
  # winner's timeline. Clean the raw observations before their keys are
  # matched, so duplicates and negative flows cannot bias that threshold.
  peak_file <- file.path(
    basin_dir,
    paste0(if (logic_inst) "flow_instantaneous_" else "flow_daily_", basin, ".csv")
  )
  por_grid <- grids[[por_results_best]]
  peak_th <- NA_real_
  q95_reason <- NULL
  if (file.exists(peak_file)) {
    peak_df <- clean_observed_outlet(read_csv_df(peak_file), basin, peak_file)
    peak_th <- cv_high_flow_threshold(peak_df, por_grid, instantaneous = logic_inst)
    if (is.na(peak_th)) q95_reason <- "no finite eligible observations to estimate Q95"
  } else {
    # Missing observations leave this threshold unavailable. The empty Q95
    # subsets then carry no pairs, while daily validation can still proceed.
    q95_reason <- paste("observation file is missing:", basename(peak_file))
  }

  if (logic_inst) {
    # Load the selected runs' instantaneous flows only when the objective
    # includes them. Keep validation rows for CV and the full eligible POR.
    cv_95_list <- vector("list", length(unique_cv))
    for (k in seq_along(unique_cv)) {
      fold <- unique_cv[k]
      fold_run <- cv_results_best[k]
      subdaily_valid <- read_inst(fold_run, "validation_inst")
      subdaily_valid <- cv_after_warmup(subdaily_valid, grids[[fold_run]], instantaneous = TRUE)
      keep <- which(subdaily_valid$flow_cfs >= peak_th)
      subdaily_valid <- subdaily_valid[keep, , drop = FALSE]
      n_sub <- nrow(subdaily_valid)
      subdaily_valid$period <- rep("valid", n_sub)
      subdaily_valid$run <- rep(fold_run, n_sub)
      subdaily_valid$fold <- rep(fold, n_sub)
      cv_95_list[[k]] <- subdaily_valid
    }
    cv_results_runs_best_95th <- rbind_dfs(cv_95_list)

    por_results_runs_best_95th <- read_inst(por_results_best, "optimal_inst")
    por_results_runs_best_95th <- cv_after_warmup(por_results_runs_best_95th, por_grid, instantaneous = TRUE)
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
    # For a daily-only objective, the already filtered daily reports provide
    # both sets of high-flow pairs without reading instantaneous observations.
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

  # The metrics shown for CV use the withheld period of each selected run.
  cv_performance <- compute_cv_performance(cv_results_runs_best, cv_results_runs_best_95th,
                                           logic_inst, basin, q95_reason)

  # Bootstrap the period-of-record reference

  # Use the existing coverage rule to build the POR sampling pool. October
  # through December are assigned to the following water year above.
  wy_tab <- table(por_results_runs_best$wyear)
  wy_population <- sort(as.integer(names(wy_tab)[wy_tab > 360L]))

  # Estimate the typical validation length by counting January 1 dates in
  # eligible years for each fold, then rounding the mean fold count.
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

  # Prepare reusable water-year summaries once so each draw can combine
  # statistics without rebuilding daily flow tables.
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

    # Allocate reproducible worker streams from the basin seed while keeping
    # the first stream on the main process.
    RNGkind("L'Ecuyer-CMRG")
    set.seed(basin_seed)
    master_stream <- globalenv()$.Random.seed
    assign(".Random.seed", parallel::nextRNGStream(master_stream), envir = .GlobalEnv)
    parallel::clusterSetRNGStream(cl = my_cluster, iseed = NULL)
    assign(".Random.seed", master_stream, envir = .GlobalEnv)

    # Load worker dependencies by absolute path. Workers receive the prepared
    # statistics and their draw count, with no basin discovery or file reads.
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

  # Write the comparison and optionally clean up

  # Include the selected directory names in the caption for traceability.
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
  # Cleanup is only reached after successful comparison and plotting. Its
  # scope is the compatible losing runs that had finite scores. A run with
  # no finite score was ineligible for selection and is kept for inspection.
  if (delete_dir) {
    for (d_dir in unlist(cv_losing_runs, use.names = FALSE)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
    for (d_dir in setdiff(por_run_names[por_finite_idx], por_results_best)) {
      unlink(file.path(basin_dir, d_dir), recursive = TRUE, force = TRUE)
    }
  }
  invisible(out_png)
}

for (bi in seq_along(basins)) {
  # Give each basin a deterministic seed based on its position in the request.
  # Skipping a basin does not consume draws that affect the next basin's seed.
  basin_seed <- as.integer(((as.numeric(base_seed) + bi - 1) %% (.Machine$integer.max - 1)) + 1)
  process_basin_cv(basins[bi], basin_seed)
}
