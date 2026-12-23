# Preserved pre-archival `dds()` and `ep_dds()` implementations kept strictly
# for side-by-side parity and benchmark verification against the clean-room
# vectorized implementations in R/wrappers.R.
#
# Not sourced by run-controller.R, postprocess.R, or cv-plots.R. Remove once
# parity evaluation is complete prior to final archival if desired.
#
# Original DDS implementation adapted from David Kneis (mcu/R/dds.r), based on
# Tolson & Shoemaker (2007), Water Resources Research 43, W01413.

dds_legacy <- function(fn, p_bounds, f_best, p_best, f_trace, p_trace, c_iter,
                       t_iter = 10000, p_iter = 100, r = 0.2, ...) {
  i <- 1
  worker_seed <- globalenv()$.Random.seed

  while (i < (p_iter + 1)) {
    inds_perturb <- which(stats::runif(nrow(p_bounds)) <= (1 - log(i + c_iter) / log(t_iter)))
    if (length(inds_perturb) == 0) {
      inds_perturb <- sample.int(n = nrow(p_bounds), size = 1)
    }

    p_new <- p_best
    p_new[inds_perturb] <- p_best[inds_perturb] +
      r * (p_bounds$max[inds_perturb] - p_bounds$min[inds_perturb]) *
        stats::rnorm(n = length(inds_perturb), mean = 0, sd = 1)

    inds_out <- inds_perturb[p_new[inds_perturb] < p_bounds$min[inds_perturb]]
    if (length(inds_out) > 0) {
      p_new[inds_out] <- p_bounds$min[inds_out] + (p_bounds$min[inds_out] - p_new[inds_out])
      inds_out <- inds_out[p_new[inds_out] > p_bounds$max[inds_out]]
      if (length(inds_out) > 0) {
        p_new[inds_out] <- p_bounds$min[inds_out]
      }
    }
    inds_out <- inds_perturb[p_new[inds_perturb] > p_bounds$max[inds_perturb]]
    if (length(inds_out) > 0) {
      p_new[inds_out] <- p_bounds$max[inds_out] - (p_new[inds_out] - p_bounds$max[inds_out])
      inds_out <- inds_out[p_new[inds_out] < p_bounds$min[inds_out]]
      if (length(inds_out) > 0) {
        p_new[inds_out] <- p_bounds$max[inds_out]
      }
    }

    f_new <- fn(p_new, ...)
    if (!is.na(f_new[1])) {
      if (f_new[1] <= f_best[1]) {
        f_best <- f_new
        p_best <- p_new
      }
    }

    i <- i + 1
    p_trace <- rbind(p_trace, p_best)
    f_trace <- rbind(f_trace, f_best)
  }

  list(
    f_best = f_best, p_best = p_best, f_trace = f_trace, p_trace = p_trace, seed = worker_seed
  )
}

ep_dds_legacy <- function(fn, p_bounds, t_iter = 1000, n_cores = 2, r = 0.2,
                          seed = NULL, r_dir = NULL, cluster_type = NULL, ...) {
  extra_args <- list(...)
  if (is.null(r_dir)) {
    r_dir <- file.path(getwd(), "R")
  }
  r_dir <- normalizePath(r_dir, winslash = "/", mustWork = FALSE)

  my_cluster <- make_worker_cluster(n_cores, type = cluster_type)
  on.exit(try(parallel::stopCluster(my_cluster), silent = TRUE), add = TRUE)

  if (is.null(seed) || is.na(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  }
  seed <- as.integer(seed)

  # Use the same deterministic stream assignment as ep_dds() so direct
  # parity tests can compare old vs new under identical RNG streams.
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  master_stream <- globalenv()$.Random.seed
  assign(".Random.seed", parallel::nextRNGStream(master_stream), envir = .GlobalEnv)
  parallel::clusterSetRNGStream(cl = my_cluster, iseed = NULL)
  assign(".Random.seed", master_stream, envir = .GlobalEnv)

  parallel::clusterExport(my_cluster, "r_dir", envir = environment())
  parallel::clusterEvalQ(my_cluster, {
    sys.source(file.path(r_dir, "cli.R"), envir = .GlobalEnv)
    sys.source(file.path(r_dir, "metrics.R"), envir = .GlobalEnv)
    assign("obj_funs", load_obj_funs(r_dir, parent_env = .GlobalEnv), envir = .GlobalEnv)
    sys.source(file.path(r_dir, "wrappers.R"), envir = .GlobalEnv)
    NULL
  })

  i <- 0
  p_bounds$initial <- apply(
    data.frame(p_bounds$min, p_bounds$max), 1,
    function(x) stats::runif(1, x[1], x[2])
  )
  p_best <- stats::setNames(p_bounds$initial, p_bounds$name)
  f_best <- do.call(fn, c(list(p_best), extra_args))

  p_trace <- data.frame(matrix(p_best, nrow = 1))
  names(p_trace) <- names(p_best)
  f_trace <- data.frame(matrix(f_best, nrow = 1))
  names(f_trace) <- names(f_best)

  worker_seeds_list <- list()

  while (i < t_iter) {
    if (t_iter == 5000) {
      if (i < round(2 / 5 * t_iter, -2)) {
        p_iter <- 1000
      } else if (i < round(7 / 10 * t_iter, -2)) {
        p_iter <- 500
      } else if (i < round(9 / 10 * t_iter, -2)) {
        p_iter <- 100
      } else {
        p_iter <- 10
      }
    } else {
      if (i < round(2 / 5 * t_iter, -2)) {
        p_iter <- 1000
      } else if (i < round(1 / 2 * t_iter, -2)) {
        p_iter <- 500
      } else if (i < round(4 / 5 * t_iter, -2)) {
        p_iter <- 100
      } else {
        p_iter <- 10
      }
    }

    ep_dds_results <- do.call(
      parallel::clusterCall,
      c(
        list(
          cl = my_cluster,
          fun = dds_legacy,
          fn = fn,
          p_bounds = p_bounds[, c("name", "max", "min")],
          f_best = f_best,
          p_best = p_best,
          f_trace = f_trace,
          p_trace = p_trace,
          c_iter = i,
          t_iter = t_iter,
          p_iter = p_iter,
          r = r
        ),
        extra_args
      )
    )

    f_best_values <- sapply(ep_dds_results, function(x) x$f_best)
    par_best <- which.min(f_best_values)
    f_best <- ep_dds_results[[par_best]]$f_best
    p_best <- ep_dds_results[[par_best]]$p_best
    p_trace <- ep_dds_results[[par_best]]$p_trace
    f_trace <- ep_dds_results[[par_best]]$f_trace

    worker_seeds_list[[as.character(i)]] <- lapply(ep_dds_results, function(x) x$seed)
    i <- i + p_iter
  }

  list(
    f_best = f_best, p_best = p_best, f_trace = f_trace, p_trace = p_trace,
    seeds = worker_seeds_list, seed = seed
  )
}
