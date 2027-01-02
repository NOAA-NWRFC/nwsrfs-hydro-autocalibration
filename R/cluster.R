# Worker cluster construction, shared by the EDDS optimizer in R/optimizer.R and
# the cross validation bootstrap in cv-plots.R.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

#' Build the worker cluster.
#'
#' FORK on Linux and macOS, which is cheaper because workers inherit the
#' master's memory, and PSOCK on Windows, which has no fork.
#'
#' Since R 4.0 makePSOCKcluster starts every worker at once by default. It is
#' faster, but a worker occasionally fails to connect, and the master then sits
#' out the full connection timeout, several minutes, before giving up and taking
#' the calibration with it. Starting the workers one at a time avoids that. The
#' extra cost is roughly a second at the start of a run that takes hours.
#'
#' Set `type = "PSOCK"` or environment variable `NWSRFS_CLUSTER_TYPE=PSOCK` to
#' exercise the Windows backend on Linux or macOS.
#'
#' @param n_cores number of workers to start
#' @param type cluster type, defaults to `NWSRFS_CLUSTER_TYPE` if set, otherwise
#'   the platform default (`"PSOCK"` on Windows, `"FORK"` on Unix).
make_worker_cluster <- function(n_cores, type = NULL) {
  if (is.null(type)) {
    env_type <- Sys.getenv("NWSRFS_CLUSTER_TYPE", unset = "")
    if (nzchar(env_type)) {
      type <- toupper(trimws(env_type))
    } else {
      type <- if (.Platform$OS.type == "windows") "PSOCK" else "FORK"
    }
  } else {
    type <- toupper(trimws(type))
  }

  if (!type %in% c("FORK", "PSOCK")) {
    stop("Cluster type must be 'FORK' or 'PSOCK', got: ", type, call. = FALSE)
  }
  if (identical(type, "FORK") && .Platform$OS.type == "windows") {
    stop("Windows does not support FORK clusters; use PSOCK", call. = FALSE)
  }

  if (identical(type, "PSOCK")) {
    parallel::makeCluster(n_cores, type = "PSOCK", setup_strategy = "sequential")
  } else {
    parallel::makeCluster(n_cores, type = type)
  }
}
