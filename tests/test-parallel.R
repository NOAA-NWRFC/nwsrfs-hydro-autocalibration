#!/usr/bin/env Rscript

# Checks the parallel backend that ep_dds() in R/wrappers.R and the bootstrap in
# cv-plots.R rely on. Both pick FORK on Linux and macOS and PSOCK on Windows,
# then source the local R/ modules on each worker via absolute paths so the
# scripts work from any working directory and on Windows PSOCK workers.
#
# Run from the repository root, or pass the absolute script path from elsewhere.
#
#   Rscript tests/test-parallel.R
#   Rscript tests/test-parallel.R PSOCK
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

.script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    normalizePath(dirname(sub("^--file=", "", file_arg[1L])), winslash = "/", mustWork = FALSE)
  } else {
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
})
R_DIR <- file.path(dirname(.script_dir), "R")

source(file.path(R_DIR, "cli.R"))
source(file.path(R_DIR, "cluster.R"))
source(file.path(R_DIR, "metrics.R"))

failures <- 0L
checks <- 0L

check <- function(label, ok, detail = "") {
  checks <<- checks + 1L
  if (!isTRUE(ok)) failures <<- failures + 1L
  cat(sprintf(
    "  %-48s %s%s\n", label, if (isTRUE(ok)) "ok" else "FAIL",
    if (nzchar(detail)) paste0("  (", detail, ")") else ""
  ))
}

cat("platform: ", R.version$platform, " (", .Platform$OS.type, ")\n", sep = "")
cat("cores detected: ", parallel::detectCores(), "\n", sep = "")
cat("working dir: ", getwd(), "\n\n", sep = "")

expected <- if (.Platform$OS.type == "windows") "PSOCK" else "FORK"

forced <- commandArgs(trailingOnly = TRUE)[1L]
if (!is.na(forced)) {
  forced <- toupper(forced)
  if (!forced %in% c("FORK", "PSOCK")) stop("cluster type must be FORK or PSOCK", call. = FALSE)
  if (forced == "FORK" && .Platform$OS.type == "windows") {
    stop("Windows has no FORK cluster, nothing to force", call. = FALSE)
  }
  os_type <- forced
  cat("forcing ", os_type, " (platform default is ", expected, ")\n\n", sep = "")
} else {
  os_type <- NULL
}

n_cores <- max(2L, min(2L, parallel::detectCores()))

cat("=== worker startup ===\n")
my_cluster <- make_worker_cluster(n_cores, type = os_type)
on.exit(try(parallel::stopCluster(my_cluster), silent = TRUE), add = TRUE)
actual <- if (inherits(my_cluster[[1L]], "forknode")) "FORK" else "PSOCK"
check(
  "cluster started", inherits(my_cluster, "cluster"),
  paste(n_cores, actual, "workers")
)
check(
  paste0("cluster type is ", if (is.null(os_type)) expected else os_type),
  identical(actual, if (is.null(os_type)) expected else os_type), actual
)

# Deterministic L'Ecuyer-CMRG streams matching ep_dds() and cv-plots.R
RNGkind("L'Ecuyer-CMRG")
set.seed(2026L)
master_stream <- globalenv()$.Random.seed
assign(".Random.seed", parallel::nextRNGStream(master_stream), envir = .GlobalEnv)
parallel::clusterSetRNGStream(cl = my_cluster, iseed = NULL)
assign(".Random.seed", master_stream, envir = .GlobalEnv)

# Exact worker bootstrap performed by ep_dds() (absolute paths, zero box)
r_dir_local <- R_DIR
parallel::clusterExport(my_cluster, "r_dir_local", envir = environment())
boot <- try(
  parallel::clusterEvalQ(my_cluster, {
    sys.source(file.path(r_dir_local, "cli.R"), envir = .GlobalEnv)
    sys.source(file.path(r_dir_local, "metrics.R"), envir = .GlobalEnv)
    assign("obj_funs", load_obj_funs(r_dir_local, parent_env = .GlobalEnv), envir = .GlobalEnv)
    sys.source(file.path(r_dir_local, "wrappers.R"), envir = .GlobalEnv)
    TRUE
  }),
  silent = TRUE
)
check(
  "workers sourced R/ modules via absolute paths", !inherits(boot, "try-error"),
  if (inherits(boot, "try-error")) trimws(as.character(boot)) else ""
)

cat("\n=== worker execution ===\n")
worker_task <- function() {
  obs <- c(10, 12, 9, 14, 11, 13, 8, 15)
  sim <- obs * 1.1
  df <- data.frame(sim_flow_cfs = sim, flow_cfs = obs)
  list(
    pid = Sys.getpid(),
    seed = globalenv()$.Random.seed,
    nse = NSE(sim, obs),
    obj = obj_funs[["kge_NULL_obj"]](df, NULL),
    uh_ok = is.numeric(nwsrfsr::uh2p_get_scale(2, 6, 1))
  )
}
res <- try(parallel::clusterCall(my_cluster, worker_task), silent = TRUE)
check(
  "workers ran local metrics, obj_funs, and nwsrfsr", !inherits(res, "try-error"),
  if (inherits(res, "try-error")) trimws(as.character(res)) else ""
)

if (!inherits(res, "try-error")) {
  worker_nse <- vapply(res, function(x) x$nse, numeric(1L))
  master_nse <- NSE(
    c(10, 12, 9, 14, 11, 13, 8, 15) * 1.1,
    c(10, 12, 9, 14, 11, 13, 8, 15)
  )
  check(
    "worker NSE matches master",
    isTRUE(all.equal(unname(worker_nse), rep(master_nse, length(worker_nse)))),
    sprintf("%.6f", master_nse)
  )

  check(
    "workers loaded compiled nwsrfsr functions",
    all(vapply(res, function(x) isTRUE(x$uh_ok), logical(1L)))
  )

  seeds <- vapply(res, function(x) paste(x$seed, collapse = ","), character(1L))
  master_key <- paste(master_stream, collapse = ",")
  check(
    "each worker has a distinct RNG stream",
    length(unique(c(master_key, seeds))) == length(seeds) + 1L,
    sprintf("%d streams across %d workers + master", length(unique(c(master_key, seeds))), length(seeds))
  )

  kinds <- unique(vapply(res, function(x) x$seed[1L], integer(1L)))
  check(
    "workers use L'Ecuyer-CMRG", all(kinds %% 100L == 7L),
    paste(kinds, collapse = ", ")
  )
}

cat("\n=== teardown ===\n")
stopped <- try(parallel::stopCluster(my_cluster), silent = TRUE)
check("cluster stopped", !inherits(stopped, "try-error"))

cat(sprintf("\n%d checks, %d failures\n", checks, failures))
if (failures > 0L) quit(status = 1L)
