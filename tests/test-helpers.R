# Minimal zero-dependency test harness for the archival test suite.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

.test_state <- new.env(parent = emptyenv())
.test_state$passed <- 0L
.test_state$failed <- 0L
.test_state$failures <- character(0L)

test_that <- function(desc, code) {
  err <- tryCatch(
    {
      force(code)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (is.null(err)) {
    .test_state$passed <- .test_state$passed + 1L
    cat(sprintf("  [PASS] %s\n", desc))
  } else {
    .test_state$failed <- .test_state$failed + 1L
    msg <- sprintf("%s: %s", desc, err)
    .test_state$failures <- c(.test_state$failures, msg)
    cat(sprintf("  [FAIL] %s\n         %s\n", desc, err))
  }
  invisible(is.null(err))
}

expect_true <- function(cond, info = "") {
  if (!isTRUE(cond)) {
    stop(paste0("Expected TRUE", if (nzchar(info)) paste0(" (", info, ")") else ""), call. = FALSE)
  }
  invisible(TRUE)
}

expect_false <- function(cond, info = "") {
  if (!identical(cond, FALSE)) {
    stop(paste0("Expected FALSE", if (nzchar(info)) paste0(" (", info, ")") else ""), call. = FALSE)
  }
  invisible(TRUE)
}

expect_identical <- function(actual, expected, info = "") {
  if (!identical(actual, expected)) {
    stop(sprintf(
      "Not identical%s:\n  actual:   %s\n  expected: %s",
      if (nzchar(info)) paste0(" (", info, ")") else "",
      paste(utils::capture.output(utils::str(actual)), collapse = " "),
      paste(utils::capture.output(utils::str(expected)), collapse = " ")
    ), call. = FALSE)
  }
  invisible(TRUE)
}

expect_equal <- function(actual, expected, tolerance = 1e-12, info = "") {
  res <- all.equal(actual, expected, tolerance = tolerance, check.attributes = FALSE)
  if (!isTRUE(res)) {
    stop(sprintf(
      "Not equal (tol = %g)%s: %s",
      tolerance,
      if (nzchar(info)) paste0(" (", info, ")") else "",
      paste(res, collapse = "; ")
    ), call. = FALSE)
  }
  invisible(TRUE)
}

expect_error <- function(expr, pattern = NULL) {
  err <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (is.null(err)) {
    stop("Expected an error, but expression succeeded", call. = FALSE)
  }
  if (!is.null(pattern) && !grepl(pattern, err, ignore.case = TRUE)) {
    stop(sprintf("Error message '%s' did not match pattern '%s'", err, pattern), call. = FALSE)
  }
  invisible(TRUE)
}

#' Copy only tracked input files for a basin into a temporary directory
#' (never mutates the repository's runs/ directory).
copy_basin_inputs <- function(repo_root, zone_dir, basin, dest_parent) {
  src <- file.path(repo_root, "runs", zone_dir, basin)
  dst <- file.path(dest_parent, basin)
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  csvs <- list.files(src, pattern = "\\.csv$", full.names = TRUE)
  ok <- file.copy(csvs, dst, overwrite = TRUE)
  if (!all(ok)) stop("Failed to copy basin CSV inputs for ", basin, call. = FALSE)
  dst
}

#' Run an Rscript command cleanly across platforms (Windows/macOS/Linux).
run_rscript <- function(args, wd = NULL, env = character(0L)) {
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  old_wd <- getwd()
  if (!is.null(wd)) {
    setwd(wd)
    on.exit(setwd(old_wd), add = TRUE)
  }

  # Set child environment variables via Sys.setenv() rather than system2(..., env = ...),
  # because base::system2() on Windows only supports env for commands that accept
  # VAR=VAL command-line arguments and fails with status 5 on Rscript.exe.
  if (length(env) > 0L) {
    if (!is.null(names(env)) && all(nzchar(names(env)))) {
      env_names <- names(env)
      env_vals <- unname(as.character(env))
    } else {
      eq_pos <- regexpr("=", env, fixed = TRUE)
      if (any(eq_pos < 2L)) stop("Invalid env specification in run_rscript()", call. = FALSE)
      env_names <- substr(env, 1L, eq_pos - 1L)
      env_vals <- substr(env, eq_pos + 1L, nchar(env))
    }
    old_env <- Sys.getenv(env_names, unset = NA_character_, names = TRUE)
    do.call(Sys.setenv, as.list(stats::setNames(env_vals, env_names)))
    on.exit({
      to_unset <- names(old_env)[is.na(old_env)]
      to_restore <- old_env[!is.na(old_env)]
      if (length(to_unset) > 0L) Sys.unsetenv(to_unset)
      if (length(to_restore) > 0L) do.call(Sys.setenv, as.list(to_restore))
    }, add = TRUE)
  }

  out <- suppressWarnings(system2(rscript, args = shQuote(args), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  list(status = as.integer(status), output = out)
}
