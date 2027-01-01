#!/usr/bin/env Rscript

# Run the complete archival test suite (zero external test framework deps).
#
# Usage (from anywhere):
#   Rscript tests/run-tests.R
#   NWSRFS_TEST_CONFIGURATIONS=1 Rscript tests/run-tests.R
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

.tests_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    normalizePath(dirname(sub("^--file=", "", file_arg[1L])), winslash = "/", mustWork = FALSE)
  } else {
    normalizePath(file.path(getwd(), "tests"), winslash = "/", mustWork = FALSE)
  }
})

REPO_ROOT <- normalizePath(dirname(.tests_dir), winslash = "/", mustWork = FALSE)
R_DIR <- file.path(REPO_ROOT, "R")

source(file.path(R_DIR, "cli.R"))
source(file.path(R_DIR, "inputs.R"))
source(file.path(R_DIR, "parameters.R"))
source(file.path(R_DIR, "run_settings.R"))
source(file.path(R_DIR, "model_run.R"))
source(file.path(R_DIR, "reports.R"))
source(file.path(R_DIR, "cluster.R"))
source(file.path(R_DIR, "metrics.R"))
source(file.path(R_DIR, "optimizer.R"))
source(file.path(R_DIR, "plots.R"))
obj_funs <- load_obj_funs(R_DIR)
source(file.path(.tests_dir, "test-helpers.R"))

cat("=============================================================\n")
cat("NWRFC Autocalibration Test Suite\n")
cat(sprintf("R %s | nwsrfsr %s | platform: %s\n",
            paste(R.version$major, R.version$minor, sep = "."),
            as.character(utils::packageVersion("nwsrfsr")),
            R.version$platform))
cat("=============================================================\n")

t0 <- proc.time()["elapsed"]

test_files <- c(
  "test-cli.R",
  "test-inputs.R",
  "test-parameters.R",
  "test-run-settings.R",
  "test-model-run.R",
  "test-reports.R",
  "test-objfun.R",
  "test-candidates.R",
  "test-optimizer.R",
  "test-postprocess.R",
  "test-cv-plots.R",
  "test-cwd-and-plots.R"
)

if (identical(Sys.getenv("NWSRFS_TEST_CONFIGURATIONS"), "1")) {
  test_files <- c(test_files, "test-configurations.R")
}

for (tf in test_files) {
  source(file.path(.tests_dir, tf))
}

elapsed <- unname(proc.time()["elapsed"] - t0)
cat("\n=============================================================\n")
cat(sprintf("Summary: %d passed, %d failed (%.1fs)\n",
            .test_state$passed, .test_state$failed, elapsed))
if (.test_state$failed > 0L) {
  cat("Failures:\n")
  for (f in .test_state$failures) cat("  - ", f, "\n", sep = "")
  quit(status = 1L)
}
cat("=============================================================\n")
