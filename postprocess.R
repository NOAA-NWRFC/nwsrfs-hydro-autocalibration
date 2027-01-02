#!/usr/bin/env Rscript

# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information

# Run this script after calibration with --dir pointing to a directory of basins.
# Each selected results directory supplies its saved settings and winning
# parameters. Replay the full basin record once, then use that replay to build
# the outlet and component CSVs and the daily performance plots in that directory.

# Script paths and shared helpers ----------------------------------------------

# Locate the shared R modules relative to the script. This lets callers launch
# Rscript from a different working directory while passing their own --dir.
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

# The replay helpers resolve settings and align model and observation records.
# The plotting helpers consume the daily tables and use the shared metrics.
source(file.path(R_DIR, "cli.R"))
source(file.path(R_DIR, "inputs.R"))
source(file.path(R_DIR, "run_settings.R"))
source(file.path(R_DIR, "model_run.R"))
source(file.path(R_DIR, "reports.R"))
source(file.path(R_DIR, "metrics.R"))
source(file.path(R_DIR, "plots.R"))

# Command-line selection -------------------------------------------------------

# Both selectors accept several names. Run names are relative to each basin,
# so one --run list can select the corresponding directories across basins.
cli_spec <- list(
  list(name = "dir", long = "--dir", short = "-d", type = "character", default = NA_character_,
       help = "Input directory path containing basin directories"),
  list(name = "basins", long = "--basins", short = "-b", type = "character", default = NA_character_,
       nargs = Inf, help = "Basins to run"),
  list(name = "run", long = "--run", short = "-r", type = "character", default = NA_character_,
       nargs = Inf, help = "Output directories to postprocess")
)

args <- parse_cli_args(cli_spec, description = "Auto-calibration postprocessor", prog = "postprocess.R")

output_dir <- args$dir
basins <- args$basins
run_dirs <- args$run

# The basin collection supplies both the model inputs and the run directories
# where reports will be written. Check it before discovering any basins.
if (is.na(output_dir) || !nzchar(output_dir)) stop("--dir is required, exiting", call. = FALSE)
if (!dir.exists(output_dir)) stop(output_dir, " does not exist, exiting", call. = FALSE)

# Plot output ------------------------------------------------------------------

# Accept a daily table with date columns and finite observed/simulated pairs.
# The caller chooses the period and applies eligibility before passing it here.
output_plots <- function(x, p_path) {
  dir.create(p_path, showWarnings = FALSE)
  if (nrow(x) == 0L) {
    # A withheld period can have model results but no eligible observations.
    # Its CSVs remain useful even when plots cannot be drawn.
    message("No complete daily obs/sim pairs for ", p_path, "; skipping plots")
    return(invisible(NULL))
  }
  plot_scatter(x, file.path(p_path, "scatter.pdf"))
  plot_annual_hydrographs(x, file.path(p_path, "annual_hydrographs.pdf"))
  plot_daily_cyclical(x, file.path(p_path, "daily_cyclical.pdf"))
  plot_monthly(x, file.path(p_path, "monthly.pdf"))
}

# Replay and reporting ---------------------------------------------------------

# With no basin filter, inspect the immediate subdirectories. cv_plots is the
# cross-basin output directory created by cv-plots.R.
basins <- if (all(is.na(basins))) {
  dirs <- list.dirs(output_dir, full.names = FALSE, recursive = FALSE)
  dirs[dirs != "cv_plots"]
} else {
  basins
}

for (basin in basins) {
  basin_dir <- file.path(output_dir, basin)
  # Discover controller results by default. Explicit --run names replace this
  # list so the caller can process a subset of saved winners.
  results_dirs <- list.files(basin_dir, pattern = "^results_")
  if (!all(is.na(run_dirs))) results_dirs <- run_dirs

  for (results_dir in results_dirs) {
    output_path <- file.path(basin_dir, results_dir)
    # A run selected by name may exist in only some of the requested basins.
    if (!dir.exists(output_path)) {
      message("Results dir ", output_path, " does not exist, skipping")
      next
    }
    # Skip folders without the saved settings that identify a calibration run.
    if (!file.exists(file.path(output_path, "run_settings.txt"))) next

    cat("Postprocessing results:", output_path, "\n")

    # Read settings inside the run loop. Neighbouring runs can have different
    # streamflow timing or monthly forcing selections, and basin timesteps can
    # differ. Replay checks the saved timestep against the model and resolves
    # the CV fold before returning the outlet tables, complete grid and masks.
    #
    # Document the dormant partial-record climatology path in the archival
    # notes. The public replay API in nwsrfsr 1.1.1 has no climo argument.
    replay <- prepare_outlet_replay(basin_dir, results_dir)

    # Calculate the active component diagnostics on the complete record so
    # storage and routing carry across fold boundaries. The report helper then
    # partitions CV tables by timestamp or date as appropriate and names
    # instantaneous files and unit hydrographs for the native timestep.
    # Finish preparing the tables before writing any report for this run so
    # validation or diagnostic errors cannot leave a partially updated set.
    reports <- prepare_replay_reports(replay)
    for (filename in names(reports)) {
      # The shared writer keeps CSV fields unquoted and writes missing values as NA.
      write_csv_df(reports[[filename]], file.path(output_path, filename))
    }

    # The CSVs include warmup for diagnostics. Plot inputs use finite daily
    # pairs after the same full-record warmup cutoff in both periods.
    output_plots(report_plot_pairs(replay), file.path(output_path, "plots"))
    # Only a resolved CV fold has a withheld period and a validation plot set.
    if (!is.null(replay$fold)) {
      output_plots(report_plot_pairs(replay, validation = TRUE), file.path(output_path, "plots_valid"))
    }
  }
}
