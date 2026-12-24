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
source(file.path(R_DIR, "metrics.R"))
source(file.path(R_DIR, "wrappers.R"))
source(file.path(R_DIR, "plots.R"))

##############################################################################
# !!To ensure correct parameter/forcings/upstream flow get mapped correctly to
# intended zone/process. The default or optimal parameter file, forcing list, and
# upstream flow list MUST be alphabetized by zone or basin names prior to calling
# wrappers.R or nwsrfsr functions.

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

if (is.na(output_dir) || !nzchar(output_dir)) stop("--dir is required, exiting", call. = FALSE)
if (!dir.exists(output_dir)) stop(output_dir, " does not exist, exiting", call. = FALSE)

results_dir_prefix <- "results"
plot_dir <- "plots"
plot_dir_valid <- "plots_valid"
dt_hours <- 6L

# Full simulation for a calibration of a partial period of full record
full_sim_for_partial_calb <- FALSE
partial_calb_por <- NULL # c(2002, 2030)

# Helper to replace trailing _1, _2, ... state suffixes with _ZONE names safely
rename_indexed_cols <- function(nms, labels) {
  out <- nms
  # Iterate in reverse so _10 is replaced before _1
  for (k in rev(seq_along(labels))) {
    out <- gsub(paste0("_", k, "$"), paste0("_", labels[k]), out)
  }
  out
}

# Helper for CSV writes matching standard NA and logical formatting
write_table_csv <- function(df, path) {
  write_csv_df(df, path)
}

output_plots <- function(x, p_path) {
  if (is.null(x) || nrow(x) == 0L) {
    message("No complete daily obs/sim pairs for ", p_path, "; skipping plots")
    return(invisible(NULL))
  }
  plot_scatter(x, file.path(p_path, "scatter.pdf"))
  plot_annual_hydrographs(x, file.path(p_path, "annual_hydrographs.pdf"))
  plot_daily_cyclical(x, file.path(p_path, "daily_cyclical.pdf"))
  plot_monthly(x, file.path(p_path, "monthly.pdf"))
}

# Check if the user specified basins; otherwise run all subdirectories except cv_plots
basins <- if (all(is.na(basins))) {
  dirs <- list.dirs(output_dir, full.names = FALSE, recursive = FALSE)
  dirs[dirs != "cv_plots"]
} else {
  basins
}

for (basin in basins) {
  basin_dir <- file.path(output_dir, basin)
  results_dirs <- list.files(basin_dir, pattern = paste0("^", results_dir_prefix, "_"))

  # Fix: vector-safe check when multiple --run directories are provided
  if (!all(is.na(run_dirs))) results_dirs <- run_dirs

  for (results_dir in results_dirs) {
    rd_split <- strsplit(results_dir, "_", fixed = TRUE)[[1L]]
    cv <- identical(rd_split[2L], "cv")
    por <- identical(rd_split[2L], "por")
    if (cv) {
      cvfold <- as.integer(rd_split[3L])
    }

    output_path <- file.path(basin_dir, results_dir)
    if (!dir.exists(output_path)) {
      message("Results dir ", output_path, " does not exist, skipping")
      next
    }
    rc_output_path <- file.path(output_path, "run_settings.txt")
    if (!file.exists(rc_output_path)) next

    plot_path <- file.path(output_path, plot_dir)
    plot_path_valid <- file.path(output_path, plot_dir_valid)
    dir.create(plot_path, showWarnings = FALSE, recursive = TRUE)
    if (!por) {
      dir.create(plot_path_valid, showWarnings = FALSE, recursive = TRUE)
    }

    cat("Postprocessing results:", output_path, "\n")

    #########################################
    # Configuration and autocalb output files
    #########################################

    optimal_pars <- read_csv_df(file.path(output_path, "pars_optimal.csv"))
    optimal_pars <- optimal_pars[order(optimal_pars$zone, optimal_pars$name), , drop = FALSE]
    rownames(optimal_pars) <- NULL

    zones <- sort(grep("-", as.character(unique(optimal_pars$zone)), fixed = TRUE, value = TRUE))
    n_zones <- length(zones)
    if (n_zones > 0L) {
      zone_labels <- zones
    } else {
      zone_labels <- NULL
      zones <- paste0(basin, "-1")
    }

    cu_zones <- sort(grep("-CU", zones, fixed = TRUE, value = TRUE))
    cu <- length(cu_zones) > 0L

    # Forcing data
    forcing_raw <- lapply(zones, function(z) {
      read_csv_df(file.path(basin_dir, paste0("forcing_por_", z, ".csv")))
    })
    names(forcing_raw) <- zones

    if (full_sim_for_partial_calb && n_zones > 0L) {
      forcing_raw_subset <- lapply(zones, function(z) {
        df <- read_csv_df(file.path(basin_dir, paste0("forcing_por_", z, ".csv")))
        wy <- ifelse(df$month >= 10L, df$year + 1L, df$year)
        df[wy >= partial_calb_por[1L] & wy <= partial_calb_por[2L], , drop = FALSE]
      })
      names(forcing_raw_subset) <- zones
      forcing_subset_climo <- data.matrix(
        nwsrfsr::fa_adj_nwrfc(dt_hours, forcing_raw_subset, optimal_pars, return_climo = TRUE)
      )
      forcing <- nwsrfsr::fa_nwrfc(dt_hours, forcing_raw, optimal_pars, climo = forcing_subset_climo)
    } else {
      forcing_raw_subset <- forcing_subset_climo <- NULL
      forcing <- if (n_zones > 0L) {
        nwsrfsr::fa_nwrfc(dt_hours, forcing_raw, optimal_pars)
      } else {
        forcing_raw
      }
    }

    if (n_zones == 0L) {
      zones <- NULL
    }

    f1_df <- forcing_raw[[1L]]
    inst_grid <- f1_df[, c("year", "month", "day", "hour"), drop = FALSE]

    # Daily streamflow observations
    obs_daily <- read_csv_df(file.path(basin_dir, paste0("flow_daily_", basin, ".csv")))
    if ("Source" %in% names(obs_daily)) {
      obs_daily$imputed <- ifelse(
        is.na(obs_daily$Source), NA, grepl("Data_Ranger", obs_daily$Source, fixed = TRUE)
      )
      obs_daily$Source <- NULL
    } else {
      obs_daily$imputed <- FALSE
    }

    # Instantaneous streamflow observations (if present)
    inst_flow_file <- file.path(basin_dir, paste0("flow_instantaneous_", basin, ".csv"))
    if (file.exists(inst_flow_file)) {
      obs_inst <- read_csv_df(inst_flow_file)
      if ("Source" %in% names(obs_inst)) obs_inst$Source <- NULL
      obs_inst <- merge_by_date(obs_inst, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
    } else {
      obs_inst <- NULL
    }

    # Upstream routed flow inputs (if present)
    upflow_files <- sort(list.files(basin_dir, pattern = "^upflow_.*\\.csv$", full.names = TRUE))
    n_upstream <- length(upflow_files)
    upflow <- NULL
    if (n_upstream > 0L) {
      upstream_lids <- sub("\\.csv$", "", sub("^upflow_", "", basename(upflow_files)))
      upflow <- vector("list", n_upstream)
      names(upflow) <- upstream_lids
      for (u in seq_len(n_upstream)) {
        uf <- read_csv_df(upflow_files[u])
        uf <- merge_by_date(uf, inst_grid, by = c("year", "month", "day", "hour"), all.y = TRUE)
        uf$flow_cfs <- fill_na_locf(uf$flow_cfs, max_fill = 4L)
        upflow[[upstream_lids[u]]] <- uf
      }
    }

    #########################################
    # Compute and write simulation timeseries
    #########################################

    if (n_upstream == 0L) {
      optimal_sim_raw <- nwsrfsr::sac_snow_uh(dt_hours, forcing, optimal_pars)
    } else if (n_zones == 0L) {
      optimal_sim_raw <- nwsrfsr::lagk(dt_hours, upflow, optimal_pars)
      optimal_sim_raw <- nwsrfsr::chanloss(optimal_sim_raw, forcing, dt_hours, optimal_pars)
    } else {
      optimal_sim_raw <- nwsrfsr::sac_snow_uh_lagk(dt_hours, forcing, upflow, optimal_pars)
    }

    f1_adj <- forcing[[1L]]
    optimal_sim_6hr_inst <- data.frame(
      year = f1_adj$year,
      month = f1_adj$month,
      day = f1_adj$day,
      hour = f1_adj$hour,
      sim_flow_cfs = optimal_sim_raw,
      stringsAsFactors = FALSE
    )
    optimal_sim_6hr_ave <- inst_to_ave(forcing, optimal_sim_raw)
    optimal_sim_daily <- inst_to_ave(forcing, optimal_sim_raw, agg_to_daily = TRUE)

    # SAC-SMA and SNOW-17 states
    if (n_zones > 0L) {
      optimal_states_6hr <- as.data.frame(
        nwsrfsr::sac_snow_states(dt_hours, forcing, optimal_pars),
        stringsAsFactors = FALSE
      )
      names(optimal_states_6hr) <- rename_indexed_cols(names(optimal_states_6hr), zone_labels)

      tci <- nwsrfsr::sac_snow(dt_hours, forcing, optimal_pars)
      if (n_zones > 1L) {
        zone_flow_cfs_raw <- as.data.frame(
          nwsrfsr::uh(dt_hours, tci, optimal_pars, sum_zones = FALSE),
          stringsAsFactors = FALSE
        )
      } else {
        zone_flow_cfs_raw <- data.frame(nwsrfsr::uh(dt_hours, tci, optimal_pars))
      }
      names(zone_flow_cfs_raw) <- paste0("flow_", zones)
      optimal_states_6hr <- cbind(optimal_states_6hr, zone_flow_cfs_raw)
    } else {
      optimal_states_6hr <- NULL
    }

    # LAG-K routing states
    if (n_upstream > 0L) {
      optimal_routed_raw <- as.data.frame(
        cbind(nwsrfsr::lagk(dt_hours, upflow, optimal_pars, sum_routes = FALSE)),
        stringsAsFactors = FALSE
      )
      names(optimal_routed_raw) <- upstream_lids
      optimal_routed <- cbind(
        data.frame(
          year = upflow[[1L]]$year,
          month = upflow[[1L]]$month,
          day = upflow[[1L]]$day,
          hour = upflow[[1L]]$hour,
          stringsAsFactors = FALSE
        ),
        optimal_routed_raw
      )
      optimal_routed_states <- as.data.frame(
        nwsrfsr::lagk(dt_hours, upflow, optimal_pars, return_states = TRUE),
        stringsAsFactors = FALSE
      )
      names(optimal_routed_states) <- rename_indexed_cols(names(optimal_routed_states), upstream_lids)
    } else {
      optimal_routed <- optimal_routed_states <- NULL
    }

    # Consumptive use adjustment
    if (cu) {
      pet_raw <- forcing[[1L]]$pet_mm
      n_steps <- length(pet_raw)
      pet_shifted <- if (n_steps >= 2L) fill_na_locf(c(pet_raw[-1L], NA_real_)) else pet_raw
      optimal_sim_6hr_ave$pet <- pet_shifted

      ave_day_key <- make_date_key(optimal_sim_6hr_ave, c("year", "month", "day"))
      ave_uniq_days <- unique(ave_day_key)
      ave_day_id <- match(ave_day_key, ave_uniq_days)
      ave_first <- match(ave_uniq_days, ave_day_key)
      ave_counts <- tabulate(ave_day_id, nbins = length(ave_uniq_days))
      ave_sums <- rowsum(
        cbind(optimal_sim_6hr_ave$sim_flow_cfs, optimal_sim_6hr_ave$pet),
        ave_day_id,
        reorder = TRUE,
        na.rm = FALSE
      )
      cu_daily_in <- data.frame(
        year = optimal_sim_6hr_ave$year[ave_first],
        month = optimal_sim_6hr_ave$month[ave_first],
        day = optimal_sim_6hr_ave$day[ave_first],
        flow = as.numeric(ave_sums[, 1L]) / ave_counts,
        pet = as.numeric(ave_sums[, 2L]),
        stringsAsFactors = FALSE
      )
      optimal_cu_states <- nwsrfsr::consuse(cu_daily_in, optimal_pars)

      if (length(cu_zones) > 1L) {
        # Each CONSUSE zone's qadj includes the full basin qnat (qadj = qnat + qrfout - qdiv).
        # Match original daily flow by date and subtract summed net diversions once.
        cu_all <- rbind_dfs(optimal_cu_states)
        cu_key <- make_date_key(cu_all, c("year", "month", "day"))
        in_key <- make_date_key(cu_daily_in, c("year", "month", "day"))
        cu_gid <- match(cu_key, in_key)
        cu_mat <- rowsum(
          cbind(cu_all$qdiv, cu_all$qrfout),
          cu_gid,
          reorder = TRUE,
          na.rm = FALSE
        )
        out_idx <- as.integer(rownames(cu_mat))
        cu_qdiv <- numeric(nrow(cu_daily_in))
        cu_qrfout <- numeric(nrow(cu_daily_in))
        cu_qdiv[out_idx] <- as.numeric(cu_mat[, 1L])
        cu_qrfout[out_idx] <- as.numeric(cu_mat[, 2L])
        optimal_cu_daily <- data.frame(
          year = cu_daily_in$year,
          month = cu_daily_in$month,
          day = cu_daily_in$day,
          qadj = cu_daily_in$flow - (cu_qdiv - cu_qrfout),
          qdiv = cu_qdiv,
          qrfout = cu_qrfout,
          stringsAsFactors = FALSE
        )
      } else {
        optimal_cu_daily <- as.data.frame(optimal_cu_states, stringsAsFactors = FALSE)
      }

      optimal_sim_daily <- data.frame(
        year = optimal_cu_daily$year,
        month = optimal_cu_daily$month,
        day = optimal_cu_daily$day,
        sim_flow_cfs = optimal_cu_daily$qadj,
        stringsAsFactors = FALSE
      )

      # Apply daily net diversion to 6-hour instantaneous flows (00:00 from previous day)
      idx_day <- match(
        make_date_key(optimal_sim_6hr_inst, c("year", "month", "day")),
        make_date_key(optimal_cu_daily, c("year", "month", "day"))
      )
      qnd <- (optimal_cu_daily$qdiv - optimal_cu_daily$qrfout)[idx_day]
      qnd_lag <- if (length(qnd) >= 2L) fill_na_nocb(c(NA_real_, qnd[-length(qnd)])) else qnd
      optimal_sim_6hr_inst$sim_flow_cfs <- optimal_sim_6hr_inst$sim_flow_cfs - qnd_lag

      optimal_sim_6hr_ave <- inst_to_ave(forcing, optimal_sim_6hr_inst$sim_flow_cfs)

      if (length(cu_zones) == 1L) {
        optimal_cu_states <- as.data.frame(optimal_cu_states, stringsAsFactors = FALSE)
        old_cols <- names(optimal_cu_states)[-(1:3)]
        names(optimal_cu_states)[-(1:3)] <- paste0(old_cols, "_", cu_zones)
      } else {
        cu_vars <- c("qnat", "qadj", "qdiv", "qrfin", "qrfout", "qol", "qcd", "ce", "rfstor")
        z_names <- sort(names(optimal_cu_states))
        wide_df <- optimal_cu_states[[z_names[1L]]][, c("year", "month", "day"), drop = FALSE]
        wide_key <- make_date_key(wide_df, c("year", "month", "day"))
        wide_ord <- order(wide_key)
        wide_df <- wide_df[wide_ord, , drop = FALSE]
        wide_key <- wide_key[wide_ord]
        for (v in cu_vars) {
          for (zn in z_names) {
            z_df <- optimal_cu_states[[zn]]
            idx <- match(wide_key, make_date_key(z_df, c("year", "month", "day")))
            wide_df[[paste0(v, "_", zn)]] <- z_df[[v]][idx]
          }
        }
        rownames(wide_df) <- NULL
        optimal_cu_states <- wide_df
      }
    } else {
      optimal_cu_daily <- optimal_cu_states <- NULL
    }

    # Merge observed flows
    optimal_sim_daily <- merge_by_date(
      optimal_sim_daily, obs_daily,
      by = c("year", "month", "day"), all = TRUE
    )
    if (!is.null(obs_inst)) {
      optimal_sim_6hr_inst <- merge_by_date(
        optimal_sim_6hr_inst, obs_inst,
        by = c("year", "month", "day", "hour"), all = TRUE
      )
    } else {
      optimal_sim_6hr_inst$flow_cfs <- NA_real_
    }

    # Split calibration and validation periods for CV runs
    if (cv) {
      cv_candidates <- sort(list.files(
        basin_dir,
        pattern = paste0("^forcing_validation_cv_", cvfold, "_.*\\.csv$"),
        full.names = TRUE
      ))
      if (length(cv_candidates) == 0L) {
        stop("CV validation forcing file missing for fold ", cvfold, " in ", basin_dir, call. = FALSE)
      }
      forcing_valid_fold <- read_csv_df(cv_candidates[1L])
      valid_inst_keys <- make_date_key(forcing_valid_fold, c("year", "month", "day", "hour"))
      valid_day_keys <- unique(make_date_key(forcing_valid_fold, c("year", "month", "day")))

      split_by_day <- function(df) {
        in_val <- make_date_key(df, c("year", "month", "day")) %in% valid_day_keys
        list(valid = df[in_val, , drop = FALSE], calb = df[!in_val, , drop = FALSE])
      }
      split_by_inst <- function(df) {
        in_val <- make_date_key(df, c("year", "month", "day", "hour")) %in% valid_inst_keys
        list(valid = df[in_val, , drop = FALSE], calb = df[!in_val, , drop = FALSE])
      }

      sp_daily <- split_by_day(optimal_sim_daily)
      valid_sim_daily <- sp_daily$valid
      optimal_sim_daily <- sp_daily$calb

      sp_inst <- split_by_inst(optimal_sim_6hr_inst)
      valid_sim_6hr_inst <- sp_inst$valid
      optimal_sim_6hr_inst <- sp_inst$calb

      write_table_csv(valid_sim_daily, file.path(output_path, "validation_daily.csv"))
      write_table_csv(valid_sim_6hr_inst, file.path(output_path, "validation_6hr_inst.csv"))

      if (n_zones > 0L) {
        sp_states <- split_by_inst(optimal_states_6hr)
        write_table_csv(sp_states$valid, file.path(output_path, "validation_states_6hr.csv"))
        optimal_states_6hr <- sp_states$calb
      }

      if (n_upstream > 0L) {
        sp_routed <- split_by_inst(optimal_routed)
        sp_lagk <- split_by_inst(optimal_routed_states)
        write_table_csv(sp_routed$valid, file.path(output_path, "validation_routed_flow.csv"))
        write_table_csv(sp_lagk$valid, file.path(output_path, "validation_routed_states.csv"))
        optimal_routed <- sp_routed$calb
        optimal_routed_states <- sp_lagk$calb
      }

      if (cu) {
        sp_cu <- split_by_day(optimal_cu_states)
        write_table_csv(sp_cu$valid, file.path(output_path, "validation_consuse_states.csv"))
        optimal_cu_states <- sp_cu$calb
      }
    }

    write_table_csv(optimal_sim_daily, file.path(output_path, "optimal_daily.csv"))
    write_table_csv(optimal_sim_6hr_inst, file.path(output_path, "optimal_6hr_inst.csv"))
    if (n_zones > 0L) {
      write_table_csv(optimal_states_6hr, file.path(output_path, "optimal_states_6hr.csv"))
    }
    if (n_upstream > 0L) {
      write_table_csv(optimal_routed, file.path(output_path, "optimal_routed_flow.csv"))
      write_table_csv(optimal_routed_states, file.path(output_path, "optimal_routed_states.csv"))
    }
    if (cu) {
      write_table_csv(optimal_cu_states, file.path(output_path, "optimal_consuse_states.csv"))
    }

    ###################
    # ADC table csv
    ###################
    adc_y <- seq(0, 1, by = 0.1)
    adc_step_crawl <- 0.0001
    adc_sf <- 1 / adc_step_crawl

    for (z in zones) {
      adc_x <- numeric(11L)
      adc_pars <- optimal_pars$value[optimal_pars$name %in% paste0("adc_", letters[1:3]) & optimal_pars$zone == z]
      adc_x_crawl <- 1 + adc_step_crawl
      adc_y_crawl <- 1 + adc_step_crawl
      for (j in length(adc_y):1L) {
        while (as.integer(adc_y_crawl * adc_sf) > as.integer(adc_y[j] * adc_sf) &&
          as.integer(adc_x_crawl * adc_sf) > as.integer(0.05 * adc_sf)) {
          adc_x_crawl <- adc_x_crawl - adc_step_crawl
          adc_y_crawl <- adc_pars[1L] * adc_x_crawl^adc_pars[2L] +
            (1 - adc_pars[1L]) * adc_x_crawl^adc_pars[3L]
        }
        adc_x[j] <- adc_x_crawl
      }
      adc <- data.frame(We_Ai = adc_y, As = adc_x)
      write_table_csv(adc, file.path(output_path, sprintf("adc_%s.csv", z)))
    }

    ################
    # UH table csv
    ################
    for (z in zones) {
      area_sqmi <- optimal_pars$value[optimal_pars$zone == z & optimal_pars$name == "zone_area"] * 0.386102
      shape <- optimal_pars$value[optimal_pars$zone == z & optimal_pars$name == "unit_shape"]
      toc_gis <- optimal_pars$value[optimal_pars$zone == z & optimal_pars$name == "unit_toc"]
      toc_adj <- optimal_pars$value[optimal_pars$zone == z & optimal_pars$name == "unit_toc_adj"]

      toc <- toc_gis * toc_adj
      scale <- nwsrfsr::uh2p_get_scale(shape, toc, 1)

      uh1hr <- nwsrfsr::uh2p_cfs_in(shape, scale, 1, area_sqmi)
      uh6hr <- nwsrfsr::uh2p_cfs_in(shape, scale, 6, area_sqmi)
      write_table_csv(data.frame(y = uh1hr), file.path(output_path, sprintf("uh_1hr_%s.csv", z)))
      write_table_csv(data.frame(y = uh6hr), file.path(output_path, sprintf("uh_6hr_%s.csv", z)))
    }

    ####################
    # Cold states csv
    ####################
    cold_state_vars <- c("swe", "uztwc", "uzfwc", "lztwc", "lzfsc", "lzfpc", "adimc")
    row_cold <- 365L * 4L + 1L
    for (z in zones) {
      cold_states_zonei <- paste0(cold_state_vars, "_", z)
      cold_states <- data.frame(
        variable = cold_state_vars,
        value = as.numeric(optimal_states_6hr[row_cold, cold_states_zonei, drop = TRUE]),
        stringsAsFactors = FALSE
      )
      write_table_csv(cold_states, file.path(output_path, sprintf("cold_states_%s.csv", z)))
    }

    ##########################
    # Forcing factors csv
    ##########################
    if (n_zones > 0L) {
      if (full_sim_for_partial_calb) {
        factors <- nwsrfsr::fa_adj_nwrfc(dt_hours, forcing_raw_subset, optimal_pars, climo = forcing_subset_climo)
      } else {
        factors <- nwsrfsr::fa_adj_nwrfc(dt_hours, forcing_raw, optimal_pars)
      }

      factors <- as.data.frame(factors)
      factors_out <- data.frame(
        month = seq_len(12L),
        map_fac = round(factors$map_adj, 4),
        mat_fac = round(factors$mat_adj, 4),
        pet_fac = round(factors$pet_adj, 4),
        ptps_fac = round(factors$ptps_adj, 4)
      )
      write_table_csv(factors_out, file.path(output_path, "fa_factors.csv"))
    }

    #####################
    # LAG-K table csv
    #####################
    if (n_upstream > 0L) {
      lagktbl <- vector("list", n_upstream)
      for (u in seq_len(n_upstream)) {
        lid <- upstream_lids[u]
        get_p <- function(nm) optimal_pars$value[optimal_pars$zone == lid & optimal_pars$name == nm]

        lagtbl_a <- get_p("lagtbl_a")
        lagtbl_b <- get_p("lagtbl_b")
        lagtbl_c <- get_p("lagtbl_c")
        lagtbl_d <- get_p("lagtbl_d")
        ktbl_a <- get_p("ktbl_a")
        ktbl_b <- get_p("ktbl_b")
        ktbl_c <- get_p("ktbl_c")
        ktbl_d <- get_p("ktbl_d")
        lagk_qmax <- get_p("lagk_qmax")
        lagk_lagmax <- get_p("lagk_lagmax")
        lagk_kmax <- get_p("lagk_kmax")
        lagk_qmin <- get_p("lagk_qmin")
        lagk_lagmin <- get_p("lagk_lagmin")
        lagk_kmin <- get_p("lagk_kmin")

        ndq <- seq(0, 1, by = 0.1)
        qvec <- ndq * (lagk_qmax - lagk_qmin) + lagk_qmin
        lag_entry <- lagtbl_a * (ndq - lagtbl_d)^2 + lagtbl_b * ndq + lagtbl_c
        k_entry <- ktbl_a * (ndq - ktbl_d)^2 + ktbl_b * ndq + ktbl_c

        lagvec <- ifelse(
          lag_entry > 0 & lag_entry < 1,
          lag_entry * (lagk_lagmax - lagk_lagmin) + lagk_lagmin,
          ifelse(lag_entry >= 1, lagk_lagmax, lagk_lagmin)
        )
        kvec <- ifelse(
          k_entry > 0 & k_entry < 1,
          k_entry * (lagk_kmax - lagk_kmin) + lagk_kmin,
          ifelse(k_entry >= 1, lagk_kmax, lagk_kmin)
        )

        tbl_u <- data.frame(qvec, lagvec, kvec, stringsAsFactors = FALSE)
        names(tbl_u) <- paste0(lid, "_", c("Q", "lag", "k"))
        lagktbl[[u]] <- tbl_u
      }
      write_table_csv(do.call(cbind, lagktbl), file.path(output_path, "lagk_tables.csv"))
    }

    ####################
    # Performance Plots
    ####################
    output_plots(stats::na.omit(optimal_sim_daily), plot_path)
    if (!por) {
      output_plots(stats::na.omit(valid_sim_daily), plot_path_valid)
    }
  }
}
