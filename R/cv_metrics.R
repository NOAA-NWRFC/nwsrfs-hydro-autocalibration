# Cross-validation metric summaries and fast stationary bootstrap engine.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Dependencies: base R, R/cli.R, and R/metrics.R.
#
# Precompute additive statistics for paired observations by water year and
# water year x month. Each bootstrap draw then needs only column sums.

cv_after_warmup <- function(df, grid, instantaneous = FALSE) {
  if (instantaneous) {
    keep <- make_date_key(df, c("year", "month", "day", "hour")) %in% grid$inst
  } else {
    keep <- make_date_key(df) %in% grid$daily
  }
  df[keep, , drop = FALSE]
}

cv_high_flow_threshold <- function(observed, grid, instantaneous) {
  eligible <- cv_after_warmup(observed, grid, instantaneous)
  # A missing or nonfinite observation cannot contribute to the percentile.
  flow <- eligible$flow_cfs[is.finite(eligible$flow_cfs)]
  stats::quantile(flow, 0.95, names = FALSE)
}

#' Compute the four normalized CV metrics (nnse, npbias, nkge, R2) directly from vectors.
cv_four_metrics <- function(sim, obs) {
  nse <- NSE(sim, obs)
  pb <- pbias(sim, obs)
  kge <- KGE(sim, obs)
  r2 <- rPearson(sim, obs)^2
  c(
    nnse = 1 / (2 - nse),
    npbias = 1 - abs(pb) / 100,
    nkge = 1 / (2 - kge),
    R2 = r2
  )
}

#' Build a matrix of additive statistics indexed by water-year pool.
#'
#' Columns are: n, sum_ds, sum_do, sum_ds2, sum_do2, sum_dso, sum_obs, where
#' ds = sim - c_s and do = obs - c_o. Keep the raw observed total so that a dry
#' subset remains exactly zero even when the full record includes wet years.
precompute_wy_suffstats <- function(sim, obs, wyear, wy_pool) {
  keep <- !is.na(sim) & !is.na(obs) & (wyear %in% wy_pool)
  n_wy <- length(wy_pool)
  mat <- matrix(0, nrow = n_wy, ncol = 7L)
  colnames(mat) <- c("n", "sum_ds", "sum_do", "sum_ds2", "sum_do2", "sum_dso", "sum_obs")

  if (!any(keep)) {
    return(list(mat = mat, c_s = 0, c_o = 0))
  }

  s <- as.numeric(sim[keep])
  o <- as.numeric(obs[keep])
  wy_idx <- match(wyear[keep], wy_pool)

  c_s <- mean(s)
  c_o <- mean(o)
  ds <- s - c_s
  do <- o - c_o

  # Aggregate all columns in one C-level rowsum call
  raw <- cbind(1, ds, do, ds * ds, do * do, ds * do, o)
  agg <- rowsum(raw, wy_idx, reorder = TRUE)
  mat[as.integer(rownames(agg)), ] <- agg

  list(mat = mat, c_s = c_s, c_o = c_o)
}

#' Evaluate (nnse, npbias, nkge, R2) from summed centered sufficient statistics.
#'
#' Matches NSE(), pbias(), KGE(method = "2009"), and rPearson()^2 in R/metrics.R
#' to machine precision (including pbias's `round(..., 1)` convention).
metrics_from_suffstats <- function(sums, c_s, c_o) {
  n <- sums[1L]
  # Reconstructing a zero mean from centered values can leave a tiny residual.
  if (n < 2 || sums[7L] == 0) {
    return(c(nnse = NA_real_, npbias = NA_real_, nkge = NA_real_, R2 = NA_real_))
  }
  s_ds <- sums[2L]
  s_do <- sums[3L]
  s_ds2 <- sums[4L]
  s_do2 <- sums[5L]
  s_dso <- sums[6L]
  sum_o <- sums[7L]

  mean_ds <- s_ds / n
  mean_do <- s_do / n
  mu_s <- c_s + mean_ds
  mu_o <- sum_o / n

  # Centered sums of squares and cross-product around the subset means
  ss_s <- max(0, s_ds2 - n * mean_ds * mean_ds)
  ss_o <- max(0, s_do2 - n * mean_do * mean_do)
  ss_so <- s_dso - n * mean_ds * mean_do

  # Sum of squared errors: sum(((ds + c_s) - (do + c_o))^2)
  delta_c <- c_s - c_o
  sse <- s_ds2 + s_do2 - 2 * s_dso + 2 * delta_c * (s_ds - s_do) + n * delta_c * delta_c

  nse <- 1 - sse / ss_o
  sum_s <- n * mu_s
  pb <- round(100 * (sum_s - sum_o) / sum_o, 1)

  sd_s <- sqrt(ss_s / (n - 1))
  sd_o <- sqrt(ss_o / (n - 1))
  r <- ss_so / sqrt(ss_s * ss_o)

  kge <- 1 - sqrt((r - 1)^2 + (sd_s / sd_o - 1)^2 + (mu_s / mu_o - 1)^2)

  c(
    nnse = 1 / (2 - nse),
    npbias = 1 - abs(pb) / 100,
    nkge = 1 / (2 - kge),
    R2 = r * r
  )
}

#' Aggregate daily flow_cfs and sim_flow_cfs to seasonal volumes (kAF) by year.
seasonal_volumes_by_year <- function(df, months) {
  sub <- df[df$month %in% months, , drop = FALSE]
  if (nrow(sub) == 0L) {
    return(data.frame(year = integer(0L), volume = numeric(0L), sim_volume = numeric(0L)))
  }
  yrs <- sort(unique(sub$year))
  yid <- match(sub$year, yrs)
  sums <- rowsum(
    cbind(sub$flow_cfs * 86400, sub$sim_flow_cfs * 86400),
    yid,
    reorder = TRUE,
    na.rm = FALSE
  ) * 2.29569e-5 / 1000
  data.frame(
    year = yrs,
    volume = as.numeric(sums[, 1L]),
    sim_volume = as.numeric(sums[, 2L]),
    stringsAsFactors = FALSE
  )
}

# Bootstrap coverage -----------------------------------------------------------

# Determine which validation periods the water-year bootstrap can represent.
# Inputs are post-warmup daily reports from the selected POR and CV runs.
# Date coverage is independent of flow availability. Return the complete POR
# years, comparable fold IDs, and a draw length based only on those folds.
# Small partial water years strictly at the eligible POR boundaries (such as a
# 1-day leap-year warmup stub or 1-2 missing days at the end of the daily
# record) are tolerated so boundary folds still compare against the POR pool.
cv_bootstrap_plan <- function(por_daily, cv_daily, basin, boundary_tolerance_days = 7L) {
  dates_from <- function(daily) {
    as.Date(sprintf("%04d-%02d-%02d", daily$year, daily$month, daily$day), format = "%Y-%m-%d")
  }
  wy_expected_dates <- function(year) {
    seq(as.Date(sprintf("%d-10-01", year - 1L)),
        as.Date(sprintf("%d-09-30", year)), by = "day")
  }

  por_dates <- dates_from(por_daily)
  por_valid <- por_dates[!is.na(por_dates)]
  por_min <- if (length(por_valid)) min(por_valid) else as.Date(NA)
  por_max <- if (length(por_valid)) max(por_valid) else as.Date(NA)

  by_year <- split(por_dates, por_daily$year + (por_daily$month >= 10L))
  years <- as.integer(names(by_year))
  complete <- vapply(seq_along(years), function(i) {
    expected <- wy_expected_dates(years[i])
    dates <- by_year[[i]]
    # Match actual dates rather than row counts. A leap year needs February
    # 29, and a duplicate date cannot compensate for a missing day.
    length(dates) == length(expected) && !anyNA(dates) && all(sort(dates) == expected)
  }, logical(1L))
  pool <- years[complete]

  folds <- sort(unique(as.character(cv_daily$fold)))
  validation <- cv_daily[which(cv_daily$period == "valid"), , drop = FALSE]
  lengths <- vapply(folds, function(fold) {
    period <- validation[which(validation$fold == fold), , drop = FALSE]
    dates <- dates_from(period)
    if (!length(dates) || anyNA(dates)) {
      reason <- "no valid eligible validation dates"
    } else if (anyDuplicated(dates) || any(diff(sort(dates)) != 1)) {
      reason <- "eligible validation dates have gaps or duplicates"
    } else if (!length(pool)) {
      reason <- "period-of-record run has no complete eligible water years"
    } else {
      dates <- sort(dates)
      wy_vec <- as.integer(format(dates, "%Y")) + (as.integer(format(dates, "%m")) >= 10L)
      fold_by_year <- split(dates, wy_vec)
      fold_years <- as.integer(names(fold_by_year))
      n_years <- length(fold_years)
      wy_complete <- logical(n_years)
      wy_count <- integer(n_years)
      wy_expected <- integer(n_years)
      for (k in seq_len(n_years)) {
        expected <- wy_expected_dates(fold_years[k])
        wy_expected[k] <- length(expected)
        wy_count[k] <- length(fold_by_year[[k]])
        wy_complete[k] <- wy_count[k] == wy_expected[k] && all(fold_by_year[[k]] == expected)
      }

      complete_years <- fold_years[wy_complete]
      partial_idx <- which(!wy_complete)
      effective_years <- length(complete_years)
      partial_ok <- TRUE
      for (k in partial_idx) {
        at_start <- (k == 1L) && !is.na(por_min) && (dates[1L] == por_min)
        at_end <- (k == n_years) && !is.na(por_max) && (dates[length(dates)] == por_max)
        if (!at_start && !at_end) {
          partial_ok <- FALSE
          break
        }
        if (wy_count[k] <= boundary_tolerance_days) {
          next
        } else if ((wy_expected[k] - wy_count[k]) <= boundary_tolerance_days) {
          effective_years <- effective_years + 1L
        } else {
          partial_ok <- FALSE
          break
        }
      }

      missing_years <- setdiff(complete_years, pool)
      if (!partial_ok || !length(complete_years)) {
        reason <- "eligible validation period starts or ends in a partial water year"
      } else if (length(missing_years)) {
        reason <- paste("water years outside the complete period-of-record pool:",
                        paste(missing_years, collapse = ", "))
      } else {
        return(as.integer(min(effective_years, length(pool))))
      }
    }
    warning("Basin ", basin, ", fold ", fold, ": skipping bootstrap comparison because ", reason,
            ". Observed CV metrics will still be reported.", call. = FALSE, immediate. = TRUE)
    0L
  }, integer(1L))
  supported <- lengths > 0L
  # Keep the shared, typical fold length used for the existing comparison
  # plot. Partial or discontinuous folds contribute no years to the estimate.
  sample_size <- if (any(supported)) as.integer(round(mean(lengths[supported]))) else 0L
  list(pool = pool, folds = folds[supported], sample_size = sample_size)
}

#' Precompute all water-year sufficient-statistic tables for stationary bootstrapping.
prepare_bootstrap_stats <- function(sim_daily, sim_95th, wy_pool, inst_logic) {
  sd_df <- as.data.frame(sim_daily, stringsAsFactors = FALSE)
  s95_df <- as.data.frame(sim_95th, stringsAsFactors = FALSE)

  all_daily <- precompute_wy_suffstats(sd_df$sim_flow_cfs, sd_df$flow_cfs, sd_df$wyear, wy_pool)

  monthly <- vector("list", 12L)
  for (m in seq_len(12L)) {
    sub_m <- sd_df[sd_df$month == m, , drop = FALSE]
    monthly[[m]] <- precompute_wy_suffstats(sub_m$sim_flow_cfs, sub_m$flow_cfs, sub_m$wyear, wy_pool)
  }

  # Seasonal volumes: months 4:9 and 1:7 always lie inside calendar year == wyear
  apr_sep_df <- seasonal_volumes_by_year(sd_df, 4:9)
  apr_sep <- precompute_wy_suffstats(apr_sep_df$sim_volume, apr_sep_df$volume, apr_sep_df$year, wy_pool)

  jan_jul_df <- seasonal_volumes_by_year(sd_df, 1:7)
  jan_jul <- precompute_wy_suffstats(jan_jul_df$sim_volume, jan_jul_df$volume, jan_jul_df$year, wy_pool)

  q95 <- precompute_wy_suffstats(s95_df$sim_flow_cfs, s95_df$flow_cfs, s95_df$wyear, wy_pool)

  list(
    n_wy = length(wy_pool),
    wy_pool = wy_pool,
    all_daily = all_daily,
    monthly = monthly,
    apr_sep = apr_sep,
    jan_jul = jan_jul,
    q95 = q95,
    q95_label = paste("Q>.95 Highflows\n", if (isTRUE(inst_logic)) "Instantaneous" else "Daily")
  )
}

#' Run `bs_iter` stationary bootstrap draws using precomputed sufficient statistics.
#'
#' Optional `wy_draws` (integer matrix of `bs_iter x sample_size` indices into
#' `1:bs_stats$n_wy`) allows exact parity testing against a reference implementation.
run_bootstrap_chunk <- function(bs_stats, sample_size, bs_iter = 1000L, wy_draws = NULL) {
  n_wy <- bs_stats$n_wy
  m_all <- bs_stats$all_daily$mat
  cs_all <- bs_stats$all_daily$c_s
  co_all <- bs_stats$all_daily$c_o

  m_apr <- bs_stats$apr_sep$mat
  cs_apr <- bs_stats$apr_sep$c_s
  co_apr <- bs_stats$apr_sep$c_o

  m_jan <- bs_stats$jan_jul$mat
  cs_jan <- bs_stats$jan_jul$c_s
  co_jan <- bs_stats$jan_jul$c_o

  m_q95 <- bs_stats$q95$mat
  cs_q95 <- bs_stats$q95$c_s
  co_q95 <- bs_stats$q95$c_o

  monthly_list <- bs_stats$monthly

  res_all <- matrix(NA_real_, nrow = bs_iter, ncol = 4L)
  res_mth <- matrix(NA_real_, nrow = bs_iter, ncol = 4L)
  res_apr <- matrix(NA_real_, nrow = bs_iter, ncol = 4L)
  res_jan <- matrix(NA_real_, nrow = bs_iter, ncol = 4L)
  res_q95 <- matrix(NA_real_, nrow = bs_iter, ncol = 4L)
  has_q95 <- logical(bs_iter)

  for (b in seq_len(bs_iter)) {
    idx <- if (is.null(wy_draws)) sample.int(n_wy, sample_size) else wy_draws[b, ]

    res_all[b, ] <- metrics_from_suffstats(colSums(m_all[idx, , drop = FALSE]), cs_all, co_all)

    m_acc <- numeric(4L)
    for (m in seq_len(12L)) {
      mm <- monthly_list[[m]]
      m_acc <- m_acc + metrics_from_suffstats(colSums(mm$mat[idx, , drop = FALSE]), mm$c_s, mm$c_o)
    }
    res_mth[b, ] <- m_acc / 12

    res_apr[b, ] <- metrics_from_suffstats(colSums(m_apr[idx, , drop = FALSE]), cs_apr, co_apr)
    res_jan[b, ] <- metrics_from_suffstats(colSums(m_jan[idx, , drop = FALSE]), cs_jan, co_jan)

    q_sums <- colSums(m_q95[idx, , drop = FALSE])
    if (q_sums[1L] >= 2) {
      res_q95[b, ] <- metrics_from_suffstats(q_sums, cs_q95, co_q95)
      has_q95[b] <- TRUE
    }
  }

  metric_names <- c("nnse", "npbias", "nkge", "R2")
  pack_mat <- function(mat, temporal_lbl, keep_rows = NULL) {
    if (!is.null(keep_rows)) {
      mat <- mat[keep_rows, , drop = FALSE]
    }
    nr <- nrow(mat)
    if (nr == 0L) return(NULL)
    data.frame(
      metric = rep(metric_names, each = nr),
      value = as.numeric(mat),
      type = rep("Stationary \nBootstrapping", 4L * nr),
      temporal = rep(temporal_lbl, 4L * nr),
      stringsAsFactors = FALSE
    )
  }

  parts <- list(
    pack_mat(res_all, "All Daily"),
    pack_mat(res_mth, "Monthly Binned"),
    pack_mat(res_apr, "Seasonal Volume\n Apr-Sep"),
    pack_mat(res_jan, "Seasonal Volume\n Jan-Jul"),
    pack_mat(res_q95, bs_stats$q95_label, keep_rows = has_q95)
  )
  parts <- Filter(Negate(is.null), parts)
  rbind_dfs(parts)
}

# Validation reporting ---------------------------------------------------------

# Evaluate each metric on the same finite pairs. Bias needs a nonzero observed
# total, while efficiencies and correlation also depend on variation. Check
# these requirements before calling the shared formulas to avoid undefined
# intermediate values masquerading as scores after normalization.
cv_validation_metrics <- function(sim, obs) {
  keep <- is.finite(sim) & is.finite(obs)
  sim <- sim[keep]
  obs <- obs[keep]
  n <- length(obs)
  values <- c(nnse = NA_real_, npbias = NA_real_, nkge = NA_real_, R2 = NA_real_)
  reasons <- setNames(rep(NA_character_, length(values)), names(values))
  if (!n) {
    reasons[] <- "no finite observation/simulation pairs"
    return(list(values = values, reasons = reasons, count = n))
  }

  obs_total <- sum(obs)
  if (obs_total == 0) {
    reasons["npbias"] <- "observed total is zero"
  } else {
    values["npbias"] <- 1 - abs(pbias(sim, obs)) / 100
  }

  # Percent bias can be reported for a single pair. The other metrics need at
  # least two pairs, and constant simulated flow rules out correlation and KGE
  # while still allowing NSE if the observations vary.
  if (n < 2L) {
    reasons[c("nnse", "nkge", "R2")] <- "requires at least two pairs"
  } else {
    obs_constant <- all(obs == obs[1L])
    sim_constant <- all(sim == sim[1L])
    if (obs_constant) {
      reasons["nnse"] <- "observations have zero variance"
    } else {
      nse <- NSE(sim, obs)
      if (is.finite(nse)) values["nnse"] <- 1 / (2 - nse)
    }
    if (obs_constant || sim_constant) {
      reasons[c("nkge", "R2")] <- if (obs_constant) {
        "observations have zero variance"
      } else {
        "simulated values have zero variance"
      }
    } else {
      values["R2"] <- rPearson(sim, obs)^2
      if (obs_total == 0) {
        reasons["nkge"] <- "observed mean is zero"
      } else {
        kge <- KGE(sim, obs)
        if (is.finite(kge)) values["nkge"] <- 1 / (2 - kge)
      }
    }
  }

  unavailable <- !is.finite(values)
  reasons[unavailable & is.na(reasons)] <- "calculation produced a nonfinite value"
  values[unavailable] <- NA_real_
  list(values = values, reasons = reasons, count = n)
}

# Report the mean of the 12 monthly scores separately for each metric. A
# missing monthly score makes that annual average unavailable for the metric.
cv_validation_monthly <- function(daily) {
  monthly <- lapply(seq_len(12L), function(month) {
    rows <- which(daily$month == month)
    cv_validation_metrics(daily$sim_flow_cfs[rows], daily$flow_cfs[rows])
  })
  values <- do.call(cbind, lapply(monthly, `[[`, "values"))
  reasons <- do.call(cbind, lapply(monthly, `[[`, "reasons"))
  counts <- vapply(monthly, `[[`, integer(1L), "count")
  first_missing <- apply(is.na(values), 1L, function(missing) match(TRUE, missing))
  detail <- vapply(seq_along(first_missing), function(i) {
    month <- first_missing[i]
    if (is.na(month)) return(NA_character_)
    paste0(month.abb[month], " (", counts[month], " usable pairs): ", reasons[i, month])
  }, character(1L))
  list(values = rowMeans(values), reasons = detail, count = sum(counts))
}

# Return every validation metric/category for each retained fold. The high-flow
# table can be empty or lack some folds. Basin and fold labels identify gaps
# in warnings, and q95_reason explains an unavailable basin-level threshold.
compute_cv_performance <- function(cv_daily_best, cv_95th_best, logic_inst, basin,
                                   q95_reason = NULL) {
  cv_df <- as.data.frame(cv_daily_best, stringsAsFactors = FALSE)
  cv_95th_best <- as.data.frame(cv_95th_best, stringsAsFactors = FALSE)
  cv_val <- cv_df[which(cv_df$period == "valid"), , drop = FALSE]
  folds <- sort(unique(cv_df$fold))
  q95_label <- paste("Q>.95 Highflows\n", if (isTRUE(logic_inst)) "Instantaneous" else "Daily")
  if (nrow(cv_95th_best) && !all(c("period", "fold", "flow_cfs", "sim_flow_cfs") %in%
                                names(cv_95th_best))) {
    stop("Expected fold, period and flow pairs in the Q95 validation table", call. = FALSE)
  }

  report_rows <- function(result, fold, temporal, units = "pairs") {
    unavailable <- which(is.na(result$values))
    for (i in unavailable) {
      # Print warnings as they occur so Rscript reports the affected metrics
      # even when many folds have unavailable values in one invocation.
      warning("Basin ", basin, ", fold ", fold, ", metric ", names(result$values)[i],
              " (", gsub("[[:space:]]+", " ", temporal), "): ", result$count, " usable ", units,
              "; ", result$reasons[i], call. = FALSE, immediate. = TRUE)
    }
    data.frame(fold = fold, metric = names(result$values), value = unname(result$values),
               type = "CV \n run", temporal = temporal, stringsAsFactors = FALSE)
  }

  by_fold <- lapply(folds, function(fold) {
    daily <- cv_val[which(cv_val$fold == fold), , drop = FALSE]
    # Keep missing samples in seasonal totals so an incomplete observation
    # record does not get treated as a smaller, comparable seasonal volume.
    daily$flow_cfs[!is.finite(daily$flow_cfs)] <- NA_real_
    daily$sim_flow_cfs[!is.finite(daily$sim_flow_cfs)] <- NA_real_
    apr <- seasonal_volumes_by_year(daily, 4:9)
    jan <- seasonal_volumes_by_year(daily, 1:7)
    high <- cv_95th_best[which(cv_95th_best$period == "valid" & cv_95th_best$fold == fold), ,
                        drop = FALSE]
    q95 <- cv_validation_metrics(high$sim_flow_cfs, high$flow_cfs)
    if (!is.null(q95_reason) && q95$count == 0L) q95$reasons[] <- q95_reason

    rbind(
      report_rows(cv_validation_metrics(daily$sim_flow_cfs, daily$flow_cfs), fold, "All Daily"),
      report_rows(cv_validation_monthly(daily), fold, "Monthly Binned"),
      report_rows(cv_validation_metrics(apr$sim_volume, apr$volume), fold,
                  "Seasonal Volume\n Apr-Sep", "annual volume pairs"),
      report_rows(cv_validation_metrics(jan$sim_volume, jan$volume), fold,
                  "Seasonal Volume\n Jan-Jul", "annual volume pairs"),
      report_rows(q95, fold, q95_label)
    )
  })
  rbind_dfs(by_fold)
}
