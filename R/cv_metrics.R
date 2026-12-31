# Cross-validation metric summaries and fast stationary bootstrap engine.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Dependencies: base R, R/cli.R, and R/metrics.R.
#
# Precompute additive statistics for paired observations by water year and
# water year x month. Each bootstrap draw then needs only column sums.

#' Eligible timestamps on the full POR simulation grid, before splitting into folds.
cv_scoring_grid <- function(por_inst) {
  days <- sort(unique(make_date_key(por_inst)))
  steps <- sort(unique(make_date_key(por_inst, c("year", "month", "day", "hour"))))
  list(daily = days[-seq_len(365L)], inst = steps[-seq_len(365L * 4L)])
}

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
  stats::quantile(eligible$flow_cfs, 0.95, na.rm = TRUE, names = FALSE)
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

  mean_ds <- s_ds / n
  mean_do <- s_do / n
  mu_s <- c_s + mean_ds
  mu_o <- c_o + mean_do

  # Centered sums of squares and cross-product around the subset means
  ss_s <- max(0, s_ds2 - n * mean_ds * mean_ds)
  ss_o <- max(0, s_do2 - n * mean_do * mean_do)
  ss_so <- s_dso - n * mean_ds * mean_do

  # Sum of squared errors: sum(((ds + c_s) - (do + c_o))^2)
  delta_c <- c_s - c_o
  sse <- s_ds2 + s_do2 - 2 * s_dso + 2 * delta_c * (s_ds - s_do) + n * delta_c * delta_c

  nse <- 1 - sse / ss_o
  sum_s <- n * mu_s
  sum_o <- n * mu_o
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

#' Compute cross-validation validation-period metrics across all 5 temporal groupings.
compute_cv_performance <- function(cv_daily_best, cv_95th_best, logic_inst) {
  cv_df <- as.data.frame(cv_daily_best, stringsAsFactors = FALSE)
  cv_val <- cv_df[cv_df$period == "valid", , drop = FALSE]
  folds <- sort(unique(cv_val$fold))
  metric_names <- c("nnse", "npbias", "nkge", "R2")

  make_rows <- function(fold_vec, mat, temporal_lbl) {
    if (length(fold_vec) == 0L) return(NULL)
    nr <- length(fold_vec)
    data.frame(
      fold = rep(fold_vec, times = 4L),
      metric = rep(metric_names, each = nr),
      value = as.numeric(mat),
      type = rep("CV \n run", 4L * nr),
      temporal = rep(temporal_lbl, 4L * nr),
      stringsAsFactors = FALSE
    )
  }

  # 1. All Daily
  m_all <- t(vapply(folds, function(f) {
    sub <- cv_val[cv_val$fold == f, , drop = FALSE]
    cv_four_metrics(sub$sim_flow_cfs, sub$flow_cfs)
  }, numeric(4L)))
  cv_all <- make_rows(folds, m_all, "All Daily")

  # 2. Monthly Binned
  m_mth <- t(vapply(folds, function(f) {
    sub <- cv_val[cv_val$fold == f, , drop = FALSE]
    acc <- numeric(4L)
    for (m in seq_len(12L)) {
      sm <- sub[sub$month == m, , drop = FALSE]
      acc <- acc + cv_four_metrics(sm$sim_flow_cfs, sm$flow_cfs)
    }
    acc / 12
  }, numeric(4L)))
  cv_mth <- make_rows(folds, m_mth, "Monthly Binned")

  # 3. Seasonal Volume Apr-Sep
  m_apr <- t(vapply(folds, function(f) {
    sub <- seasonal_volumes_by_year(cv_val[cv_val$fold == f, , drop = FALSE], 4:9)
    cv_four_metrics(sub$sim_volume, sub$volume)
  }, numeric(4L)))
  cv_apr <- make_rows(folds, m_apr, "Seasonal Volume\n Apr-Sep")

  # 4. Seasonal Volume Jan-Jul
  m_jan <- t(vapply(folds, function(f) {
    sub <- seasonal_volumes_by_year(cv_val[cv_val$fold == f, , drop = FALSE], 1:7)
    cv_four_metrics(sub$sim_volume, sub$volume)
  }, numeric(4L)))
  cv_jan <- make_rows(folds, m_jan, "Seasonal Volume\n Jan-Jul")

  # 5. Q > 95th percentile high flows
  cv_q95 <- tryCatch(
    {
      q95_df <- as.data.frame(cv_95th_best, stringsAsFactors = FALSE)
      q95_val <- q95_df[q95_df$period == "valid", , drop = FALSE]
      q_folds <- sort(unique(q95_val$fold))
      if (length(q_folds) == 0L) {
        NULL
      } else {
        m_q95 <- t(vapply(q_folds, function(f) {
          sub <- q95_val[q95_val$fold == f, , drop = FALSE]
          cv_four_metrics(sub$sim_flow_cfs, sub$flow_cfs)
        }, numeric(4L)))
        make_rows(
          q_folds, m_q95,
          paste("Q>.95 Highflows\n", if (isTRUE(logic_inst)) "Instantaneous" else "Daily")
        )
      }
    },
    error = function(e) NULL
  )

  rbind_dfs(list(cv_all, cv_mth, cv_apr, cv_jan, cv_q95))
}
