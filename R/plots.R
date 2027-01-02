# Pure base-R plotting routines (`graphics`, `grDevices`, `stats`).
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Uses zero external plotting dependencies so the repository depends only on
# base R and `nwsrfsr`.

#' Generate `n` distinct colorblind-safe colors using base R's Okabe-Ito palette.
okabe_ito_ramp <- function(n, drop_black = FALSE) {
  base_pal <- unname(grDevices::palette.colors(8L, palette = "Okabe-Ito"))
  if (isTRUE(drop_black)) base_pal <- base_pal[-1L]
  if (n <= length(base_pal)) {
    return(base_pal[seq_len(n)])
  }
  grDevices::colorRampPalette(base_pal)(n)
}

# ---------------------------------------------------------------------------- #
# 1. Objective function evolution trace (run-controller.R)
# ---------------------------------------------------------------------------- #

plot_objfun_trace <- function(f_trace, filepath) {
  df <- data.frame(
    iter = seq_len(nrow(f_trace)),
    obj_fun = as.numeric(f_trace$obj_fun)
  )
  # Drop the first 100 burn-in iterations only when enough iterations exist
  if (nrow(df) > 100L) {
    df <- df[-seq_len(100L), , drop = FALSE]
  }

  grDevices::pdf(filepath, width = 10, height = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, 5.2, 3, 1.5), bty = "l", las = 1)
  graphics::plot(
    df$iter, df$obj_fun,
    pch = 16, cex = 0.6, col = grDevices::adjustcolor("black", alpha.f = 0.75),
    main = "Auto Calibration Evolution",
    xlab = "Iteration",
    ylab = ""
  )
  graphics::mtext("Objective Function Score", side = 2, line = 3.8, las = 0)
  graphics::grid(col = "gray88", lty = "solid")
  graphics::points(df$iter, df$obj_fun, pch = 16, cex = 0.6)
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 2. Normalized parameter trajectories (run-controller.R)
# ---------------------------------------------------------------------------- #

plot_param_trajectories <- function(p_trace, filepath) {
  par_names <- colnames(p_trace)
  n_pars <- length(par_names)
  iter <- seq_len(nrow(p_trace))
  cols <- okabe_ito_ramp(n_pars)

  # Min-max normalize each parameter; guard constant trajectories to 0.5 (no NaN)
  norm_mat <- vapply(seq_len(n_pars), function(j) {
    v <- as.numeric(p_trace[[j]])
    rng <- range(v, na.rm = TRUE)
    if (!is.finite(rng[1L]) || !is.finite(rng[2L]) || rng[2L] == rng[1L]) {
      rep(0.5, length(v))
    } else {
      (v - rng[1L]) / (rng[2L] - rng[1L])
    }
  }, numeric(nrow(p_trace)))
  if (is.null(dim(norm_mat))) {
    norm_mat <- matrix(norm_mat, nrow = nrow(p_trace), ncol = n_pars)
  }
  colnames(norm_mat) <- par_names

  grDevices::pdf(filepath, width = 10, height = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  ncol_leg <- if (n_pars > 45L) 3L else if (n_pars > 22L) 2L else 1L
  right_in <- if (ncol_leg == 3L) 4.2 else if (ncol_leg == 2L) 3.1 else 2.0
  graphics::par(mai = c(0.85, 0.85, 0.6, right_in), xpd = FALSE)
  graphics::matplot(
    iter, norm_mat,
    type = "l", lty = 1, lwd = 1, col = cols,
    ylim = c(0, 1),
    main = "Normalized Parameter Trajectories",
    xlab = "Iteration",
    ylab = "Normalized Value [0-1]",
    bty = "l"
  )
  graphics::grid(col = "gray90", lty = "solid")
  graphics::matlines(iter, norm_mat, lty = 1, lwd = 1, col = cols)
  graphics::par(xpd = NA)
  usr <- graphics::par("usr")
  graphics::legend(
    x = usr[2L] + 0.02 * diff(usr[1L:2L]),
    y = usr[4L],
    legend = par_names,
    col = cols,
    lty = 1,
    lwd = 1.2,
    cex = if (n_pars > 45L) 0.5 else if (n_pars > 25L) 0.6 else 0.72,
    ncol = ncol_leg,
    bty = "n",
    title = "Parameter"
  )
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 3. Obs vs Sim scatter plot (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_scatter <- function(x, filepath) {
  df <- as.data.frame(x)

  grDevices::pdf(filepath, width = 6, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  fin_vals <- c(df$flow_cfs, df$sim_flow_cfs)
  fin_vals <- fin_vals[is.finite(fin_vals)]
  lim <- if (length(fin_vals) > 0L) range(fin_vals) else c(0, 1)
  graphics::par(mar = c(4.5, 5.2, 1.5, 1.5), bty = "l", las = 1)
  graphics::plot(
    df$flow_cfs, df$sim_flow_cfs,
    pch = 16, cex = 0.5, col = grDevices::adjustcolor("black", alpha.f = 0.55),
    xlim = lim, ylim = lim,
    xlab = "Observed Flow [cfs]",
    ylab = ""
  )
  graphics::mtext("Simulated Flow [cfs]", side = 2, line = 3.9, las = 0)
  graphics::grid(col = "gray90", lty = "solid")
  graphics::abline(a = 0, b = 1, col = "black", lwd = 1.2)
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 4. Annual water-year hydrographs (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_annual_hydrographs <- function(x, filepath) {
  daily <- as.data.frame(x)
  daily$wyear <- ifelse(daily$month >= 10L, daily$year + 1L, daily$year)
  daily$datetime <- ISOdatetime(daily$year, daily$month, daily$day, 0, 0, 0, tz = "UTC")

  # Drop "hanging chad" water years with fewer than 31 days
  wy_counts <- table(daily$wyear)
  keep_wy <- as.integer(names(wy_counts)[wy_counts >= 31L])
  daily <- daily[daily$wyear %in% keep_wy, , drop = FALSE]
  wyears <- unique(daily$wyear)

  grDevices::pdf(filepath, width = 7, height = 5)
  on.exit(grDevices::dev.off(), add = TRUE)

  for (wy in wyears) {
    sub_df <- daily[daily$wyear == wy, , drop = FALSE]
    sub_df <- sub_df[order(sub_df$datetime), , drop = FALSE]
    wy_vals <- c(sub_df$flow_cfs, sub_df$sim_flow_cfs)
    wy_vals <- wy_vals[is.finite(wy_vals)]
    ylim <- if (length(wy_vals) > 0L) range(wy_vals) else c(0, 1)
    ticks <- seq(
      ISOdatetime(wy - 1L, 10L, 1L, 0, 0, 0, tz = "UTC"),
      ISOdatetime(wy, 10L, 1L, 0, 0, 0, tz = "UTC"),
      by = "1 month"
    )
    graphics::par(mar = c(3.2, 5.2, 2.8, 1.2), bty = "l", las = 1)
    graphics::plot(
      sub_df$datetime, sub_df$flow_cfs,
      type = "n", ylim = ylim, xaxt = "n",
      main = sprintf("%s (black: obs, blue: sim)", wy),
      xlab = "", ylab = ""
    )
    graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
    graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
    graphics::abline(v = ticks, col = "gray92", lty = "solid")
    graphics::lines(sub_df$datetime, sub_df$sim_flow_cfs, col = "steelblue", lwd = 1.3)
    graphics::lines(sub_df$datetime, sub_df$flow_cfs, col = "black", lwd = 1.1)
    # Format explicitly in UTC so local timezones west of Greenwich don't shift Oct 1 -> Sep
    graphics::axis(1, at = ticks, labels = format(ticks, "%b", tz = "UTC"), cex.axis = 0.85)
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 5. Daily cyclical hydrograph, linear + log10 (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_daily_cyclical <- function(x, filepath) {
  df <- as.data.frame(x, stringsAsFactors = FALSE)
  cyc <- stats::aggregate(
    cbind(sim_flow_cfs, flow_cfs) ~ month + day,
    data = df,
    FUN = mean
  )
  cyc$wyear <- ifelse(cyc$month >= 10L, 1999L, 2000L)
  cyc$plot_date <- ISOdatetime(cyc$wyear, cyc$month, cyc$day, 0, 0, 0, tz = "UTC")
  cyc <- cyc[order(cyc$plot_date), , drop = FALSE]

  grDevices::pdf(filepath, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)

  ticks <- seq(
    ISOdatetime(1999L, 10L, 1L, 0, 0, 0, tz = "UTC"),
    ISOdatetime(2000L, 10L, 1L, 0, 0, 0, tz = "UTC"),
    by = "1 month"
  )
  tick_lbls <- format(ticks, "%b", tz = "UTC")
  graphics::par(mfrow = c(2L, 1L), mar = c(3.0, 5.2, 2.5, 1.2), bty = "l", las = 1)
  lin_vals <- c(cyc$flow_cfs, cyc$sim_flow_cfs)
  lin_vals <- lin_vals[is.finite(lin_vals)]
  ylim_lin <- if (length(lin_vals) > 0L) range(lin_vals) else c(0, 1)
  graphics::plot(
    cyc$plot_date, cyc$flow_cfs,
    type = "n", ylim = ylim_lin, xaxt = "n",
    main = "black: obs, blue: sim", xlab = "", ylab = ""
  )
  graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
  graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
  graphics::abline(v = ticks, col = "gray92", lty = "solid")
  graphics::lines(cyc$plot_date, cyc$sim_flow_cfs, col = "steelblue", lwd = 1.4)
  graphics::lines(cyc$plot_date, cyc$flow_cfs, col = "black", lwd = 1.2)
  graphics::axis(1, at = ticks, labels = tick_lbls, cex.axis = 0.85)

  pos_vals <- c(cyc$flow_cfs, cyc$sim_flow_cfs)
  pos_vals <- pos_vals[is.finite(pos_vals) & pos_vals > 0]
  if (length(pos_vals) > 0L) {
    ylim_log <- range(pos_vals)
    obs_log <- ifelse(is.finite(cyc$flow_cfs) & cyc$flow_cfs > 0, cyc$flow_cfs, NA_real_)
    sim_log <- ifelse(is.finite(cyc$sim_flow_cfs) & cyc$sim_flow_cfs > 0, cyc$sim_flow_cfs, NA_real_)
    graphics::plot(
      cyc$plot_date, rep(ylim_log[1L], nrow(cyc)),
      type = "n", ylim = ylim_log, log = "y", xaxt = "n",
      main = "log scale", xlab = "", ylab = ""
    )
    graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
    graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
    graphics::abline(v = ticks, col = "gray92", lty = "solid")
    graphics::lines(cyc$plot_date, sim_log, col = "steelblue", lwd = 1.4)
    graphics::lines(cyc$plot_date, obs_log, col = "black", lwd = 1.2)
    graphics::axis(1, at = ticks, labels = tick_lbls, cex.axis = 0.85)
  } else {
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
    graphics::box(bty = "l")
    graphics::title(main = "log scale")
    graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
    graphics::text(0.5, 0.5, "No positive finite flows available for log scale", col = "gray40")
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 6. Monthly cyclical hydrograph + PBIAS/NSE dual-axis panel (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_monthly <- function(x, filepath) {
  df <- as.data.frame(x, stringsAsFactors = FALSE)
  months_u <- sort(unique(df$month))
  mthly <- data.frame(
    month = months_u,
    nse = vapply(months_u, function(m) {
      sub <- df[df$month == m, , drop = FALSE]
      NSE(sub$sim_flow_cfs, sub$flow_cfs)
    }, numeric(1L)),
    pbias = vapply(months_u, function(m) {
      sub <- df[df$month == m, , drop = FALSE]
      pbias(sub$sim_flow_cfs, sub$flow_cfs)
    }, numeric(1L)),
    flow_cfs = vapply(months_u, function(m) mean(df$flow_cfs[df$month == m]), numeric(1L)),
    sim_flow_cfs = vapply(months_u, function(m) mean(df$sim_flow_cfs[df$month == m]), numeric(1L)),
    stringsAsFactors = FALSE
  )
  mthly$wyear <- ifelse(mthly$month >= 10L, 1999L, 2000L)
  mthly$plot_date <- ISOdatetime(mthly$wyear, mthly$month, 15L, 0, 0, 0, tz = "UTC")
  mthly <- mthly[order(mthly$plot_date), , drop = FALSE]

  grDevices::pdf(filepath, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)

  m_labels <- format(mthly$plot_date, "%b", tz = "UTC")
  x_pos <- seq_len(nrow(mthly))
  graphics::par(mfrow = c(2L, 1L), mar = c(3.2, 5.2, 2.5, 4.5), bty = "l", las = 1)

  m_vals <- c(mthly$flow_cfs, mthly$sim_flow_cfs)
  m_vals <- m_vals[is.finite(m_vals)]
  ylim1 <- if (length(m_vals) > 0L) range(m_vals) else c(0, 1)
  graphics::plot(
    x_pos, mthly$flow_cfs,
    type = "n", ylim = ylim1, xaxt = "n",
    main = "black: obs, blue: sim", xlab = "", ylab = ""
  )
  graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
  graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
  graphics::abline(v = x_pos, col = "gray92", lty = "solid")
  graphics::lines(x_pos, mthly$sim_flow_cfs, col = "steelblue", lwd = 1.6)
  graphics::lines(x_pos, mthly$flow_cfs, col = "black", lwd = 1.4)
  graphics::axis(1, at = x_pos, labels = m_labels, cex.axis = 0.85)

  # Panel 2: PBIAS bars on left axis, NSE line on right axis (exact x-alignment via xaxs = "i")
  pb_vals <- mthly$pbias
  pb_vals[!is.finite(pb_vals)] <- NA_real_
  pb_fin <- pb_vals[is.finite(pb_vals)]
  pb_lim <- if (length(pb_fin) > 0L) range(c(0, pb_fin)) else c(-1, 1)
  pb_pad <- max(diff(pb_lim) * 0.08, 1)
  pb_lim <- c(pb_lim[1L] - pb_pad, pb_lim[2L] + pb_pad)
  bp <- graphics::barplot(
    pb_vals,
    names.arg = rep("", nrow(mthly)),
    col = "gray45",
    border = NA,
    ylim = pb_lim,
    ylab = ""
  )
  bp_x <- as.numeric(bp)
  bp_usr <- graphics::par("usr")
  graphics::axis(1, at = bp_x, labels = m_labels, tick = FALSE, cex.axis = 0.85)
  graphics::mtext("PBIAS (bars) [%]", side = 2, line = 3.6, las = 0)
  graphics::abline(h = 0, col = "gray60", lty = "dashed")
  graphics::par(new = TRUE)
  nse_vals <- mthly$nse
  nse_vals[!is.finite(nse_vals)] <- NA_real_
  nse_fin <- nse_vals[is.finite(nse_vals)]
  nse_lim <- if (length(nse_fin) > 0L) range(nse_fin) else c(0, 1)
  nse_pad <- max(diff(nse_lim) * 0.08, 0.05)
  nse_lim <- c(nse_lim[1L] - nse_pad, nse_lim[2L] + nse_pad)
  graphics::plot(
    bp_x, nse_vals,
    type = "o", pch = 16, cex = 0.75, lwd = 1.5, col = "black",
    xlim = bp_usr[1L:2L], ylim = nse_lim, xaxs = "i",
    axes = FALSE, xlab = "", ylab = ""
  )
  graphics::axis(4)
  graphics::mtext("NSE (line)", side = 4, line = 2.8, las = 0)
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 7. Cross-validation vs stationary bootstrap summary plot (cv-plots.R)
# ---------------------------------------------------------------------------- #

plot_cv_summary <- function(bs_performance, cv_performance, basin, caption, filepath,
                            bootstrap_folds = NULL) {
  metric_levels <- c("nnse", "npbias", "R2", "nkge")
  master <- rbind(
    data.frame(
      fold = as.character(bs_performance$fold),
      metric = as.character(bs_performance$metric),
      value = as.numeric(bs_performance$value),
      temporal = as.character(bs_performance$temporal),
      stringsAsFactors = FALSE
    ),
    data.frame(
      fold = as.character(cv_performance$fold),
      metric = as.character(cv_performance$metric),
      value = as.numeric(cv_performance$value),
      temporal = as.character(cv_performance$temporal),
      stringsAsFactors = FALSE
    )
  )
  master$metric <- factor(master$metric, levels = metric_levels)
  temporal_levels <- sort(unique(master$temporal))
  master$temporal <- factor(master$temporal, levels = temporal_levels)
  master$fold <- factor(master$fold)

  # 4-panel violin + jitter plot (300 dpi, 11x9 in)
  grDevices::png(filepath, width = 11, height = 9, units = "in", res = 300, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)

  cv_folds <- sort(unique(as.character(master$fold[master$fold != "BS"])))
  has_bootstrap <- any(is.finite(bs_performance$value))
  # Keep observed CV points for all folds. Label folds outside the bootstrap
  # comparison explicitly, and omit its legend symbol when it has no values.
  if (is.null(bootstrap_folds) && has_bootstrap) bootstrap_folds <- cv_folds
  fold_labels <- paste("Fold", cv_folds)
  cv_only <- !has_bootstrap | !cv_folds %in% bootstrap_folds
  fold_labels[cv_only] <- paste(fold_labels[cv_only], "(CV only)")
  fold_cols <- stats::setNames(
    okabe_ito_ramp(max(length(cv_folds), 1L), drop_black = TRUE)[seq_along(cv_folds)],
    cv_folds
  )
  n_temp <- length(temporal_levels)

  # Reserve outer margins: top for title, left for shared y-label, right for legend,
  # bottom for x-axis labels and caption.
  graphics::par(
    mfrow = c(length(metric_levels), 1L),
    oma = c(4.6, 3.2, 2.5, 8.5),
    mar = c(0.6, 2.0, 1.5, 0.5),
    cex.axis = 0.9
  )

  for (mi in seq_along(metric_levels)) {
    m_name <- metric_levels[mi]
    sub_bs <- master[master$metric == m_name & master$fold == "BS", , drop = FALSE]
    sub_cv <- master[master$metric == m_name & master$fold != "BS", , drop = FALSE]
    all_vals <- c(sub_bs$value, sub_cv$value)
    all_vals <- all_vals[is.finite(all_vals)]
    ylim <- if (length(all_vals) > 0L) range(all_vals) else c(0, 1)
    pad <- max(diff(ylim) * 0.08, 0.01)
    ylim <- c(ylim[1L] - pad, ylim[2L] + pad)

    graphics::plot(
      NA,
      xlim = c(0.5, n_temp + 0.5),
      ylim = ylim,
      xaxt = "n",
      xlab = "",
      ylab = "",
      xaxs = "i",
      las = 1
    )
    graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
    graphics::abline(v = seq_len(n_temp), col = "gray92", lty = "solid")

    # Strip header label
    graphics::mtext(m_name, side = 3, line = 0.2, cex = 0.95, font = 2)

    # Draw symmetric kernel-density violin for each temporal category
    for (ti in seq_len(n_temp)) {
      t_lbl <- temporal_levels[ti]
      vals <- sub_bs$value[as.character(sub_bs$temporal) == t_lbl]
      vals <- vals[is.finite(vals)]
      if (length(vals) >= 2L && stats::sd(vals) > 0) {
        d <- stats::density(vals, from = min(vals), to = max(vals), n = 128L)
        w <- 0.36 * d$y / max(d$y)
        graphics::polygon(
          x = c(ti - w, rev(ti + w)),
          y = c(d$x, rev(d$x)),
          col = "white",
          border = "black",
          lwd = 0.9
        )
      } else if (length(vals) >= 1L) {
        graphics::segments(ti - 0.2, vals[1L], ti + 0.2, vals[1L], col = "black", lwd = 1.2)
      }

      # Keep the same fold offsets and category labels when a value is
      # unavailable. Only draw points at finite metric scores.
      cv_t <- sub_cv[as.character(sub_cv$temporal) == t_lbl, , drop = FALSE]
      available <- is.finite(cv_t$value)
      if (any(available)) {
        offsets <- if (nrow(cv_t) == 1L) {
          0
        } else {
          seq(-0.08, 0.08, length.out = nrow(cv_t))
        }
        graphics::points(
          x = ti + offsets[available],
          y = cv_t$value[available],
          pch = 21,
          bg = fold_cols[as.character(cv_t$fold[available])],
          col = "black",
          cex = 1.1,
          lwd = 0.8
        )
      }
    }

    graphics::box(lwd = 1)
    if (mi == length(metric_levels)) {
      graphics::axis(
        1,
        at = seq_len(n_temp),
        labels = temporal_levels,
        tick = TRUE,
        padj = 0.5,
        cex.axis = 0.85
      )
    }
  }

  graphics::mtext(basin, side = 3, outer = TRUE, line = 0.7, cex = 1.2, font = 2)
  graphics::mtext("Metric Score", side = 2, outer = TRUE, line = 1.8, cex = 1.0)
  graphics::mtext(caption, side = 1, outer = TRUE, line = 3.2, adj = 1, cex = 0.75, col = "gray30")

  # Shared right-hand legend in outer margin
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  graphics::legend(
    "right",
    inset = c(0.01, 0),
    legend = c(if (has_bootstrap) "Stationary\nBootstrapping", fold_labels),
    pch = c(if (has_bootstrap) 22, rep(21, length(cv_folds))),
    pt.bg = c(if (has_bootstrap) "white", unname(fold_cols)),
    col = "black",
    pt.cex = c(if (has_bootstrap) 1.5, rep(1.2, length(cv_folds))),
    bty = "n",
    y.intersp = 1.3,
    cex = 0.85,
    title = "Legend"
  )

  invisible(filepath)
}
