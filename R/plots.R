# Plotting routines with dual backends: `ggplot2` (default) and pure `base` R.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# `ggplot2` is loaded lazily only when `backend == "ggplot2"`. Running with
# `backend == "base"` uses only base `graphics`, `grDevices`, and `stats`,
# allowing evaluation of a zero-ggplot2 footprint (nwsrfsr + data.table only).

#' Generate `n` distinct colorblind-safe colors using base R's Okabe-Ito palette.
okabe_ito_ramp <- function(n, drop_black = FALSE) {
  base_pal <- unname(grDevices::palette.colors(8L, palette = "Okabe-Ito"))
  if (isTRUE(drop_black)) base_pal <- base_pal[-1L]
  if (n <= length(base_pal)) {
    return(base_pal[seq_len(n)])
  }
  grDevices::colorRampPalette(base_pal)(n)
}

require_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for --plot_backend ggplot2. ",
      "Install ggplot2 or pass --plot_backend base.",
      call. = FALSE
    )
  }
}

# ---------------------------------------------------------------------------- #
# 1. Objective function evolution trace (run-controller.R)
# ---------------------------------------------------------------------------- #

plot_objfun_trace <- function(f_trace, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
  df <- data.frame(
    iter = seq_len(nrow(f_trace)),
    obj_fun = as.numeric(f_trace$obj_fun)
  )
  # Drop the first 100 burn-in iterations only when enough iterations exist
  if (nrow(df) > 100L) {
    df <- df[-seq_len(100L), , drop = FALSE]
  }

  if (backend == "ggplot2") {
    require_ggplot2()
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_point(ggplot2::aes(x = .data$iter, y = .data$obj_fun)) +
      ggplot2::labs(
        title = "Auto Calibration Evolution",
        x = "Iteration",
        y = "Objective Function Score"
      ) +
      ggplot2::theme_bw()
    ggplot2::ggsave(filepath, p, width = 10, height = 8)
  } else {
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
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 2. Normalized parameter trajectories (run-controller.R)
# ---------------------------------------------------------------------------- #

plot_param_trajectories <- function(p_trace, f_trace, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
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

  if (backend == "ggplot2") {
    require_ggplot2()
    long_df <- data.frame(
      iter = rep(iter, times = n_pars),
      variable = factor(rep(par_names, each = nrow(p_trace)), levels = par_names),
      value = as.numeric(norm_mat),
      stringsAsFactors = FALSE
    )
    p <- ggplot2::ggplot(long_df) +
      ggplot2::geom_line(ggplot2::aes(x = .data$iter, y = .data$value, color = .data$variable)) +
      ggplot2::labs(
        title = "Normalized Parameter Trajectories",
        x = "Iteration",
        y = "Normalized Value [0-1]",
        color = "Parameter"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = "right") +
      ggplot2::scale_color_manual(values = cols)
    ggplot2::ggsave(filepath, p, width = 10, height = 8)
  } else {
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
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 3. Obs vs Sim scatter plot (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_scatter <- function(x, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
  df <- as.data.frame(x)

  if (backend == "ggplot2") {
    require_ggplot2()
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_point(ggplot2::aes(x = .data$flow_cfs, y = .data$sim_flow_cfs)) +
      ggplot2::geom_abline(slope = 1, intercept = 0) +
      ggplot2::labs(x = "Observed Flow [cfs]", y = "Simulated Flow [cfs]") +
      ggplot2::theme_minimal()
    ggplot2::ggsave(filepath, p, width = 6, height = 6)
  } else {
    grDevices::pdf(filepath, width = 6, height = 6)
    on.exit(grDevices::dev.off(), add = TRUE)
    lim <- range(c(df$flow_cfs, df$sim_flow_cfs), na.rm = TRUE)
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
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 4. Annual water-year hydrographs (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_annual_hydrographs <- function(x, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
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

  if (backend == "ggplot2") {
    require_ggplot2()
    for (wy in wyears) {
      sub_df <- daily[daily$wyear == wy, , drop = FALSE]
      p <- ggplot2::ggplot(sub_df) +
        ggplot2::geom_line(ggplot2::aes(x = .data$datetime, y = .data$sim_flow_cfs), color = "steelblue") +
        ggplot2::geom_line(ggplot2::aes(x = .data$datetime, y = .data$flow_cfs)) +
        ggplot2::theme_minimal() +
        ggplot2::ggtitle(sprintf("%s (black: obs, blue: sim)", wy)) +
        ggplot2::xlab("") +
        ggplot2::ylab("Flow [cfs]") +
        ggplot2::scale_x_datetime(date_labels = "%b", date_breaks = "1 month", minor_breaks = NULL)
      print(p)
    }
  } else {
    for (wy in wyears) {
      sub_df <- daily[daily$wyear == wy, , drop = FALSE]
      sub_df <- sub_df[order(sub_df$datetime), , drop = FALSE]
      ylim <- range(c(sub_df$flow_cfs, sub_df$sim_flow_cfs), na.rm = TRUE)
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
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 5. Daily cyclical hydrograph, linear + log10 (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_daily_cyclical <- function(x, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
  dt <- data.table::as.data.table(x)
  cyc <- as.data.frame(dt[, list(
    sim_flow_cfs = mean(sim_flow_cfs),
    flow_cfs = mean(flow_cfs)
  ), by = .(month, day)])
  cyc$wyear <- ifelse(cyc$month >= 10L, 1999L, 2000L)
  cyc$plot_date <- ISOdatetime(cyc$wyear, cyc$month, cyc$day, 0, 0, 0, tz = "UTC")
  cyc <- cyc[order(cyc$plot_date), , drop = FALSE]

  grDevices::pdf(filepath, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)

  if (backend == "ggplot2") {
    require_ggplot2()
    p1 <- ggplot2::ggplot(cyc) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$flow_cfs)) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$sim_flow_cfs), color = "steelblue") +
      ggplot2::scale_x_datetime(date_labels = "%b", date_breaks = "1 month", minor_breaks = NULL) +
      ggplot2::ggtitle("black: obs, blue: sim") +
      ggplot2::xlab("") +
      ggplot2::ylab("Flow [cfs]") +
      ggplot2::theme_minimal()
    p2 <- ggplot2::ggplot(cyc) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$flow_cfs)) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$sim_flow_cfs), color = "steelblue") +
      ggplot2::scale_x_datetime(date_labels = "%b", date_breaks = "1 month", minor_breaks = NULL) +
      ggplot2::scale_y_continuous(trans = "log10") +
      ggplot2::ggtitle("log scale") +
      ggplot2::xlab("") +
      ggplot2::ylab("Flow [cfs]") +
      ggplot2::theme_minimal()
    g1 <- ggplot2::ggplotGrob(p1)
    g2 <- ggplot2::ggplotGrob(p2)
    g <- rbind(g1, g2, size = "first")
    g$widths <- grid::unit.pmax(g1$widths, g2$widths)
    grid::grid.draw(g)
  } else {
    ticks <- seq(
      ISOdatetime(1999L, 10L, 1L, 0, 0, 0, tz = "UTC"),
      ISOdatetime(2000L, 10L, 1L, 0, 0, 0, tz = "UTC"),
      by = "1 month"
    )
    tick_lbls <- format(ticks, "%b", tz = "UTC")
    graphics::par(mfrow = c(2L, 1L), mar = c(3.0, 5.2, 2.5, 1.2), bty = "l", las = 1)
    ylim_lin <- range(c(cyc$flow_cfs, cyc$sim_flow_cfs), na.rm = TRUE)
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
    ylim_log <- range(pos_vals)
    graphics::plot(
      cyc$plot_date, cyc$flow_cfs,
      type = "n", ylim = ylim_log, log = "y", xaxt = "n",
      main = "log scale", xlab = "", ylab = ""
    )
    graphics::mtext("Flow [cfs]", side = 2, line = 3.9, las = 0)
    graphics::grid(nx = NA, ny = NULL, col = "gray90", lty = "solid")
    graphics::abline(v = ticks, col = "gray92", lty = "solid")
    graphics::lines(cyc$plot_date, cyc$sim_flow_cfs, col = "steelblue", lwd = 1.4)
    graphics::lines(cyc$plot_date, cyc$flow_cfs, col = "black", lwd = 1.2)
    graphics::axis(1, at = ticks, labels = tick_lbls, cex.axis = 0.85)
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 6. Monthly cyclical hydrograph + PBIAS/NSE dual-axis panel (postprocess.R)
# ---------------------------------------------------------------------------- #

plot_monthly <- function(x, filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)
  dt <- data.table::as.data.table(x)
  mthly <- as.data.frame(dt[, list(
    nse = NSE(sim_flow_cfs, flow_cfs),
    pbias = pbias(sim_flow_cfs, flow_cfs),
    flow_cfs = mean(flow_cfs),
    sim_flow_cfs = mean(sim_flow_cfs)
  ), by = month])
  mthly$wyear <- ifelse(mthly$month >= 10L, 1999L, 2000L)
  mthly$plot_date <- ISOdatetime(mthly$wyear, mthly$month, 15L, 0, 0, 0, tz = "UTC")
  mthly <- mthly[order(mthly$plot_date), , drop = FALSE]

  pbias_range <- diff(range(mthly$pbias, na.rm = TRUE))
  nse_range <- diff(range(mthly$nse, na.rm = TRUE))
  scale_fac <- if (is.finite(pbias_range) && pbias_range > 0 && is.finite(nse_range) && nse_range > 0) {
    nse_range / pbias_range
  } else {
    1
  }

  grDevices::pdf(filepath, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)

  if (backend == "ggplot2") {
    require_ggplot2()
    p1 <- ggplot2::ggplot(mthly) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$flow_cfs)) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$sim_flow_cfs), color = "steelblue") +
      ggplot2::scale_x_datetime(date_labels = "%b", date_breaks = "1 month") +
      ggplot2::ggtitle("black: obs, blue: sim") +
      ggplot2::xlab("") +
      ggplot2::ylab("Flow [cfs]") +
      ggplot2::theme_minimal()
    p2 <- ggplot2::ggplot(mthly) +
      ggplot2::geom_col(ggplot2::aes(x = .data$plot_date, y = .data$pbias)) +
      ggplot2::geom_line(ggplot2::aes(x = .data$plot_date, y = .data$nse / scale_fac)) +
      ggplot2::scale_y_continuous(
        sec.axis = ggplot2::sec_axis(~ . * scale_fac, name = "NSE (line)")
      ) +
      ggplot2::scale_x_datetime(date_labels = "%b", date_breaks = "1 month", minor_breaks = NULL) +
      ggplot2::xlab("") +
      ggplot2::ylab("PBIAS (bars) [%]") +
      ggplot2::theme_minimal()
    g1 <- ggplot2::ggplotGrob(p1)
    g2 <- ggplot2::ggplotGrob(p2)
    g <- rbind(g1, g2, size = "first")
    g$widths <- grid::unit.pmax(g1$widths, g2$widths)
    grid::grid.draw(g)
  } else {
    m_labels <- format(mthly$plot_date, "%b", tz = "UTC")
    x_pos <- seq_len(nrow(mthly))
    graphics::par(mfrow = c(2L, 1L), mar = c(3.2, 5.2, 2.5, 4.5), bty = "l", las = 1)

    ylim1 <- range(c(mthly$flow_cfs, mthly$sim_flow_cfs), na.rm = TRUE)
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
    pb_lim <- range(c(0, mthly$pbias), na.rm = TRUE)
    pb_pad <- max(diff(pb_lim) * 0.08, 1)
    pb_lim <- c(pb_lim[1L] - pb_pad, pb_lim[2L] + pb_pad)
    bp <- graphics::barplot(
      mthly$pbias,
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
    nse_lim <- range(mthly$nse, na.rm = TRUE)
    nse_pad <- max(diff(nse_lim) * 0.08, 0.05)
    nse_lim <- c(nse_lim[1L] - nse_pad, nse_lim[2L] + nse_pad)
    graphics::plot(
      bp_x, mthly$nse,
      type = "o", pch = 16, cex = 0.75, lwd = 1.5, col = "black",
      xlim = bp_usr[1L:2L], ylim = nse_lim, xaxs = "i",
      axes = FALSE, xlab = "", ylab = ""
    )
    graphics::axis(4)
    graphics::mtext("NSE (line)", side = 4, line = 2.8, las = 0)
  }
  invisible(filepath)
}

# ---------------------------------------------------------------------------- #
# 7. Cross-validation vs stationary bootstrap summary plot (cv-plots.R)
# ---------------------------------------------------------------------------- #

plot_cv_summary <- function(bs_performance, cv_performance, basin, caption,
                            filepath, backend = c("ggplot2", "base")) {
  backend <- match.arg(backend)

  metric_levels <- c("nnse", "npbias", "R2", "nkge")
  master <- rbind(
    data.frame(
      fold = as.character(bs_performance$fold),
      metric = as.character(bs_performance$metric),
      value = as.numeric(bs_performance$value),
      type = as.character(bs_performance$type),
      temporal = as.character(bs_performance$temporal),
      stringsAsFactors = FALSE
    ),
    data.frame(
      fold = as.character(cv_performance$fold),
      metric = as.character(cv_performance$metric),
      value = as.numeric(cv_performance$value),
      type = as.character(cv_performance$type),
      temporal = as.character(cv_performance$temporal),
      stringsAsFactors = FALSE
    )
  )
  master$metric <- factor(master$metric, levels = metric_levels)
  temporal_levels <- sort(unique(master$temporal))
  master$temporal <- factor(master$temporal, levels = temporal_levels)
  master$type <- factor(master$type)
  master$fold <- factor(master$fold)

  if (backend == "ggplot2") {
    require_ggplot2()
    bs_df <- master[master$fold == "BS", , drop = FALSE]
    cv_df <- master[master$fold != "BS", , drop = FALSE]

    g <- ggplot2::ggplot() +
      ggplot2::geom_violin(
        data = bs_df,
        ggplot2::aes(x = .data$temporal, y = .data$value, color = .data$type),
        fill = "white"
      ) +
      ggplot2::geom_jitter(
        data = cv_df,
        ggplot2::aes(x = .data$temporal, y = .data$value, fill = .data$fold),
        height = 0, width = 0.05, shape = 21, size = 2
      ) +
      ggplot2::scale_color_manual("", values = rep("black", 5L)) +
      ggplot2::facet_wrap(ggplot2::vars(.data$metric), ncol = 1L, scales = "free_y") +
      ggplot2::ylab("Metric Score") +
      ggplot2::xlab("") +
      ggplot2::ggtitle(basin) +
      ggplot2::labs(caption = caption) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks.x.bottom = ggplot2::element_line(colour = "black", linewidth = 0.5),
        plot.title = ggplot2::element_text(hjust = 0.5),
        text = ggplot2::element_text(size = 10)
      )
    ggplot2::ggsave(filepath, g, width = 11, height = 9, bg = "white")
  } else {
    # Pure base-R 4-panel violin + jitter plot (300 dpi, 11x9 in matching ggplot2)
    grDevices::png(filepath, width = 11, height = 9, units = "in", res = 300, bg = "white")
    on.exit(grDevices::dev.off(), add = TRUE)

    cv_folds <- sort(unique(as.character(master$fold[master$fold != "BS"])))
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

      # Strip header label matching facet_wrap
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

        # Deterministic slight horizontal offset per fold so points don't collide
        cv_t <- sub_cv[as.character(sub_cv$temporal) == t_lbl, , drop = FALSE]
        if (nrow(cv_t) > 0L) {
          offsets <- if (nrow(cv_t) == 1L) {
            0
          } else {
            seq(-0.08, 0.08, length.out = nrow(cv_t))
          }
          graphics::points(
            x = ti + offsets,
            y = cv_t$value,
            pch = 21,
            bg = fold_cols[as.character(cv_t$fold)],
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
      legend = c("Stationary\nBootstrapping", paste("Fold", cv_folds)),
      pch = c(22, rep(21, length(cv_folds))),
      pt.bg = c("white", unname(fold_cols)),
      col = "black",
      pt.cex = c(1.5, rep(1.2, length(cv_folds))),
      bty = "n",
      y.intersp = 1.3,
      cex = 0.85,
      title = "Legend"
    )
  }

  invisible(filepath)
}
