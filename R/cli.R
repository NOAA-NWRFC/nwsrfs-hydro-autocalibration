# Lightweight base-R CLI parser, path helpers, and vector utilities.
#
# Written by Cameron Bracken and Geoffrey Walters (2025-2026)
# Please see the LICENSE file for license information
#
# Replaces argparser (GPL >= 3), box, crayon, stringr, and vctrs::vec_fill_missing
# with pure base R so the repository has zero GPL dependencies and scripts can run
# from any working directory on Linux, macOS, and Windows.

#' Resolve the directory containing the currently executing script.
#'
#' Handles `--file=...` passed by Rscript (including Windows backslashes and
#' spaces in paths) and falls back to `default` when run interactively.
get_script_dir <- function(default = getwd()) {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_path <- sub("^--file=", "", file_arg[1L])
    return(normalizePath(dirname(script_path), winslash = "/", mustWork = FALSE))
  }
  normalizePath(default, winslash = "/", mustWork = FALSE)
}

#' Source R/obj_fun.R into an isolated environment that can see R/metrics.R.
#'
#' Keeping objective functions in a dedicated environment preserves the
#' `obj_funs[[paste0(obj_fun, "_obj")]]` lookup contract and lets
#' `dput(obj_funs[[...]], ...)` export the chosen objective function cleanly.
load_obj_funs <- function(r_dir, parent_env = globalenv()) {
  env <- new.env(parent = parent_env)
  sys.source(file.path(r_dir, "metrics.R"), envir = env)
  sys.source(file.path(r_dir, "obj_fun.R"), envir = env)
  env
}

#' Format help text from a CLI argument specification list.
format_cli_help <- function(spec, description = "", prog = NULL) {
  if (is.null(prog)) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    prog <- if (length(file_arg) > 0L) basename(sub("^--file=", "", file_arg[1L])) else "script.R"
  }

  flags <- Filter(function(x) isTRUE(x$flag), spec)
  opts <- Filter(function(x) !isTRUE(x$flag), spec)

  usage_parts <- c(
    "[--help]",
    vapply(flags, function(x) paste0("[", x$long, "]"), character(1L)),
    vapply(opts, function(x) {
      val <- toupper(sub("^--", "", x$long))
      if (is.infinite(x$nargs %||% 1)) val <- paste0(val, " ...")
      paste0("[", x$long, " ", val, "]")
    }, character(1L))
  )

  lines <- c(
    paste0("usage: ", prog, " ", paste(usage_parts, collapse = " ")),
    ""
  )
  if (nzchar(description)) {
    lines <- c(lines, description, "")
  }

  fmt_entry <- function(x) {
    names_str <- if (!is.null(x$short) && nzchar(x$short)) {
      paste0(x$short, ", ", x$long)
    } else {
      x$long
    }
    def_txt <- ""
    if (!isTRUE(x$flag) && !is.null(x$default)) {
      if (length(x$default) == 1L && is.na(x$default)) {
        def_txt <- " [default: none]"
      } else {
        def_txt <- paste0(" [default: ", paste(x$default, collapse = ", "), "]")
      }
    }
    sprintf("  %-20s %s%s", names_str, x$help %||% "", def_txt)
  }

  lines <- c(
    lines,
    "flags:",
    sprintf("  %-20s %s", "-h, --help", "show this help message and exit"),
    vapply(flags, fmt_entry, character(1L))
  )

  if (length(opts) > 0L) {
    lines <- c(lines, "", "optional arguments:", vapply(opts, fmt_entry, character(1L)))
  }

  paste(lines, collapse = "\n")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Parse command-line arguments according to a declarative specification.
#'
#' Each element of `spec` is a list with fields:
#'   - `name`: target list entry name (defaults to `long` without leading `--`)
#'   - `long`: long option name starting with `--`
#'   - `short`: optional short alias (e.g., `-d` or `-ov`)
#'   - `flag`: logical; if TRUE, boolean flag defaulting to FALSE
#'   - `default`: default value when not supplied
#'   - `type`: `"character"`, `"integer"`, `"double"`, or `"logical"`
#'   - `nargs`: `1` (default) or `Inf` (one or more values)
#'   - `help`: help string
#'
#' Supports `--key val`, `--key=val`, short aliases, multi-value options, and
#' `--help` / `-h`. Set `exit_on_help = FALSE` in unit tests to return help text
#' instead of terminating the R session.
parse_cli_args <- function(spec, argv = commandArgs(trailingOnly = TRUE),
                           description = "", prog = NULL, exit_on_help = TRUE) {
  # Build lookup from token (--long / -short) to spec index
  lookup <- list()
  res <- list()
  for (i in seq_along(spec)) {
    item <- spec[[i]]
    nm <- item$name %||% sub("^--", "", item$long)
    spec[[i]]$name <- nm
    if (isTRUE(item$flag)) {
      res[[nm]] <- isTRUE(item$default)
    } else {
      res[[nm]] <- if ("default" %in% names(item)) item$default else NA_character_
    }
    lookup[[item$long]] <- i
    if (!is.null(item$short) && nzchar(item$short)) {
      lookup[[item$short]] <- i
    }
  }

  # Expand --key=value tokens cleanly while keeping values containing '=' intact
  tokens <- character(0L)
  for (tok in argv) {
    if (grepl("^--[^=]+=", tok)) {
      eq_pos <- regexpr("=", tok, fixed = TRUE)[1L]
      tokens <- c(tokens, substr(tok, 1L, eq_pos - 1L), substr(tok, eq_pos + 1L, nchar(tok)))
    } else {
      tokens <- c(tokens, tok)
    }
  }

  # Check for help anywhere in tokens before validating
  if (any(tokens %in% c("-h", "--help"))) {
    help_txt <- format_cli_help(spec, description = description, prog = prog)
    if (isTRUE(exit_on_help)) {
      cat(help_txt, "\n", sep = "")
      quit(save = "no", status = 0L)
    }
    return(structure(list(help_text = help_txt), class = "cli_help"))
  }

  coerce_val <- function(vals, type, opt_name) {
    if (is.null(type) || identical(type, "character")) return(as.character(vals))
    if (identical(type, "integer")) {
      out <- suppressWarnings(as.integer(vals))
      num <- suppressWarnings(as.numeric(vals))
      if (any(is.na(out)) || any(out != num)) {
        stop(sprintf("Argument %s expects an integer, got: %s", opt_name, paste(vals, collapse = " ")), call. = FALSE)
      }
      return(out)
    }
    if (identical(type, "double")) {
      out <- suppressWarnings(as.numeric(vals))
      if (any(is.na(out))) {
        stop(sprintf("Argument %s expects a number, got: %s", opt_name, paste(vals, collapse = " ")), call. = FALSE)
      }
      return(out)
    }
    if (identical(type, "logical")) {
      out <- as.logical(vals)
      if (any(is.na(out))) {
        stop(sprintf("Argument %s expects TRUE/FALSE, got: %s", opt_name, paste(vals, collapse = " ")), call. = FALSE)
      }
      return(out)
    }
    stop(sprintf("Unsupported CLI type '%s' for %s", type, opt_name), call. = FALSE)
  }

  i <- 1L
  n <- length(tokens)
  while (i <= n) {
    tok <- tokens[i]
    idx <- lookup[[tok]]
    if (is.null(idx)) {
      stop(sprintf("Unknown argument: %s (run with --help for usage)", tok), call. = FALSE)
    }
    item <- spec[[idx]]
    if (isTRUE(item$flag)) {
      res[[item$name]] <- TRUE
      i <- i + 1L
    } else {
      nargs <- item$nargs %||% 1L
      if (is.infinite(nargs)) {
        vals <- character(0L)
        j <- i + 1L
        while (j <= n && is.null(lookup[[tokens[j]]])) {
          vals <- c(vals, tokens[j])
          j <- j + 1L
        }
        if (length(vals) == 0L) {
          stop(sprintf("Option %s requires at least one value", tok), call. = FALSE)
        }
        res[[item$name]] <- coerce_val(vals, item$type, tok)
        i <- j
      } else {
        if (i + 1L > n) {
          stop(sprintf("Option %s requires a value", tok), call. = FALSE)
        }
        res[[item$name]] <- coerce_val(tokens[i + 1L], item$type, tok)
        i <- i + 2L
      }
    }
  }

  res
}

#' Resolve requested worker core count safely across platforms.
#'
#' Accepts `"FULL"` (case-insensitive) or a positive integer (numeric or string).
#' Keeps 2 cores free on machines with >= 4 cores; on smaller runners (e.g. 2-core
#' CI VMs) allows up to `min(avail, 2)` without overriding a smaller request like 1.
resolve_num_cores <- function(n_cores, max_default = Inf, avail_cores = NULL) {
  if (is.null(avail_cores)) {
    avail_cores <- parallel::detectCores(logical = TRUE)
    if (is.na(avail_cores) || avail_cores < 1L) avail_cores <- 1L
  }
  avail_cores <- as.integer(avail_cores)
  max_allowed <- if (avail_cores < 4L) min(avail_cores, 2L) else avail_cores - 2L

  if (is.character(n_cores) && length(n_cores) == 1L && toupper(trimws(n_cores)) == "FULL") {
    return(as.integer(min(max_allowed, max_default)))
  }

  parsed <- suppressWarnings(as.numeric(n_cores))
  if (length(parsed) != 1L || is.na(parsed) || parsed < 1 || parsed != as.integer(parsed)) {
    stop("num_cores argument not understood (expected positive integer or 'FULL'), exiting", call. = FALSE)
  }

  as.integer(min(as.integer(parsed), max_allowed))
}

#' Last-observation-carried-forward (downward fill) with optional max_fill cap.
#'
#' Matches `vctrs::vec_fill_missing(x, direction = "down", max_fill = max_fill)`:
#' fills up to `max_fill` consecutive NAs immediately following a non-NA value,
#' leaving leading NAs and NAs beyond `max_fill` as NA.
fill_na_locf <- function(x, max_fill = Inf) {
  n <- length(x)
  if (n == 0L || !anyNA(x)) return(x)
  not_na <- !is.na(x)
  if (!any(not_na)) return(x)

  grp <- cumsum(not_na)
  valid <- grp > 0L
  obs_pos <- which(not_na)
  last_pos <- obs_pos[grp[valid]]
  dist <- which(valid) - last_pos
  fill_idx <- which(valid)[dist > 0L & dist <= max_fill]
  if (length(fill_idx) > 0L) {
    x[fill_idx] <- x[obs_pos[grp[fill_idx]]]
  }
  x
}

#' Next-observation-carried-backward (upward fill) with optional max_fill cap.
#'
#' Matches `tidyr::fill(..., .direction = "up")` / `vctrs::vec_fill_missing(..., "up")`.
fill_na_nocb <- function(x, max_fill = Inf) {
  if (length(x) == 0L || !anyNA(x)) return(x)
  rev(fill_na_locf(rev(x), max_fill = max_fill))
}

#' Read a CSV file as a plain data.frame preserving exact column names (including hyphens).
read_csv_df <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
}

#' Write a data.frame to CSV with unquoted values and explicit NA strings.
write_csv_df <- function(df, path) {
  utils::write.csv(df, file = path, row.names = FALSE, quote = FALSE, na = "NA")
}

#' Row-bind a list of data.frames, dropping NULL/empty elements and resetting row names.
rbind_dfs <- function(lst) {
  lst <- Filter(function(x) !is.null(x) && nrow(x) > 0L, lst)
  if (length(lst) == 0L) return(data.frame())
  out <- do.call(rbind, lst)
  rownames(out) <- NULL
  out
}

#' Compute an exact sortable numeric timestamp key for (year, month, day[, hour]).
make_date_key <- function(df, by = c("year", "month", "day")) {
  if ("hour" %in% by) {
    as.numeric(df$year) * 1e6 + as.numeric(df$month) * 1e4 +
      as.numeric(df$day) * 1e2 + as.numeric(df$hour)
  } else {
    as.numeric(df$year) * 1e4 + as.numeric(df$month) * 1e2 + as.numeric(df$day)
  }
}

#' Fast base-R merge on unique (year, month, day[, hour]) keys.
#'
#' Uses O(n) hash `match()` when keys are unique and non-key columns do not
#' collide, falling back to `base::merge()` otherwise. Preserves column order:
#' `by`, then `x` non-key columns, then `y` non-key columns, sorted by `by`.
merge_by_date <- function(x, y, by, all = FALSE, all.x = all, all.y = all, sort = TRUE) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  y <- as.data.frame(y, stringsAsFactors = FALSE)
  kx <- make_date_key(x, by)
  ky <- make_date_key(y, by)

  x_extra <- setdiff(names(x), by)
  y_extra <- setdiff(names(y), by)

  if (anyDuplicated(kx) || anyDuplicated(ky) || length(intersect(x_extra, y_extra)) > 0L) {
    res <- base::merge(x, y, by = by, all = all, all.x = all.x, all.y = all.y, sort = sort)
    rownames(res) <- NULL
    return(res)
  }

  if (all.x && all.y) {
    extra_y <- !(ky %in% kx)
    all_keys <- c(kx, ky[extra_y])
    key_df <- rbind(x[, by, drop = FALSE], y[extra_y, by, drop = FALSE])
  } else if (all.y) {
    all_keys <- ky
    key_df <- y[, by, drop = FALSE]
  } else if (all.x) {
    all_keys <- kx
    key_df <- x[, by, drop = FALSE]
  } else {
    keep_x <- kx %in% ky
    all_keys <- kx[keep_x]
    key_df <- x[keep_x, by, drop = FALSE]
  }

  if (isTRUE(sort) && length(all_keys) > 1L) {
    ord <- order(all_keys)
    all_keys <- all_keys[ord]
    key_df <- key_df[ord, , drop = FALSE]
  }

  ix <- match(all_keys, kx)
  iy <- match(all_keys, ky)

  out <- key_df
  for (col in x_extra) out[[col]] <- x[[col]][ix]
  for (col in y_extra) out[[col]] <- y[[col]][iy]
  rownames(out) <- NULL
  out
}

# Publish a completed run using same-parent renames. Keep the backup if even
# rollback fails, and defer R interrupts across the two renames.
publish_results <- function(stage, target, overwrite) {
  backup <- NULL
  if (file.exists(target)) {
    if (!overwrite || !dir.exists(target)) {
      stop("Results path already exists: ", target, call. = FALSE)
    }
    backup <- tempfile(paste0(".backup_", basename(target), "_"), dirname(target))
  }

  suspendInterrupts({
    if (!is.null(backup) && !file.rename(target, backup)) {
      stop("Cannot back up existing results: ", target, call. = FALSE)
    }
    published <- FALSE
    tryCatch({
      if (file.exists(target) || !file.rename(stage, target)) {
        stop("Cannot publish results to ", target, call. = FALSE)
      }
      published <- TRUE
    }, finally = {
      if (!published && !is.null(backup)) {
        if (file.exists(target) || !suppressWarnings(file.rename(backup, target))) {
          stop("Rollback failed. Previous results remain at ", backup, call. = FALSE)
        }
      }
    })
  })

  if (!is.null(backup) && unlink(backup, recursive = TRUE, expand = FALSE) != 0L) {
    warning("Published results but could not remove backup: ", backup, call. = FALSE)
  }
  invisible(target)
}
