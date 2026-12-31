# Unit tests for R/cli.R (CLI parser, core allocation, fill helpers, path utils).

cat("\n=== test-cli.R ===\n")

test_that("Controller help exposes timing and forcing adjustment options", {
  controller <- file.path(REPO_ROOT, "run-controller.R")
  help <- run_rscript(c(controller, "--help"))
  expect_identical(help$status, 0L)
  expect_true(any(grepl("--shift_sf", help$output, fixed = TRUE)))
  expect_true(any(grepl("--forcing_adj", help$output, fixed = TRUE)))
  invalid <- run_rscript(c(controller, "--forcing_adj", "all,pet"))
  expect_true(invalid$status != 0L)
  expect_true(any(grepl("forcing_adj must be all, none", invalid$output, fixed = TRUE)))
})

test_that("parse_cli_args handles flags, short aliases (-ov), --key=val, and multi-value nargs", {
  spec <- list(
    list(name = "overwrite", long = "--overwrite", short = "-ov", flag = TRUE, help = "Overwrite"),
    list(name = "dir", long = "--dir", short = "-d", type = "character", default = NA_character_, help = "Dir"),
    list(name = "basins", long = "--basins", short = "-b", type = "character", default = NA_character_, nargs = Inf, help = "Basins"),
    list(name = "seed", long = "--seed", short = "-s", type = "integer", default = NA_integer_, help = "Seed")
  )

  a <- parse_cli_args(spec, c("-ov", "--dir=C:\\Users\\My Dir\\runs", "-b", "FSSO3", "SAKW1", "--seed", "42"))
  expect_true(a$overwrite)
  expect_identical(a$dir, "C:\\Users\\My Dir\\runs")
  expect_identical(a$basins, c("FSSO3", "SAKW1"))
  expect_identical(a$seed, 42L)

  b <- parse_cli_args(spec, character(0L))
  expect_false(b$overwrite)
  expect_true(is.na(b$dir))
  expect_true(is.na(b$seed))
})

test_that("parse_cli_args returns formatted help when exit_on_help = FALSE", {
  spec <- list(
    list(name = "dir", long = "--dir", short = "-d", type = "character", default = "runs", help = "Input dir")
  )
  h <- parse_cli_args(spec, "--help", description = "Demo tool", prog = "demo.R", exit_on_help = FALSE)
  expect_true(inherits(h, "cli_help"))
  expect_true(grepl("usage: demo.R", h$help_text, fixed = TRUE))
  expect_true(grepl("--dir", h$help_text, fixed = TRUE))
})

test_that("parse_cli_args rejects unknown options and invalid integers", {
  spec <- list(
    list(name = "seed", long = "--seed", type = "integer", default = NA_integer_, help = "Seed")
  )
  expect_error(parse_cli_args(spec, "--bogus"), "Unknown argument")
  expect_error(parse_cli_args(spec, c("--seed", "3.5")), "expects an integer")
  expect_error(parse_cli_args(spec, c("--seed", "abc")), "expects an integer")
  expect_error(parse_cli_args(spec, "--seed"), "requires a value")
})

test_that("resolve_num_cores respects FULL, caps, and explicit 1-core requests on 2-core runners", {
  expect_identical(resolve_num_cores("FULL", avail_cores = 10L), 8L)
  expect_identical(resolve_num_cores("full", max_default = 6L, avail_cores = 10L), 6L)
  expect_identical(resolve_num_cores("FULL", avail_cores = 2L), 2L)
  expect_identical(resolve_num_cores("1", avail_cores = 2L), 1L)
  expect_identical(resolve_num_cores(2L, avail_cores = 2L), 2L)
  expect_identical(resolve_num_cores(12L, avail_cores = 10L), 8L)
  expect_error(resolve_num_cores("invalid", avail_cores = 4L), "not understood")
  expect_error(resolve_num_cores(0L, avail_cores = 4L), "not understood")
})

test_that("fill_na_locf and fill_na_nocb match vctrs max_fill = 4 and upward fill semantics", {
  x <- c(NA, 10, NA, NA, NA, NA, NA, 20, NA, NA, NA, NA, 30, NA, NA)
  expected_down <- c(NA, 10, 10, 10, 10, 10, NA, 20, 20, 20, 20, 20, 30, 30, 30)
  expect_identical(fill_na_locf(x, max_fill = 4L), expected_down)

  expect_identical(fill_na_locf(c(1, NA, NA, 5)), c(1, 1, 1, 5))
  expect_identical(fill_na_locf(c(NA_real_, NA_real_)), c(NA_real_, NA_real_))
  expect_identical(fill_na_nocb(c(NA, NA, 5, NA, 9)), c(5, 5, 5, 9, 9))
})

test_that("merge_by_date and read_csv_df/write_csv_df preserve hyphenated columns and join semantics", {
  x <- data.frame(year = c(2001L, 2000L), month = c(1L, 12L), day = c(1L, 31L), a = c(10, 20))
  y <- data.frame(year = c(2000L, 2002L), month = c(12L, 1L), day = c(31L, 1L), b = c(100, 200))

  m_inner <- merge_by_date(x, y, by = c("year", "month", "day"))
  expect_identical(nrow(m_inner), 1L)
  expect_identical(m_inner$a, 20)
  expect_identical(m_inner$b, 100)

  m_right <- merge_by_date(x, y, by = c("year", "month", "day"), all.y = TRUE)
  expect_identical(m_right$year, c(2000L, 2002L))
  expect_identical(m_right$a, c(20, NA_real_))
  expect_identical(m_right$b, c(100, 200))

  m_full <- merge_by_date(x, y, by = c("year", "month", "day"), all = TRUE)
  expect_identical(m_full$year, c(2000L, 2001L, 2002L))
  expect_identical(m_full$a, c(20, 10, NA_real_))
  expect_identical(m_full$b, c(100, NA_real_, 200))

  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  df <- data.frame("swe_FSSO3-1" = c(1.5, NA_real_), imputed = c(TRUE, FALSE), check.names = FALSE)
  write_csv_df(df, tmp)
  rt <- read_csv_df(tmp)
  expect_identical(names(rt), c("swe_FSSO3-1", "imputed"))
  expect_identical(rt[["swe_FSSO3-1"]], c(1.5, NA_real_))
  expect_identical(rt$imputed, c(TRUE, FALSE))
})
