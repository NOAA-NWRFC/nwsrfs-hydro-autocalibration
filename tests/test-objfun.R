# Unit tests for R/metrics.R and R/obj_fun.R.

cat("\n=== test-objfun.R ===\n")

test_that("R/metrics.R satisfies exact identities and paired NA handling", {
  obs <- c(10, 20, 30, 40, 50, NA, 60)
  sim <- c(10, 20, 30, 40, 50, 99, 60)
  expect_equal(NSE(sim, obs), 1)
  expect_equal(KGE(sim, obs, method = "2009"), 1)
  expect_equal(KGE(sim, obs, method = "2012"), 1)
  expect_equal(KGElf(sim, obs, method = "2012"), 1)
  expect_equal(pbias(sim, obs), 0)
  expect_equal(rPearson(sim, obs), 1)

  # Weighted KGE must respond to s
  sim2 <- c(12, 18, 35, 38, 55, NA, 58)
  k_eq <- KGE(sim2, obs, s = c(1, 1, 1), method = "2012")
  k_wt <- KGE(sim2, obs, s = c(2, 0.5, 0.5), method = "2012")
  expect_true(abs(k_eq - k_wt) > 1e-4, "weighted KGE differs from unweighted")
})

test_that("kge_fun and kgelf_fun forward weighting vector s into KGE/KGElf (regression)", {
  env <- load_obj_funs(R_DIR)
  df <- data.frame(
    flow_cfs = c(10, 25, 40, 15, 60, 35, 20, 80, 50, 30),
    sim_flow_cfs = c(12, 20, 48, 13, 52, 40, 22, 70, 55, 28)
  )
  s_wt <- c(0.5, 0.3, 0.2)
  expect_equal(env$kge_fun(df, s = s_wt), KGE(df$sim_flow_cfs, df$flow_cfs, s = s_wt, method = "2012") * -100)
  expect_true(abs(env$kge_fun(df, s = s_wt) - env$kge_fun(df)) > 1e-3)

  expect_equal(env$kgelf_fun(df, s = s_wt), KGElf(df$sim_flow_cfs, df$flow_cfs, s = s_wt, method = "2012") * -100)
  expect_true(abs(env$kgelf_fun(df, s = s_wt) - env$kgelf_fun(df)) > 1e-3)
})

test_that("All standard objective functions evaluate cleanly with NAs and filters", {
  env <- load_obj_funs(R_DIR)
  set.seed(7L)
  n_d <- 400L
  daily <- data.frame(
    year = 2000L,
    month = rep(1:12, length.out = n_d),
    day = rep(1:28, length.out = n_d),
    flow_cfs = c(NA_real_, seq(100, 4000, length.out = n_d - 1L)),
    sim_flow_cfs = c(100, seq(100, 4000, length.out = n_d - 1L) * stats::runif(n_d - 1L, 0.85, 1.15))
  )
  inst <- data.frame(
    year = 2000L,
    month = rep(1:12, length.out = n_d),
    day = rep(1:28, length.out = n_d),
    hour = 0L,
    flow_cfs = daily$flow_cfs,
    sim_flow_cfs = daily$sim_flow_cfs
  )

  obj_names <- grep("_obj$", ls(env), value = TRUE)
  expect_true(length(obj_names) >= 14L)
  for (nm in obj_names) {
    val <- env[[nm]](daily, inst)
    expect_true(is.numeric(val) && length(val) == 1L && is.finite(val), nm)
  }
})
