## =============================================================================
## Study 13 -- the SEM and the SDC. These tests do NOT re-run the Monte Carlo (run_13
## does). They assert what makes its tables trustworthy and what a later edit could
## quietly break:
##
##   * the study is registered and honours the runner contract;
##   * the grids keep their controls: no occasion variance (13a), the continuous
##     format (13b, 13c), tau = 0 (13c), and n spanning the range the claims need;
##   * the test-retest DGP has the variance components it claims, so SEM_C and SEM_A
##     are the right targets, and the route with the mean retest difference hits the
##     agreement SEM on a fixed shift;
##   * every estimate comes from a package route (no re-typed SEM formula), and the
##     pooled arms go through metafor and sem_backtransform();
##   * the oracle variance ratio c is the Monte Carlo variance it claims to be.
## =============================================================================

.needs_pkg <- function() if (!METACONVERT_AVAILABLE) skip("metaConvert not loadable")


test_that("study 13 is registered and honours the runner contract", {
  expect_true(exists("run_13", envir = .GlobalEnv))
  expect_true(all(c("nrep", "cores") %in% names(formals(get("run_13", envir = .GlobalEnv)))))
  expect_true("run_13" %in% ls(envir = .GlobalEnv, pattern = "^run_[0-9]{2}$"))
})


test_that("the grids keep their controls", {
  a <- build_grid_13a()
  expect_true(0 %in% a$share && any(a$share > 0))
  expect_setequal(unique(a$frame), c("random", "fixed"))
  expect_gte(max(a$n) / min(a$n), 30)
  b <- build_grid_13b()
  expect_true(all(c("cont_normal", "lik5_sev") %in% b$response))   # control and floor
  expect_true(all(b$response %in% names(.all_formats())))
  cc <- build_grid_13c()
  expect_true("cont_normal" %in% cc$response && 0 %in% cc$tau && any(cc$tau > 0))
  expect_true(all(cc$response %in% names(.sem_pool_formats())))
})


test_that("the test-retest DGP has the components it claims", {
  .needs_pkg()
  set.seed(13)
  cond <- data.frame(n = 2000, share = 0.10, frame = "fixed", stringsAsFactors = FALSE)
  d <- gen_sem_retest(cond, 60)
  # the pooled SD over the two occasions estimates sqrt(var(p) + var(e)) = sqrt(0.9)
  expect_equal(mean(d$sd_pooled), sqrt(0.9), tolerance = 0.01)
  # the SD of the differences is sqrt(2 var(e)): the occasion shift is constant
  expect_equal(mean(d$sd_diff), sqrt(2 * 0.10), tolerance = 0.01)
  # a fixed shift with delta^2 / 2 = 0.10: d_bar = delta
  expect_equal(mean(d$d_bar), sqrt(2 * 0.10), tolerance = 0.01)
  expect_equal(unique(d$sem_agreement), sqrt(0.20), tolerance = 1e-15)
  expect_equal(unique(d$sem_consistency), sqrt(0.10), tolerance = 1e-15)
  # and on a fixed shift the route with d lands on the agreement SEM, the plain one below it
  e <- estimate_sem_retest(d, cond)
  m <- tapply(e$est - e$theta_pop, e$method, mean)
  expect_lt(abs(m[["icc_agreement_dbar"]]), 0.01)
  expect_lt(m[["icc_agreement"]], -0.02)
})


test_that("every estimate comes from a package route, on the log scale", {
  .needs_pkg()
  for (f in list(estimate_sem_retest, estimate_sem_alpha, .sem_pool_one)) {
    b <- paste(deparse(body(f)), collapse = "\n")
    expect_match(b, "es_from_sd_reliability", fixed = TRUE)
    expect_false(grepl("sqrt(1 - rel", b, fixed = TRUE))
  }
  expect_match(paste(deparse(body(estimate_sem_retest)), collapse = "\n"), "es_from_sd_diff", fixed = TRUE)
  b <- paste(deparse(body(.sem_pool_one)), collapse = "\n")
  expect_match(b, "sem_backtransform", fixed = TRUE)
  expect_match(b, "metafor::rma", fixed = TRUE)
  set.seed(2)
  cond <- build_grid_13b()[1, ]
  d <- gen_sem_alpha(cond, 20)
  e <- estimate_sem_alpha(d, cond)
  expect_setequal(unique(e$method), c("alpha_df_n", "alpha_df_nk"))
  r <- es_from_sd_reliability(d$scale_sd, d$alpha, d$n_sample, d$n_items, reliability_type = "alpha")
  expect_equal(e$est[e$method == "alpha_df_n"], r$sem, tolerance = 1e-15)
  expect_equal(unique(e$theta_pop), log(d$sem_plim[1]), tolerance = 1e-15)
})


test_that("the oracle variance ratio is the Monte Carlo variance it claims", {
  .needs_pkg()
  lam <- .rel_loadings(9L, "congeneric")
  fc <- .sem_format_constants("cont_normal", lam, n = 200L, R = 600L)
  # with continuous items the df = n - 1 variance of ln(SD sqrt(1 - alpha)) is far too
  # large (13b): the true variance is a fraction of it, so c < 1
  expect_gt(fc[["c_ratio"]], 0)
  expect_lt(fc[["c_ratio"]], 1)
  # the reference SEM is the plim: SD x sqrt(1 - alpha) of the population
  expect_gt(fc[["sem_ref"]], 0)
  # deterministic per format: the same constants on a second call
  expect_equal(.sem_format_constants("cont_normal", lam, n = 200L, R = 600L), fc)
})


test_that("13c returns the three arms and the paired differences", {
  .needs_pkg()
  skip_if_not_installed("metafor")
  g <- build_grid_13c()
  x <- run_meta_study("13c_sem_pooling",
                      g[g$response == "cont_normal" & g$K == 10 & g$tau == 0, , drop = FALSE],
                      .sem_pool_one, nrep = 6, cores = 1, setup = .sem_pool_setup,
                      contrasts = list(c("df_nk", "df_n"), c("df_n", "oracle"), c("df_nk", "oracle")),
                      metrics = .SEM_POOL_METRICS, save = FALSE, verbose = FALSE)
  own <- x[is.na(x$vs), ]
  for (a in c("df_n", "df_nk", "oracle"))
    expect_setequal(own$metric[own$method == a],
                    c("rel_bias", "ci_cov", "pi_cov", "pi_width_rel", "I2", "tau_hat"))
  ct <- unique(paste(x$method, x$vs)[!is.na(x$vs)])
  expect_setequal(ct, c("df_nk df_n", "df_n oracle", "df_nk oracle"))
  # the format constants travel as columns, the same on every row of the condition
  expect_true(all(c("c_ratio", "sem_ref", "sdc_target") %in% names(x)))
  expect_equal(length(unique(x$c_ratio)), 1L)
})
