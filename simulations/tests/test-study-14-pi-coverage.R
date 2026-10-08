## =============================================================================
## Study 14 -- the prediction interval of a new population's reliability, and the three
## P(alpha >= 0.70). These tests do NOT re-run the Monte Carlo (run_14 does). They
## assert:
##
##   * the study is registered and honours the runner contract;
##   * the grid spans K = 5 to 40, both super-population shapes, c = 1 and 2 and both
##     size dispersions -- the factors the report of 2026-09-24 asked for;
##   * each super-population has the mean, SD and CDF it claims (the conditional
##     coverage is computed from that CDF, so an error there is an error everywhere);
##   * the within-study variance is the route's, and the PI and the shares come from
##     reliability_backtransform() and reliability_heterogeneity();
##   * the target is a NEW population's alpha, never the mean (11c's
##     pi_contains_population_mean).
## =============================================================================

.needs_pkg <- function() if (!METACONVERT_AVAILABLE) skip("metaConvert not loadable")


test_that("study 14 is registered and honours the runner contract", {
  expect_true(exists("run_14", envir = .GlobalEnv))
  expect_true(all(c("nrep", "cores") %in% names(formals(get("run_14", envir = .GlobalEnv)))))
  expect_true("run_14" %in% ls(envir = .GlobalEnv, pattern = "^run_[0-9]{2}$"))
})


test_that("the grid carries every factor the plan asks for", {
  g <- build_grid_14()
  expect_true(all(c(5, 40) %in% g$K))
  expect_setequal(unique(g$superpop), c("normal_bonett", "beta"))
  expect_setequal(unique(g$c_var), c(1, 2))
  expect_setequal(unique(g$n_disp), c("narrow", "wide"))
  expect_equal(nrow(g), nrow(unique(g)))
})


test_that("each super-population has the mean, SD and CDF it claims", {
  set.seed(14)
  for (shape in c("normal_bonett", "beta")) for (s in c(0.03, 0.06)) {
    sp <- .pi_superpop(shape, s)
    x <- sp$draw(2e5)
    # the Beta matches mean and SD exactly; the normal on the Bonett scale matches them to
    # first order (its MEDIAN is exactly 0.75; its mean is 0.743 at the wider spread)
    expect_equal(mean(x), 0.75, tolerance = if (shape == "beta") 2e-3 else 0.015, info = shape)
    expect_equal(sd(x), s, tolerance = 0.1, info = shape)
    expect_equal(stats::median(x), if (shape == "beta") sp$q(0.5) else 0.75, tolerance = 2e-3)
    # the CDF and the quantile function are inverses, and the CDF matches the draws
    expect_equal(sp$cdf(sp$q(c(0.025, 0.5, 0.975))), c(0.025, 0.5, 0.975), tolerance = 1e-10)
    p <- sp$cdf(0.70)
    expect_lt(abs(mean(x <= 0.70) - p), 4 * sqrt(p * (1 - p) / length(x)))
  }
})


test_that("the PI and the shares come from the package, the target is a new population", {
  .needs_pkg()
  b <- gsub("[[:space:]]+", " ", paste(deparse(body(.pi_one)), collapse = " "))
  expect_match(b, "es_from_cronbach_alpha", fixed = TRUE)
  expect_match(b, "reliability_backtransform", fixed = TRUE)
  expect_match(b, "reliability_heterogeneity", fixed = TRUE)
  # conditional coverage over the super-population: F(pi_up) - F(pi_lo), no mean involved
  expect_match(b, "sp$cdf(bt$reliability_pi_up) - sp$cdf(bt$reliability_pi_lo)", fixed = TRUE)
  skip_if_not_installed("metafor")
  g <- build_grid_14()
  x <- run_meta_study("14_pi_coverage", g[1, , drop = FALSE], .pi_one, nrep = 6, cores = 1,
                      setup = .pi_setup,
                      contrasts = list(c("REML_z", "REML_HK_t"), c("PM_z", "REML_HK_t"),
                                       c("PM_HK_t", "REML_HK_t")),
                      metrics = .PI_METRICS,
                      rmse = c("p_above_bias", "p_above_new_bias", "p_above_cal_bias"),
                      save = FALSE, verbose = FALSE)
  own <- x[is.na(x$vs), ]
  for (m in c("REML_z", "REML_HK_t", "PM_z", "PM_HK_t"))
    expect_true(all(c("pi_cov", "pi_below_90", "pi_width_rel") %in% own$metric[own$method == m]))
  # every method's coverage, paired against REML_HK_t on the same meta-analyses
  ct <- x[!is.na(x$vs) & x$metric == "pi_cov", ]
  expect_setequal(ct$method, c("REML_z", "PM_z", "PM_HK_t"))
  expect_true(all(ct$vs == "REML_HK_t" & is.finite(ct$mcse)))
  # the shares exist on the REML_HK_t fit only, with bias and RMSE
  for (p in c("p_above", "p_above_new", "p_above_cal"))
    expect_true(all(paste0(p, c("", "_bias", "_rmse")) %in% own$metric[own$method == "REML_HK_t"]))
  expect_false(any(grepl("^p_above", own$metric[own$method != "REML_HK_t"])))
  expect_true(unique(x$share_true) > 0.5 && unique(x$share_true) < 1)
})
