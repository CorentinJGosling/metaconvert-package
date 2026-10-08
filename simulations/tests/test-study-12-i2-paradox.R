## =============================================================================
## Study 12 -- the I² paradox. These tests do NOT re-run the Monte Carlo (run_12 does
## that in minutes). They assert what makes its table trustworthy and what a later edit
## could quietly break:
##
##   * the study is registered and honours the runner contract;
##   * the grid keeps its control ("none", tau = 0) for every measure and an n axis
##     wide enough for I²'s dependence on n to be visible rather than asserted;
##   * the target ranges are EXACT: the true natural-scale 2.5%/97.5% quantiles are
##     [lo, up], on the decreasing Bonett map as well;
##   * the alpha DGM has the population alpha it claims;
##   * the log-OR arm pools the package's number: metafor's OR equals es_from_2x2()
##     on tables drawn by this DGM, zero cells included -- the one place the study
##     does not call a metaConvert route, so the one place it must be proved equal;
##   * the SMD arm is the package route, and .i2_meta() is metafor's I² with a
##     natural-scale, correctly ordered prediction interval.
## =============================================================================

.needs_pkg <- function() if (!METACONVERT_AVAILABLE) skip("metaConvert not loadable")


test_that("study 12 is registered and honours the runner contract", {
  expect_true(exists("run_12", envir = .GlobalEnv))
  expect_true(all(c("nrep", "cores") %in% names(formals(get("run_12", envir = .GlobalEnv)))))
  expect_true("run_12" %in% ls(envir = .GlobalEnv, pattern = "^run_[0-9]{2}$"))
})


test_that("the 12a grid keeps a tau = 0 control per measure and a wide n axis", {
  g <- build_grid_12a()
  for (m in c("alpha", "smd", "logor")) {
    expect_true(any(g$measure == m & g$spread == "none"), info = m)
    expect_true(all(g$lo[g$spread == "none"] == g$up[g$spread == "none"]))
  }
  # I² is a function of n at fixed tau: the axis must span two orders of magnitude
  expect_gte(max(g$n) / min(g$n), 100)
  expect_gte(length(unique(g$n)), 4L)
})


test_that("(mu, tau) put the TRUE natural-scale 95% range exactly on [lo, up]", {
  sp <- .i2_spreads()
  for (i in seq_len(nrow(sp))) {
    mt <- .i2_mu_tau(sp$measure[i], sp$lo[i], sp$up[i])
    q <- .i2_scale(sp$measure[i])$inv(mt[["mu"]] + c(-1, 1) * stats::qnorm(0.975) * mt[["tau"]])
    expect_equal(sort(q), c(sp$lo[i], sp$up[i]), tolerance = 1e-12,
                 info = paste(sp$measure[i], sp$spread[i]))
  }
})


test_that("the alpha DGM has the population alpha it claims", {
  set.seed(12)
  th <- log(1 - c(0.72, 0.85, 0.93))
  a <- replicate(400, .alpha_cs_draw(1 - exp(th), n = 4000, k = 10))
  # large n: the sample alpha converges on 1 - exp(theta) (compound symmetry is exact)
  expect_equal(rowMeans(a), c(0.72, 0.85, 0.93), tolerance = 2e-3)
})


test_that("the log-OR arm pools exactly what es_from_2x2() returns, zero cells included", {
  .needs_pkg()
  skip_if_not_installed("metafor")
  skip_if_not_installed("mvtnorm")   # es_from_2x2() runs its tetrachoric solve regardless
  set.seed(1212)
  d <- .i2_draw_logor(stats::rnorm(15, log(1.5), 0.35), n = 50)
  # force the two zero-cell shapes the +0.5 correction exists for
  d$n_cases_exp[1] <- 0L; d$n_cases_nexp[2] <- d$n_arm[2]
  mine <- .i2_logor(d$n_cases_exp, d$n_cases_nexp, d$n_arm)
  pkg <- suppressMessages(suppressWarnings(es_from_2x2(
    n_cases_exp = d$n_cases_exp, n_cases_nexp = d$n_cases_nexp,
    n_controls_exp = d$n_arm - d$n_cases_exp, n_controls_nexp = d$n_arm - d$n_cases_nexp)))
  expect_equal(mine$yi, pkg$logor, tolerance = 1e-12)
  expect_equal(mine$vi, pkg$logor_se^2, tolerance = 1e-12)
})


test_that("the SMD arm is the package route, and .i2_meta() is metafor's I²", {
  .needs_pkg()
  skip_if_not_installed("metafor")
  set.seed(7)
  th <- stats::rnorm(20, 0.5, 0.15)
  es <- .i2_effects("smd", th, n = 200)
  expect_true(all(is.finite(es$yi)) && all(es$vi > 0))
  # the route: .i2_effects() must be es_from_means_sd()'s Hedges' g, not a local copy
  expect_match(paste(deparse(body(.i2_effects)), collapse = "\n"), "es_from_means_sd", fixed = TRUE)
  f <- metafor::rma(yi = es$yi, vi = es$vi, method = "REML", test = "knha")
  s <- .i2_meta(es$yi, es$vi, identity)
  expect_equal(s[["I2"]], f$I2, tolerance = 1e-10)
  expect_equal(s[["tau"]], sqrt(f$tau2), tolerance = 1e-10)
  expect_lt(s[["pi_lo"]], s[["pi_up"]])
  # on the decreasing Bonett map the bounds come back ordered and on the alpha scale
  ea <- .i2_effects("alpha", log(1 - stats::runif(20, .8, .9)), n = 300)
  sa <- .i2_meta(ea$yi, ea$vi, .i2_scale("alpha")$inv)
  expect_lt(sa[["pi_lo"]], sa[["pi_up"]])
  expect_true(sa[["pi_lo"]] > 0.5 && sa[["pi_up"]] < 1)
})


test_that("12b draws through study 11's generator, so the two studies share one DGM", {
  expect_match(paste(deparse(body(.i2_mis_one)), collapse = "\n"), ".rel_draw", fixed = TRUE)
  expect_match(paste(deparse(body(.i2_mis_setup)), collapse = "\n"), ".response_formats",
               fixed = TRUE)
  expect_true("cont_normal" %in% build_grid_12b()$response)   # the calibrated control
})


test_that("12a and 12b write run_meta_study()'s long format, with Monte Carlo SEs", {
  .needs_pkg()
  skip_if_not_installed("metafor")
  g <- build_grid_12a()
  a <- run_meta_study("12a_i2_paradox", g[g$measure == "smd" & g$spread == "wide" & g$n == 100, ],
                      .i2_one, nrep = 6, cores = 1, setup = .i2_setup, shared = list(K = 20L),
                      metrics = .I2_METRICS, quantiles = list(I2 = c(0.10, 0.90)),
                      save = FALSE, verbose = FALSE)
  expect_setequal(a$metric, c("I2", "I2_p10", "I2_p90", "Q_reject", "tau_hat", "pi_width",
                              "I2_expected", "v_typical"))
  expect_true(all(is.finite(a$mcse[!grepl("_p[0-9]+$", a$metric)])))
  expect_true(all(c("K", "tau_true", "range_width_true") %in% names(a)))

  b <- run_meta_study("12b_i2_misspecified", build_grid_12b()[1, , drop = FALSE], .i2_mis_one,
                      nrep = 3, cores = 1, setup = .i2_mis_setup, shared = list(K = 20L, k = 8L),
                      metrics = .I2_METRICS, quantiles = list(I2 = 0.90), extra = .i2_mis_extra,
                      save = FALSE, verbose = FALSE)
  expect_true(all(c("I2", "I2_p90", "Q_reject", "c_measured", "I2_predicted") %in% b$metric))
  # the "." accumulators feed c_measured and never become metrics of their own
  expect_false(any(startsWith(b$metric, ".")))
  cm <- b$value[b$metric == "c_measured"]
  expect_equal(b$value[b$metric == "I2_predicted"], 100 * max(0, 1 - 1 / cm))
})
