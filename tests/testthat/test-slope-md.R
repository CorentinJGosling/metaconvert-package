# The difference between two groups in slope (the group x time coefficient of a mixed model in which
# time is a number): slope_md and its SE, interval, t or p-value, with slope_duration (2026-12-31).
# Effect at the end of the period: Feingold (2009, 2015).

.sl_q <- function(expr) suppressWarnings(suppressMessages(expr))
.sl_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# four slopes of real trials, as printed
.sl_trials <- function() {
  data.frame(study_id = c("a", "b", "c", "d1", "d2"),
             slope_md = c(1.43, 2.36, 0.10, 0.36, 0.98),
             slope_md_se = c(0.22, 0.38, NA, NA, NA),
             slope_md_ci_lo = c(NA, NA, -0.03, NA, NA), slope_md_ci_up = c(NA, NA, 0.23, NA, NA),
             slope_md_pval = c(NA, NA, NA, .02, .009),
             slope_duration = c(3, 3, 36, 3, 3),
             mean_pre_sd_exp = c(3.5, 4.2, 7.7, 10.46, 10.47),
             mean_pre_sd_nexp = c(4.8, 5.8, 5.8, 10.46, 10.47),
             n_exp = c(25, 25, 36, 60, 60), n_nexp = c(25, 25, 36, 60, 60), stringsAsFactors = FALSE)
}

test_that("the worked example of Feingold (2015) is reproduced", {
  # b = .0112, SE = .0100, four units of time, SD .30: d = .149, SE = .133, 95% CI -.112 to .411
  a <- es_from_slope_md_se(slope_md = .0112, slope_md_se = .0100, slope_duration = 4,
                           mean_pre_sd_exp = .30, mean_pre_sd_nexp = .30, n_exp = 150, n_nexp = 150)
  expect_equal(c(a$d, a$d_se), c(.0112, .0100) * 4 / .30, tolerance = 1e-12)
  expect_equal(round(c(a$d, a$d_se, a$d_ci_lo, a$d_ci_up), 3), c(.149, .133, -.112, .411))
  # the interval of d is that of the slope, times duration / SD (equations 7 and 8)
  b <- es_from_slope_md_ci(slope_md = .0112, slope_md_ci_lo = .0112 - qnorm(.975) * .01,
                           slope_md_ci_up = .0112 + qnorm(.975) * .01, slope_duration = 4,
                           mean_pre_sd_exp = .30, mean_pre_sd_nexp = .30, n_exp = 150, n_nexp = 150)
  expect_equal(c(b$d_ci_lo, b$d_ci_up), (.0112 + c(-1, 1) * qnorm(.975) * .01) * 4 / .30, tolerance = 1e-10)
  expect_equal(unlist(b[names(b) != "info_used"]), unlist(a[names(a) != "info_used"]), tolerance = 1e-8)
})

test_that("the slopes of four trials give the effect at the end of the period", {
  a <- es_from_slope_md_se(1.43, .22, 3, 3.5, 4.8, 25, 25)
  expect_equal(round(c(a$md, a$md_se, a$d, a$g), 3), c(4.290, .660, 1.021, 1.005))
  expect_equal(round(a$d_se, 3), .157)
  expect_equal(a$g_se, a$d_se * .sl_j(48), tolerance = 1e-10)
  expect_equal(c(a$md_ci_lo, a$md_ci_up), 4.29 + c(-1, 1) * qnorm(.975) * .66, tolerance = 1e-10)
  b <- es_from_slope_md_se(2.36, .38, 3, 4.2, 5.8, 25, 25)
  expect_equal(round(c(b$md, b$d, b$g, b$d_se), 3), c(7.080, 1.398, 1.376, .225))
  c3 <- es_from_slope_md_ci(.10, -.03, .23, 36, 7.7, 5.8, 36, 36)
  expect_equal(round(c(c3$md, c3$d, c3$g), 3), c(3.600, .528, .522))
  expect_equal(c3$d_se, .26 / (2 * qnorm(.975)) * 36 / sqrt((7.7^2 + 5.8^2) / 2), tolerance = 1e-10)
  # the authors print d = 0.10 and 0.28 for these two
  d <- es_from_slope_md_pval(c(.36, .98), c(.02, .009), 3, c(10.46, 10.47), c(10.46, 10.47), 60, 60)
  expect_equal(round(d$d, 3), c(.103, .281))
  expect_equal(d$d_se, abs(d$d) / qnorm(c(.02, .009) / 2, lower.tail = FALSE), tolerance = 1e-10)
  # the t printed beside the SE of the first gives the same effect, to its rounding
  e <- es_from_slope_md_t(1.43, 6.46, 3, 3.5, 4.8, 25, 25)
  expect_equal(e$d, a$d)
  expect_equal(e$d_se, a$d_se, tolerance = .01)
  expect_identical(c(a$info_used, c3$info_used, e$info_used, d$info_used[1]),
                   c("slope_md_se", "slope_md_ci", "slope_md_t", "slope_md_pval"))
})

test_that("the variance of the slope is that of Feingold (2015), whatever smd_var", {
  # v = SE^2 (duration / SD)^2: the SD is read as known, and no term in d^2 is added
  g <- expand.grid(b = c(-2, .1, 1.4), se = c(.05, .4), n = c(12, 80))
  x <- es_from_slope_md_se(g$b, g$se, 5, 4, 6, g$n, g$n + 5)
  sp <- sqrt(((g$n - 1) * 16 + (g$n + 4) * 36) / (2 * g$n + 3))
  expect_equal(x$d, g$b * 5 / sp, tolerance = 1e-10)
  expect_equal(x$d_se, g$se * 5 / sp, tolerance = 1e-10)
  expect_equal(x$g_se, x$d_se * .sl_j(2 * g$n + 3), tolerance = 1e-10)
  # the normal quantile on the md, the d and the g, recorded for the checks of the intervals
  for (k in c("md", "d", "g")) {
    expect_equal((x[[paste0(k, "_ci_up")]] - x[[k]]) / x[[paste0(k, "_se")]], rep(qnorm(.975), nrow(g)), info = k)
    expect_equal(attr(x, "ci_crit")[[k]], rep(qnorm(.975), nrow(g)), info = k)
  }
  # the odds ratio and the correlations come from the d
  expect_equal(x$logor, x$d * pi / sqrt(3), tolerance = 1e-10)
  expect_equal(x$logor_se, x$d_se * pi / sqrt(3), tolerance = 1e-10)
  expect_true(all(is.finite(x$r_se) & is.finite(x$z_se)))
  expect_false("smd_var" %in% names(formals(es_from_slope_md_se)))
})

test_that("the level of the interval, the order of its bounds and the direction", {
  a <- es_from_slope_md_se(1.43, .22, 3, 3.5, 4.8, 25, 25)
  for (lv in c(80, 90, 99)) {
    h <- qnorm(.5 + lv / 200) * .22
    b <- es_from_slope_md_ci(1.43, 1.43 + h, 1.43 - h, 3, 3.5, 4.8, 25, 25, ci_level = lv)
    expect_equal(c(b$d, b$d_se, b$d_ci_lo), c(a$d, a$d_se, a$d_ci_lo), tolerance = 1e-10, info = lv)
  }
  for (f in list(es_from_slope_md_se(1.43, .22, 3, 3.5, 4.8, 25, 25, reverse_slope_md = TRUE),
                 es_from_slope_md_se(-1.43, .22, 3, 3.5, 4.8, 25, 25))) {
    expect_equal(c(f$md, f$d, f$g, f$r, f$logor), -c(a$md, a$d, a$g, a$r, a$logor), tolerance = 1e-10)
    expect_equal(c(f$md_ci_lo, f$d_ci_up), -c(a$md_ci_up, a$d_ci_lo), tolerance = 1e-10)
  }
  # the sign is that of the slope: the t gives its standard error only
  expect_equal(es_from_slope_md_t(1.43, -6.5, 3, 3.5, 4.8, 25, 25)$d, a$d)
})

test_that("a missing cell gives no effect, never the one of the test alone", {
  f <- function(...) {
    a <- list(slope_md = 1.43, slope_md_se = .22, slope_duration = 3, mean_pre_sd_exp = 3.5,
              mean_pre_sd_nexp = 4.8, n_exp = 25, n_nexp = 25)
    z <- list(...); a[names(z)] <- z
    do.call(es_from_slope_md_se, a)
  }
  std <- c("d", "d_se", "g", "g_se", "r", "z", "logor", "logor_se")
  for (bad in list(c(slope_duration = NA), c(slope_duration = 0), c(slope_duration = -3), c(slope_md_se = NA),
                   c(slope_md_se = 0), c(slope_md = NA))) {
    x <- do.call(f, as.list(bad))
    expect_true(all(is.na(x[setdiff(names(x), "info_used")])), info = names(bad))
  }
  # the mean difference needs no SD and no group size
  for (bad in list(c(mean_pre_sd_exp = NA), c(mean_pre_sd_nexp = NA), c(mean_pre_sd_exp = -1), c(n_exp = NA))) {
    x <- do.call(f, as.list(bad))
    expect_true(all(is.na(x[std])), info = names(bad))
    expect_equal(c(x$md, x$md_se), c(4.29, .66), info = names(bad))
  }
  expect_true(is.na(es_from_slope_md_pval(1.43, 1, 3, 3.5, 4.8, 25, 25)$d))
  expect_true(is.na(es_from_slope_md_pval(1.43, 0, 3, 3.5, 4.8, 25, 25)$md))
  expect_true(is.na(es_from_slope_md_t(1.43, 0, 3, 3.5, 4.8, 25, 25)$d))
  expect_error(es_from_slope_md_se("a", .2, 3, 3, 3, 20, 20), "'slope_md' argument must be numeric")
  expect_identical(nrow(do.call(es_from_slope_md_t, rep(list(numeric(0)), 7))), 0L)
})

test_that("the slope of a simulated mixed model gives the effect of its last visit", {
  skip_if_not_installed("nlme")
  set.seed(12)
  n <- 300; id <- rep(seq_len(2 * n), each = 4); tm <- rep(0:3, 2 * n); g <- rep(rep(0:1, each = n), each = 4)
  u <- rnorm(2 * n, 0, 4)[id]; s <- rnorm(2 * n, 0, .6)[id]
  y <- 20 + u + (s + .5 + 1.2 * g) * tm + rnorm(length(id), 0, 2)
  m <- nlme::lme(y ~ g * tm, random = ~ tm | id)
  cf <- summary(m)$tTable["g:tm", ]
  sd0 <- tapply(y[tm == 0], g[tm == 0], stats::sd)
  x <- es_from_slope_md_se(cf[["Value"]], cf[["Std.Error"]], 3, sd0[["1"]], sd0[["0"]], n, n)
  mn <- tapply(y, list(g, tm), mean)
  expect_equal(x$md, (mn["1", "3"] - mn["1", "0"]) - (mn["0", "3"] - mn["0", "0"]), tolerance = .12)
  expect_equal(x$d, 3.6 / sqrt(20), tolerance = .12)
})
