# AUDIT-2026-09-07 blocker 1 (fix plan item 1).
#
# A Hedges' g entered through user_es_* with n_sample only (or n_sample + one arm) was
# multiplied by J a second time: the 'g' case built its df from the raw
# n_exp + n_nexp - 2 BEFORE the arms were completed from n_sample, so df was NA, J fell
# back to 1, the entered g went into .es_from_d() as a d and was re-corrected by
# J(n_sample - 2) there (0.5 came back as 0.4788, the d slot as 0.5 instead of g / J).
# The r/z user cases and es_from_linreg_t() carried the older n_sample / 2 back-fill on
# top of a known arm. All of them now go through .fill_arms(), the rule .es_from_d()
# applies, so the same design entered as both arms, as n_sample + one arm, or (for g)
# as n_sample alone lands on the same numbers.
#
# Every assertion below fails on the pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, ...)))))
}
.J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

test_that("a user g with n_sample only is not re-corrected by J", {
  one <- .quiet(es_from_user_crude(user_es_original_measure_crude = "g",
                                   user_es_crude = 0.5, user_se_crude = 0.2,
                                   user_es_target_measure_crude = "g", n_sample = 20))
  expect_equal(one$g, 0.5)
  expect_equal(one$g_se, 0.2)
  expect_equal(one$d, 0.5 / .J(18), tolerance = 1e-12)
  expect_equal(one$d_se, 0.2 / .J(18), tolerance = 1e-12)

  # n_sample + one arm is the same design as both arms
  arm <- .quiet(es_from_user_crude(user_es_original_measure_crude = "g",
                                   user_es_crude = 0.5, user_se_crude = 0.2,
                                   user_es_target_measure_crude = "g",
                                   n_sample = 20, n_exp = 8))
  both <- .quiet(es_from_user_crude(user_es_original_measure_crude = "g",
                                    user_es_crude = 0.5, user_se_crude = 0.2,
                                    user_es_target_measure_crude = "g",
                                    n_exp = 8, n_nexp = 12))
  for (k in c("d", "d_se", "g", "g_se", "g_ci_lo", "g_ci_up", "d_ci_lo", "d_ci_up"))
    expect_equal(arm[[k]], both[[k]], tolerance = 1e-12, info = k)
  expect_equal(both$g, 0.5)

  # no sample size at all: the g is kept, and it gives no d, because Hedges' correction cannot
  # be removed without the sizes (maintainer's answer QJ3 = A of 2026-11-16, audit jD-12; the d
  # was the g unchanged, J = 1)
  none <- .quiet(es_from_user_crude(user_es_original_measure_crude = "g",
                                    user_es_crude = 0.5, user_se_crude = 0.2,
                                    user_es_target_measure_crude = "g"))
  expect_equal(none$g, 0.5)
  expect_true(is.na(none$d))

  # the adjusted route shares the dispatcher
  adj <- .quiet(es_from_user_adj(user_es_original_measure_adj = "g",
                                 user_es_adj = 0.5, user_se_adj = 0.2,
                                 user_es_target_measure_adj = "g", n_sample = 20))
  expect_equal(adj$g, 0.5)
  expect_equal(adj$d, 0.5 / .J(18), tolerance = 1e-12)
})

test_that("through convert_df(), g with n_sample equals g with both arms at measure g and d", {
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "g",
                  user_es_crude = 0.5, user_se_crude = 0.2,
                  n_sample = c(20, NA), n_exp = c(NA, 10), n_nexp = c(NA, 10))
  sg <- .smry(d, "g")
  expect_equal(sg$es_crude, c(0.5, 0.5))
  expect_equal(sg$se_crude, c(0.2, 0.2))
  sd <- .smry(d, "d")
  expect_equal(sd$es_crude, rep(0.5 / .J(18), 2), tolerance = 1e-12)
  expect_equal(sd$se_crude, rep(0.2 / .J(18), 2), tolerance = 1e-12)
})

test_that("user r and z with n_sample + one arm invert at the true split, like es_from_pearson_r()", {
  r <- 0.3
  r_se <- (1 - r^2) / sqrt(99)
  ref <- .quiet(es_from_pearson_r(pearson_r = r, n_exp = 20, n_nexp = 80))
  for (typ in c("r", "z")) {
    es <- if (typ == "r") r else atanh(r)
    se <- if (typ == "r") r_se else r_se / (1 - r^2)
    one <- .quiet(es_from_user_crude(user_es_original_measure_crude = typ,
                                     user_es_crude = es, user_se_crude = se,
                                     user_es_target_measure_crude = "d",
                                     n_sample = 100, n_exp = 20))
    both <- .quiet(es_from_user_crude(user_es_original_measure_crude = typ,
                                      user_es_crude = es, user_se_crude = se,
                                      user_es_target_measure_crude = "d",
                                      n_exp = 20, n_nexp = 80))
    for (k in c("d", "d_se", "g", "g_se", "d_ci_lo", "d_ci_up"))
      expect_equal(one[[k]], both[[k]], tolerance = 1e-12, info = paste(typ, k))
    # the point estimate is metafor's inversion at 20/80, as on the pearson_r route
    expect_equal(one$d, ref$d, tolerance = 1e-12, info = typ)
    # and the CI sits on n_sample - 2 df, not 20 + 50 - 2
    expect_equal((one$d_ci_up - one$d_ci_lo) / (2 * one$d_se), qt(.975, 98),
                 tolerance = 1e-10, info = typ)
    # n_sample ALONE is still the balanced inversion (unchanged)
    alone <- .quiet(es_from_user_crude(user_es_original_measure_crude = typ,
                                       user_es_crude = es, user_se_crude = se,
                                       user_es_target_measure_crude = "d",
                                       n_sample = 100))
    expect_lt(alone$d, one$d)
  }
})

test_that("es_from_linreg_* back-fill the missing arm from n_sample for Hedges' J", {
  one  <- .quiet(es_from_linreg_b_se(linreg_b = 2, linreg_b_se = 0.5, n_sample = 100,
                                     n_covariates = 1, sd_iv = 1.5, n_exp = 20))
  both <- .quiet(es_from_linreg_b_se(linreg_b = 2, linreg_b_se = 0.5, n_sample = 100,
                                     n_covariates = 1, sd_iv = 1.5, n_exp = 20, n_nexp = 80))
  for (k in c("d", "d_se", "g", "g_se", "g_ci_lo", "g_ci_up"))
    expect_equal(one[[k]], both[[k]], tolerance = 1e-12, info = k)
  expect_equal(both$g, both$d * .J(98), tolerance = 1e-12)
  t1 <- .quiet(es_from_linreg_t(linreg_t = 3, n_sample = 100, n_covariates = 1, n_exp = 20))
  t2 <- .quiet(es_from_linreg_t(linreg_t = 3, n_sample = 100, n_covariates = 1,
                                n_exp = 20, n_nexp = 80))
  expect_equal(t1$g, t2$g, tolerance = 1e-12)
})
