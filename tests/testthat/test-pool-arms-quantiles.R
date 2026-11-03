## pool_arms() and arms summarised by quantiles (maintainer's decision, 2026-09-29).
## An arm reporting its median with quartiles and/or range, and neither a mean nor an SD,
## is converted to a mean and SD at its OWN sample size before the pooling or the split
## (the Cochrane order: convert each arm, then combine or split), with the estimators of
## the median methods (Wan et al. 2014). Before, `method = "pool"` set such arms to NA
## ("cannot be pooled") and `method = "split"` refused the shared arm's quantiles, so
## these comparisons had no effect size. The expected values below are computed by hand
## from Wan's tables: eta = 1.206 at n = 10 (Q = 2.25, read at 3), 1.260 at n = 21 (Q = 5);
## xi = 3.078 at n = 10, 2.326 at n = 5. The means are those of Luo et al. (2018), the
## default of the median methods since the audit of 2026-11-02 (`.luo_q()` below; the
## former (q1 + m + q3) / 3 is med_to_mean = "wan").

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.luo_q <- function(q1, m, q3, n) { w <- 0.7 + 0.39 / n; w * (q1 + q3) / 2 + (1 - w) * m }
.summ_q <- function(dat, measure) {
  .q(summary(convert_df(dat, measure = measure, verbose = FALSE)))
}

test_that("pool: two arms summarised by quartiles are converted at their own n, then pooled", {
  dat <- data.frame(study_id = "P", pool_side = "exp", n_exp = c(10, 21), n_nexp = 30,
                    q1_exp = c(8, 9), med_exp = c(10, 12), q3_exp = c(13, 15),
                    mean_nexp = 9, mean_sd_nexp = 4)
  w <- character(0)
  res <- withCallingHandlers(
    pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "pool"),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  m1 <- .luo_q(8, 10, 13, 10); s1 <- 5 / 1.206
  m2 <- .luo_q(9, 12, 15, 21); s2 <- 6 / 1.260
  m <- (10 * m1 + 21 * m2) / 31
  s <- sqrt((9 * s1^2 + 20 * s2^2 + 10 * 21 / 31 * (m1 - m2)^2) / 30)
  expect_equal(res$n_exp, 31)
  expect_equal(res$mean_exp, m, tolerance = 1e-12)
  expect_equal(res$mean_sd_exp, s, tolerance = 1e-12)
  expect_true(is.na(res$med_exp) && is.na(res$q1_exp) && is.na(res$q3_exp))
  expect_true(any(grepl("converted to a mean and SD at their own sample size before pooling",
                        w, fixed = TRUE)))
  expect_true(any(grepl("'exp' (med_quarts)", w, fixed = TRUE)))
  # the quantiles were used, not lost: no "cannot be pooled" warning names them
  expect_false(any(grepl("cannot be pooled.*med_exp", w)))
  sm <- .summ_q(res, "md")
  expect_equal(sm$es_crude, m - 9, tolerance = 1e-12)
  expect_equal(sm$info_used_crude, "means_sd")
})

test_that("an arm carrying a mean and an SD is left as it is, quantiles or not", {
  dat <- data.frame(study_id = "P", pool_side = "exp", n_exp = c(10, 21), n_nexp = 30,
                    mean_exp = c(10, 12), mean_sd_exp = c(4, 5),
                    q1_exp = c(8, 9), med_exp = c(10, 12), q3_exp = c(13, 15),
                    mean_nexp = 9, mean_sd_nexp = 4)
  w <- character(0)
  res <- withCallingHandlers(
    pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "pool"),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_equal(res$mean_exp, (10 * 10 + 21 * 12) / 31, tolerance = 1e-12)
  expect_false(any(grepl("converted to a mean and SD", w, fixed = TRUE)))
})

test_that("split: each side is converted with the estimator its quantiles allow, the shared arm at its original n", {
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(10, 10), n_nexp = 10,
                    q1_exp = c(8, 9), med_exp = c(10, 12), q3_exp = c(13, 15),
                    min_nexp = 2, med_nexp = 10, max_nexp = 18)
  w <- character(0)
  res <- withCallingHandlers(
    pool_arms(dat, study_id = "study_id", pool_side = "pool_side", method = "split"),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("'exp' (med_quarts), 'nexp' (med_min_max)", w, fixed = TRUE)))
  expect_equal(res$mean_sd_exp, c(5, 6) / 1.206, tolerance = 1e-12)
  expect_equal(res$mean_sd_nexp, rep(16 / 3.078, 2), tolerance = 1e-12)   # xi(10), not xi(5)
  expect_equal(res$n_nexp, c(5, 5))
  sm <- .summ_q(res, "md")
  expect_equal(sm$es_crude, c(.luo_q(8, 10, 13, 10), 12) - 10, tolerance = 1e-12)
  expect_equal(sm$info_used_crude, c("means_sd", "means_sd"))
})
