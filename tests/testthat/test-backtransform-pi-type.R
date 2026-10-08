## The prediction interval of the back-transform helpers (audit 2026-09-27): t with
## k - 2 df by default (pi_type = "riley"), metafor's own on request; and sem_backtransform(z = )
## for a report that rounds the SDC quantile. Last block: the published raw-scale MDC pool
## recipe (BMJ 2026;394:e100119) reproduced exactly.

test_that("reliability_backtransform() and sem_backtransform() give the t(k - 2) prediction interval by default", {
  skip_if_not_installed("metafor")
  e <- es_from_cronbach_alpha(c(0.78, 0.85, 0.91, 0.88, 0.83), n_sample = 200, n_items = 10)
  m <- metafor::rma(yi = e$alpha, sei = e$alpha_se, test = "knha")
  pr <- stats::predict(m, pi.type = "riley")
  pd <- stats::predict(m)
  expect_equal((pr$pi.ub - pr$pred) / sqrt(m$tau2 + m$se^2), qt(.975, m$k - 2), tolerance = 1e-10)
  b <- reliability_backtransform(m)
  expect_equal(c(b$reliability_pi_lo, b$reliability_pi_up), 1 - exp(c(pr$pi.ub, pr$pi.lb)), tolerance = 1e-12)
  b0 <- reliability_backtransform(m, pi_type = "default")
  expect_equal(c(b0$reliability_pi_lo, b0$reliability_pi_up), 1 - exp(c(pd$pi.ub, pd$pi.lb)), tolerance = 1e-12)
  expect_equal(b[, 1:3], b0[, 1:3])                   # estimate and CI do not depend on it
  expect_error(reliability_backtransform(m, pi_type = "z"), "pi_type")
  # predict() output keeps its own interval
  expect_equal(reliability_backtransform(pd)$reliability_pi_lo, b0$reliability_pi_lo, tolerance = 1e-12)

  s <- es_from_sem(sem = c(2.1, 3.4, 0.8, 2.6, 1.9), n_sample = c(120, 35, 400, 90, 150))
  ms <- metafor::rma(yi = s$sem, sei = s$sem_se, test = "knha")
  prs <- stats::predict(ms, pi.type = "riley")
  bs <- sem_backtransform(ms)
  expect_equal(c(bs$sem_pi_lo, bs$sem_pi_up), exp(c(prs$pi.lb, prs$pi.ub)), tolerance = 1e-12)
  expect_equal(bs$sdc_pi_up, qnorm(.975) * sqrt(2) * exp(prs$pi.ub), tolerance = 1e-12)
  pds <- stats::predict(ms)
  expect_equal(sem_backtransform(ms, pi_type = "default")$sem_pi_lo, exp(as.numeric(pds$pi.lb)),
               tolerance = 1e-12)
})

test_that("sem_backtransform(z = ) reproduces a report that rounds the SDC quantile", {
  expect_equal(sem_backtransform(log(2), level = 0.90, z = 1.64)$sdc, 1.64 * sqrt(2) * 2)
  expect_equal(sem_backtransform(log(2), z = 1.64)$level, 1 - 2 * pnorm(-1.64))
  expect_equal(sem_backtransform(log(2), level = 0.90)$sdc, qnorm(.95) * sqrt(2) * 2)  # default unchanged
  expect_error(sem_backtransform(log(2), z = -1), "'z'")
  expect_error(sem_backtransform(log(2), z = c(1.64, 1.96)), "'z'")
})

test_that("a raw-scale MDC pool with Wald intervals and a normal PI is reproduced exactly", {
  skip_if_not_installed("metafor")
  mdc <- c(5.1, 6.3, 5.8, 4.9, 6.9)
  lo <- mdc - c(.4, .6, .5, .3, .9)
  up <- mdc + c(.5, .6, .6, .3, .8)
  d <- data.frame(study_id = paste0("s", 1:5), sdc = mdc, sdc_level = 95, sdc_ci_lo = lo,
                  sdc_ci_up = up, n_sample = c(300, 150, 220, 800, 90))
  s <- suppressMessages(summary(suppressMessages(convert_df(d, measure = "sem", sem_to_es = "raw",
                                                            verbose = FALSE, split_adjusted = FALSE))))
  # both fits converged tightly, so that the comparison is not REML's own tolerance
  ctl <- list(threshold = 1e-12, maxiter = 1000)
  m <- metafor::rma(s$es, sei = s$se, method = "REML", test = "z", control = ctl)
  b <- sem_backtransform(m, sem_to_es = "raw", pi_type = "default")
  ref <- metafor::rma(mdc, sei = (up - lo) / (2 * qnorm(.975)), method = "REML", test = "z", control = ctl)
  pref <- stats::predict(ref)
  expect_equal(b$sdc, as.numeric(ref$beta), tolerance = 1e-8)
  expect_equal(c(b$sdc_ci_lo, b$sdc_ci_up), c(ref$ci.lb, ref$ci.ub), tolerance = 1e-8)
  expect_equal(c(b$sdc_pi_lo, b$sdc_pi_up), c(pref$pi.lb, pref$pi.ub), tolerance = 1e-8)
  # and the MDC90 of a report computed with the rounded 1.64
  b90 <- sem_backtransform(m, sem_to_es = "raw", pi_type = "default", z = 1.64)
  expect_equal(b90$sdc, as.numeric(ref$beta) * 1.64 / qnorm(.975), tolerance = 1e-8)
})
