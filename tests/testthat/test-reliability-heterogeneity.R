## reliability_heterogeneity() and sdc_mic_probability() (audit 2026-09-27, A-14, C-5,
## D-8): the spread of a reliability pool on the coefficient scale with the share of
## populations reaching a threshold, and the share of populations whose SDC is below a
## MIC. Each probability is checked against its closed form, computed here by hand.

skip_if_not_installed("metafor")

.alpha_fit <- function(test = "knha") {
  es <- es_from_cronbach_alpha(cronbach_alpha = c(0.62, 0.71, 0.78, 0.85, 0.74, 0.69),
                               n_sample = c(150, 220, 400, 310, 180, 260), n_items = 7)
  metafor::rma(yi = es$alpha, sei = es$alpha_se, method = "REML", test = test,
               control = list(threshold = 1e-12, maxiter = 1000))
}

test_that("reliability_heterogeneity(): each share matches its closed form on the Bonett scale", {
  m <- .alpha_fit()
  h <- reliability_heterogeneity(m, threshold = 0.70)
  mu <- as.numeric(m$b); tau <- sqrt(m$tau2); q <- log(1 - 0.70)
  expect_equal(h$k, 6L)
  expect_equal(h$tau, tau)
  expect_equal(h$tau_reliability, exp(mu) * tau)                     # (1 - rho) tau
  expect_equal(h$p_above, pnorm((q - mu) / tau))                     # decreasing map: T <= q
  expect_equal(h$p_above_new, pt((q - mu) / sqrt(m$tau2 + m$se^2), df = 6 - 2))
  theta <- mu + sqrt(m$tau2 / (m$tau2 + m$vi)) * (m$yi - mu)
  expect_equal(h$p_above_calibrated, mean(theta < q))
  # the pooled value and its intervals are reliability_backtransform()'s
  bt <- reliability_backtransform(m)
  expect_equal(h$reliability, bt$reliability)
  expect_equal(c(h$reliability_pi_lo, h$reliability_pi_up), c(bt$reliability_pi_lo, bt$reliability_pi_up))
  # a lower threshold is reached by more populations
  expect_gt(reliability_heterogeneity(m, threshold = 0.60)$p_above, h$p_above)
})

test_that("reliability_heterogeneity(): the increasing scales count upwards", {
  es <- es_from_cronbach_alpha(cronbach_alpha = c(0.62, 0.71, 0.78, 0.85, 0.74, 0.69),
                               n_sample = c(150, 220, 400, 310, 180, 260), n_items = 7,
                               alpha_to_es = "hakstian_whalen")
  m <- metafor::rma(yi = es$alpha, sei = es$alpha_se, method = "REML")
  h <- reliability_heterogeneity(m, threshold = 0.70, method = "hakstian_whalen",
                                 pi_type = "default")
  mu <- as.numeric(m$b); tau <- sqrt(m$tau2); q <- 1 - 0.30^(1 / 3)
  expect_equal(h$p_above, 1 - pnorm((q - mu) / tau))
  expect_equal(h$tau_reliability, 3 * (1 - mu)^2 * tau)
  # pi_type = "default" makes the predictive share normal (no t)
  expect_equal(h$p_above_new, 1 - pnorm((q - mu) / sqrt(m$tau2 + m$se^2)))
})

test_that("reliability_heterogeneity() refuses what has no distribution of true values", {
  m <- .alpha_fit()
  expect_error(reliability_heterogeneity(m$b), "must be a metafor rma")
  d <- data.frame(yi = m$yi, vi = m$vi, x = c(1, 2, 3, 4, 5, 6))
  mr <- metafor::rma(yi, vi, mods = ~ x, data = d)
  expect_error(reliability_heterogeneity(mr), "meta-regression")
  expect_error(reliability_heterogeneity(m, threshold = 1.2), "below 1")
  expect_error(reliability_heterogeneity(m, method = "fisher"), "method")
})

test_that("sdc_mic_probability(): the share of populations with SDC below each MIC", {
  s <- es_from_sem(sem = c(1.6, 2.1, 1.4, 1.9, 2.4, 1.7), n_sample = c(120, 300, 95, 210, 150, 400))
  m <- metafor::rma(yi = s$sem, sei = s$sem_se, method = "REML", test = "knha",
                    control = list(threshold = 1e-12, maxiter = 1000))
  p <- sdc_mic_probability(m, mic = c(4, 5, 6))
  mu <- as.numeric(m$b); tau <- sqrt(m$tau2); zc <- qnorm(0.975)
  q <- log(c(4, 5, 6) / (zc * sqrt(2)))
  expect_equal(nrow(p), 3L)
  expect_equal(p$p_below, pnorm((q - mu) / tau))
  expect_equal(p$p_below_new, pt((q - mu) / sqrt(m$tau2 + m$se^2), df = 6 - 2))
  theta <- mu + sqrt(m$tau2 / (m$tau2 + m$vi)) * (m$yi - mu)
  expect_equal(p$p_below_calibrated, vapply(q, function(qq) mean(theta < qq), numeric(1)))
  expect_equal(p$sdc[1], sem_backtransform(m)$sdc)
  expect_equal(p$pooled_below, p$sdc < c(4, 5, 6))
  expect_true(all(diff(p$p_below) > 0))
  # an MDC90 with the rounded 1.64, and a raw-scale pool
  p90 <- sdc_mic_probability(m, mic = 4, z = 1.64)
  expect_equal(p90$p_below, pnorm((log(4 / (1.64 * sqrt(2))) - mu) / tau))
  r <- es_from_sem(sem = c(1.6, 2.1, 1.4, 1.9, 2.4, 1.7), n_sample = c(120, 300, 95, 210, 150, 400),
                   sem_to_es = "raw")
  mr <- metafor::rma(yi = r$sem, sei = r$sem_se, method = "REML")
  pr <- sdc_mic_probability(mr, mic = 5, sem_to_es = "raw", pi_type = "default")
  expect_equal(pr$p_below, pnorm((5 / (zc * sqrt(2)) - as.numeric(mr$b)) / sqrt(mr$tau2)))
  expect_error(sdc_mic_probability(m, mic = -1), "positive")
})
