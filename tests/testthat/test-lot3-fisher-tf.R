## Lot 3 (2026-09-28), item A4: icc_to_es = "fisher_tf", Fisher's normalising
## transformation of an ICC with k measurements (Bhat & Beretvas 2026, eq. 2.9-2.10, read
## on the PDF, md5 eb8238258b14b5ff7ba740d7da5b797b, page 10):
##     Z_F = ln((1 + (k - 1) rho) / (1 - rho)) / 2,   v = (1/(j - 1) + 1/(N - j)) / 2,
## transposed to test-retest with j = n subjects and N = nk measurements. At k = 2 this is
## atanh(rho) with v = (1/(n - 1) + 1/n) / 2. The inverse is rho = (e^2z - 1)/(e^2z + k - 1).
## Expected values below are computed here by hand, not by the route.

.q <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("the Fisher scale: estimate, closed-form SE, and k = 2 is atanh", {
  e <- es_from_icc(icc = c(0.8, 0.8, 0.6), n_sample = c(100, 100, 55),
                   n_measurements = c(2, 3, 2), icc_type = "consistency", icc_to_es = "fisher_tf")
  expect_equal(e$icc, c(atanh(0.8), 0.5 * log((1 + 2 * 0.8) / 0.2), atanh(0.6)), tolerance = 1e-14)
  # Re-pinned on 2026-11-02 (audit D-08, the maintainer's Q5): a consistency ICC takes the
  # exact variance of ln(F)/2, (trigamma((n - 1)/2) + trigamma((n - 1)(k - 1)/2))/4; an
  # agreement ICC keeps eq. 2.10 (the values this block pinned before, for consistency)
  vx <- function(n, k) (trigamma((n - 1) / 2) + trigamma((n - 1) * (k - 1) / 2)) / 4
  expect_equal(e$icc_se, sqrt(c(vx(100, 2), vx(100, 3), vx(55, 2))), tolerance = 1e-14)
  ea <- es_from_icc(icc = c(0.8, 0.8, 0.6), n_sample = c(100, 100, 55),
                    n_measurements = c(2, 3, 2), icc_type = "agreement", icc_to_es = "fisher_tf")
  expect_equal(ea$icc_se, c(sqrt(0.5 * (1 / 99 + 1 / 100)), sqrt(0.5 * (1 / 99 + 1 / 200)),
                            sqrt(0.5 * (1 / 54 + 1 / 55))), tolerance = 1e-14)
  expect_equal(e$icc_se_source, rep("closed_form", 3))
  # the variance does not depend on the ICC
  e2 <- es_from_icc(icc = c(0.3, 0.9), n_sample = 100, n_measurements = 2,
                    icc_type = "consistency", icc_to_es = "fisher_tf")
  expect_equal(e2$icc_se[1], e2$icc_se[2], tolerance = 1e-15)
})

test_that("a reported SE is delta-mapped and a reported CI handed back at its bounds, unswapped", {
  k <- 3; r <- 0.8
  e <- es_from_icc(icc = r, icc_se = 0.03, n_measurements = k, icc_to_es = "fisher_tf",
                   icc_type = "consistency")
  expect_equal(e$icc_se, 0.03 * k / (2 * (1 + (k - 1) * r) * (1 - r)), tolerance = 1e-14)
  z <- function(x) 0.5 * log((1 + (k - 1) * x) / (1 - x))
  c <- es_from_icc(icc = r, icc_ci_lo = 0.7, icc_ci_up = 0.86, n_measurements = k,
                   icc_to_es = "fisher_tf", icc_type = "consistency")
  expect_equal(c(c$icc_ci_lo, c$icc_ci_up), c(z(0.7), z(0.86)), tolerance = 1e-14)
  expect_equal(c$icc_se, (z(0.86) - z(0.7)) / (2 * qnorm(0.975)), tolerance = 1e-14)
})

test_that("without k there is no estimate on the Fisher scale, and V46 says so", {
  e <- es_from_icc(icc = 0.8, icc_se = 0.03, icc_to_es = "fisher_tf")
  expect_true(is.na(e$icc))
  # the Bonett scale keeps it (k gates only its closed-form SE)
  expect_false(is.na(es_from_icc(icc = 0.8, icc_se = 0.03)$icc))
  d <- data.frame(study_id = c("a", "b"), icc = c(0.8, 0.85), icc_se = 0.03, n_sample = 100,
                  n_measurements = c(NA, 2), icc_type = "consistency")
  s <- as.data.frame(.q(summary(.q(convert_df(d, measure = "icc", icc_to_es = "fisher_tf",
                                              verbose = FALSE, split_adjusted = FALSE)),
                                flags = TRUE)))
  expect_true(is.na(s$es[1])); expect_false(is.na(s$es[2]))
  expect_match(s$flags[1], "'icc' has no effect size under icc_to_es = fisher_tf", fixed = TRUE)
  expect_false(grepl("no effect size under", s$flags[2], fixed = TRUE))
})

test_that("an ICC at or below -1/(k - 1) has no Fisher transform", {
  e <- es_from_icc(icc = c(-0.5, -0.4), n_sample = 50, n_measurements = 3,
                   icc_type = "consistency", icc_to_es = "fisher_tf")
  expect_true(is.na(e$icc[1]))
  expect_equal(e$icc[2], 0.5 * log((1 + 2 * -0.4) / 1.4), tolerance = 1e-14)
})

test_that("reliability_backtransform() and reliability_heterogeneity() work on the Fisher scale", {
  expect_error(reliability_backtransform(0.5, method = "fisher_tf"), "n_measurements")
  z <- atanh(c(0.7, 0.8)); lo <- z - 0.1; up <- z + 0.1
  bt <- reliability_backtransform(z, lo, up, method = "fisher_tf", n_measurements = 2)
  expect_equal(bt$reliability, c(0.7, 0.8), tolerance = 1e-14)
  expect_equal(bt$reliability_ci_lo, tanh(lo), tolerance = 1e-14)   # increasing: no swap
  # k = 3: the inverse (e^2z - 1)/(e^2z + k - 1)
  k3 <- reliability_backtransform(0.5 * log((1 + 2 * 0.75) / 0.25), method = "fisher_tf",
                                  n_measurements = 3)
  expect_equal(k3$reliability, 0.75, tolerance = 1e-14)
  skip_if_not_installed("metafor")
  e <- es_from_icc(icc = c(0.72, 0.80, 0.85, 0.78, 0.83), n_sample = c(55, 120, 214, 90, 300),
                   n_measurements = 2, icc_type = "consistency", icc_to_es = "fisher_tf")
  m <- metafor::rma(yi = e$icc, sei = e$icc_se, method = "REML", test = "knha")
  h <- reliability_heterogeneity(m, threshold = 0.70, method = "fisher_tf", n_measurements = 2)
  expect_equal(h$reliability, tanh(as.numeric(m$beta)), tolerance = 1e-12)
  # p_above on the Fisher scale is P(z >= atanh(.70)), increasing map
  expect_equal(h$p_above, if (m$tau2 > 0) 1 - pnorm((atanh(0.7) - as.numeric(m$beta)) / sqrt(m$tau2))
               else as.numeric(as.numeric(m$beta) > atanh(0.7)), tolerance = 1e-12)
  # tau on the coefficient scale: delta map 1 - rho^2 at k = 2
  expect_equal(h$tau_reliability, (1 - tanh(as.numeric(m$beta))^2) * sqrt(m$tau2), tolerance = 1e-12)
  expect_error(reliability_heterogeneity(m, method = "fisher_tf"), "n_measurements")
})

test_that("Tier-2 on the Fisher scale: a negative z is a negative ICC, near-perfect reads k", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), icc = c(-0.2, 0.995, 0.8, 0.85),
                  n_sample = 100, n_measurements = c(2, 3, 2, 2), icc_type = "consistency")
  s <- as.data.frame(.q(summary(.q(convert_df(d, measure = "icc", icc_to_es = "fisher_tf",
                                              verbose = FALSE, split_adjusted = FALSE)),
                                flags = TRUE)))
  expect_match(s$flags[1], "Fisher z of the ICC", fixed = TRUE)
  expect_match(s$flags[2], "Near-perfect ICC: 0.995", fixed = TRUE)
  expect_false(grepl("Near-perfect|Fisher z of the ICC", s$flags[3]))
  expect_match(s$es_summary[3], "Fisher z", fixed = TRUE)
  # the fail-open branch simulations/studies/10_reliability.R warned about: on the Fisher
  # scale an ordinary ICC above tanh(1) = 0.762 has z > 1, and must not be read as an
  # impossible raw ICC
  expect_gt(s$es[3], 1)
  expect_false(any(grepl("[INVALID]", s$flags[3:4], fixed = TRUE)))
})

test_that("fisher_tf is an ICC scale only: alpha and omega refuse it (a pinned asymmetry)", {
  expect_error(es_from_cronbach_alpha(0.8, n_sample = 100, n_items = 10, alpha_to_es = "fisher_tf"),
               "alpha_to_es")
  expect_error(es_from_omega(0.8, omega_se = 0.02, omega_to_es = "fisher_tf"), "omega_to_es")
})

test_that("es_formulas() offers the Fisher scale for an ICC", {
  expect_true("fisher_tf" %in% metaConvert:::.formula_parameters()$icc_to_es)
})
