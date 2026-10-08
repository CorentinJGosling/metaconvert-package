## V60: a reported reliability SE, or the SE its interval implies, far below the (n, k)
## closed form -- the mirror of V47 from below (COLIVE audit 2026-09-27: Kim 2024's printed
## ICC intervals implied n = 324-559 for n = 55 and the route preferred them, giving
## those rows about 7 times the weight their n justifies, with no flag).

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.v60_flags <- function(d, m, ...) {
  .q(summary(.q(convert_df(d, measure = m, verbose = FALSE, split_adjusted = FALSE, ...)),
             flags = TRUE))$flags
}

test_that("V60 fires on an ICC interval too narrow for its n and not on a plausible one", {
  i <- data.frame(study_id = c("Kim", "Klaufus"), icc = c(.84, .73), icc_ci_lo = c(.81, .66),
                  icc_ci_up = c(.87, .78), n_sample = c(55, 277), n_measurements = 2,
                  icc_type = "agreement")
  f <- .v60_flags(i, "icc")
  # Bonett-scale SE of the interval: |ln(.19) - ln(.13)| / 3.92 = 0.0968; closed form at
  # n = 55, k = 2: sqrt(2 (1.84)^2 / (2 x 54)) = 0.2504; ratio 0.387, i.e. n of about 362
  expect_match(f[1], paste0("[UNUSUAL] 'icc_ci_lo' / 'icc_ci_up' give a standard error 0.39 times ",
                            "the (n, k) closed form for ICC = 0.84 at n_sample = 55, the precision ",
                            "of about n = 362"), fixed = TRUE)
  expect_match(f[1], "about 7 times what n justifies", fixed = TRUE)
  expect_false(grepl("narrower than the sample size", f[2]))
  # the threshold is reliability_se_min_ratio
  expect_false(grepl("narrower than the sample size",
                     .v60_flags(i, "icc", flag_options = list(reliability_se_min_ratio = 0.3))[1]))
})

test_that("V60 reads a reported SE as the route does, and runs on alpha and omega alike", {
  a <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(.85, .85), cronbach_alpha_se = c(.005, .02),
                  n_sample = 150, n_items = 8)
  f <- .v60_flags(a, "alpha")
  expect_match(f[1], "[UNUSUAL] 'cronbach_alpha_se' gives a standard error 0.27 times", fixed = TRUE)
  expect_false(grepl("narrower than the sample size", f[2]))
  o <- data.frame(study_id = c("a", "b"), omega = c(.91, .88), omega_ci_lo = c(.90, .84),
                  omega_ci_up = c(.92, .91), n_sample = 100, n_items = 6)
  f <- .v60_flags(o, "omega")
  expect_match(f[1], "[UNUSUAL] 'omega_ci_lo' / 'omega_ci_up' give a standard error", fixed = TRUE)
  expect_false(grepl("narrower than the sample size", f[2]))
})

test_that("V60 needs n and k, skips average-measures ICCs, and is scoped to the measure analysed", {
  i <- data.frame(study_id = "Kim", icc = .84, icc_ci_lo = .81, icc_ci_up = .87, n_sample = 55,
                  n_measurements = 2)
  expect_false(grepl("narrower", .v60_flags(transform(i, n_sample = NA), "icc")))
  expect_false(grepl("narrower", .v60_flags(transform(i, n_measurements = NA), "icc")))
  expect_false(grepl("narrower", .v60_flags(transform(i, icc_type = "ICC(2,k)"), "icc")))
  expect_true(grepl("narrower", .v60_flags(i, "icc")))
  # an ICC column on a sheet analysed for alpha is not the pool
  both <- cbind(i, cronbach_alpha = .80, n_items = 10)
  expect_false(grepl("'icc_ci_lo'", .v60_flags(both, "alpha")))
})
