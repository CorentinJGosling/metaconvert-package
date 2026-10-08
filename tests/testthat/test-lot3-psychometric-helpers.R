## Lot 3 (2026-09-28): two new exported helpers.
##   A1  alpha_stratified(): the stratified alpha of a total score from its subscales
##       (Cronbach, Schoenemann & McKie 1965), the mean between-subscale correlation the
##       total SD implies, the refusal of an impossible total SD, no standard error, and the
##       neighbouring check that the means add up.
##   A10 reliability_caliper(): values bunched just above a cut-off, against the density's
##       own slope (a log-linear null read off two flanking windows), with a cluster
##       bootstrap and an explicit warning when a window is too thin to read.

test_that("alpha_stratified() is 1 - sum sd^2 (1 - alpha) / sd_total^2, with the implied r", {
  a <- c(0.80, 0.70, 0.75); s <- c(4, 3, 5); st <- 9.5
  r <- alpha_stratified(a, s, st)
  expect_equal(r$alpha_stratified, 1 - sum(s^2 * (1 - a)) / st^2, tolerance = 1e-14)
  pairs <- 4 * 3 + 4 * 5 + 3 * 5
  expect_equal(r$mean_between_r, (st^2 - sum(s^2)) / (2 * pairs), tolerance = 1e-14)
  expect_true(is.na(r$alpha_stratified_se))
  expect_equal(r$n_subscales, 3L)
  expect_equal(r$sum_sd, 12)
  # the rounding band brackets the value
  expect_true(r$alpha_stratified_lo <= r$alpha_stratified && r$alpha_stratified <= r$alpha_stratified_hi)
})

test_that("alpha_stratified() compares a reported total alpha within the rounding band", {
  # six subscales printed at two decimals, a total SD at one
  a <- c(0.81, 0.86, 0.83, 0.85, 0.77, 0.87)
  s <- c(3.46, 5.44, 3.61, 4.49, 3.61, 5.65)
  r <- alpha_stratified(a, s, 22.3, alpha_total = 0.96)
  expect_equal(r$alpha_stratified, 1 - sum(s^2 * (1 - a)) / 22.3^2, tolerance = 1e-14)
  expect_equal(r$alpha_gap, r$alpha_stratified - 0.96, tolerance = 1e-14)
  # the band: every input moved by half a unit in its last printed decimal
  lo <- 1 - sum((s + 0.005)^2 * (1 - (a - 0.005))) / (22.3 - 0.05)^2
  hi <- 1 - sum((s - 0.005)^2 * (1 - (a + 0.005))) / (22.3 + 0.05)^2
  expect_equal(c(r$alpha_stratified_lo, r$alpha_stratified_hi), c(lo, hi), tolerance = 1e-14)
  expect_equal(r$alpha_total_in_band, 0.96 + 0.005 >= lo && 0.96 - 0.005 <= hi)
})

test_that("an impossible total SD is refused, and the means' additivity is checked", {
  expect_warning(r <- alpha_stratified(c(0.8, 0.8), c(2, 2), 5), "larger than the sum")
  expect_true(is.na(r$alpha_stratified))
  expect_true(is.na(r$mean_between_r))
  # a total SD exactly equal to the sum (correlation 1) is possible
  expect_silent(r1 <- alpha_stratified(c(0.8, 0.8), c(2, 2), 4))
  expect_equal(r1$mean_between_r, 1, tolerance = 1e-14)
  m <- alpha_stratified(c(0.8, 0.7), c(3, 4), 6, mean = c(5.5, 6.1), mean_total = 9.9)
  expect_equal(m$mean_sum, 11.6, tolerance = 1e-14)
  expect_equal(m$mean_gap, 9.9 - 11.6, tolerance = 1e-14)
  expect_equal(m$mean_gap_rel, (9.9 - 11.6) / 11.6, tolerance = 1e-14)
  expect_error(alpha_stratified(0.8, 3, 3), "at least two")
  expect_error(alpha_stratified(c(0.8, 0.7), c(3, 4), 6, mean = 1, mean_total = 2), "one mean per subscale")
})

test_that("reliability_caliper(): counts, the log-linear null, and the excess", {
  x <- c(rep(0.67, 5), rep(0.66, 5),            # flank below [0.64, 0.68): 10
         0.68, 0.69,                            # caliper below [0.68, 0.70): 2
         rep(0.70, 5), rep(0.71, 5),            # caliper above [0.70, 0.72): 10
         rep(0.72, 10), rep(0.74, 10))          # flank above [0.72, 0.76): 20
  r <- reliability_caliper(x, cutoffs = 0.70, width = 0.02, n_boot = 0, min_count = 5)
  expect_equal(c(r$n_below, r$n_above, r$n_flank_below, r$n_flank_above), c(2, 10, 10, 20))
  p0 <- 1 / (1 + (10 / 20)^(1 / 4))
  expect_equal(r$p0, p0, tolerance = 1e-14)
  expect_equal(r$excess, 10 / 12 - p0, tolerance = 1e-14)
  expect_equal(r$p_value, stats::binom.test(10, 12, p0, alternative = "greater")$p.value,
               tolerance = 1e-14)
  expect_true(is.na(r$excess_ci_lo))            # n_boot = 0
  # values are counted where they are printed: 0.698 rounds to 0.70
  expect_equal(reliability_caliper(c(x, 0.698), cutoffs = 0.70, n_boot = 0, min_count = 5)$n_above, 11)
})

test_that("reliability_caliper() warns when there is too little to read, and bootstraps clusters", {
  set.seed(3)
  x <- round(stats::rbeta(40, 14, 4), 2)
  expect_warning(r <- reliability_caliper(x, cutoffs = 0.70, n_boot = 50), "too little information")
  expect_match(r$note, "values in the caliper windows", fixed = TRUE)
  # an empty flanking window: no density null at all
  expect_warning(e <- reliability_caliper(c(0.69, 0.70, 0.71), cutoffs = 0.70, n_boot = 0),
                 "too little information")
  expect_true(is.na(e$p0))
  set.seed(4)
  y <- round(stats::rbeta(600, 14, 4), 2)
  cl <- rep(seq_len(60), each = 10)
  rc <- reliability_caliper(y, cutoffs = 0.80, cluster = cl, n_boot = 200)
  expect_equal(rc$n_clusters, 60L)
  expect_true(rc$excess_ci_lo <= rc$excess && rc$excess <= rc$excess_ci_up)
  expect_true(rc$p_boot >= 0 && rc$p_boot <= 1)
  expect_error(reliability_caliper(y, cluster = 1:3), "one identifier per value")
})
