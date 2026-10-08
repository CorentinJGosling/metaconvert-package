# A reported SEM (or SDC) interval goes through the same log map as the point: its bounds
# come back at ln(bound) + 1/(2 df). Until 2026-09-28 they came back at ln(bound) alone,
# so the bias-corrected point could sit outside an interval whose upper side was narrower
# than the correction, and summary(flags = TRUE) called a valid row "[INVALID] ES outside
# its CI bounds" (audit 2026-09-27-cosmin-rcads-coverage, out/32, A5). The first four
# blocks fail on the tree before that change; the last pins what must not move.

.sem_bias_summary <- function(d, ...) {
  suppressWarnings(summary(convert_df(d, measure = "sem", verbose = FALSE, ...),
                           verbose = FALSE))
}

test_that("the audit's case: the corrected SEM stays inside its reported interval", {
  r <- es_from_sem(sem = 2, sem_ci_lo = 1.5, sem_ci_up = 2.05, n_sample = 10)
  b <- 1 / (2 * 9)
  expect_equal(r$sem, log(2) + b)
  expect_equal(c(r$sem_ci_lo, r$sem_ci_up), log(c(1.5, 2.05)) + b)
  expect_true(r$sem_ci_lo <= r$sem && r$sem <= r$sem_ci_up)
  # the width, hence the SE and the weight, is the reported one
  expect_equal(r$sem_se, (log(2.05) - log(1.5)) / (2 * qnorm(.975)))
  expect_equal(r$sem_se_source, "reported_ci")
  # on the natural scale the triplet is the reported one times exp(1/(2 df))
  expect_equal(exp(c(r$sem, r$sem_ci_lo, r$sem_ci_up)), c(2, 1.5, 2.05) * exp(b))
})

test_that("summary(flags = TRUE) no longer calls such a row [INVALID]", {
  d <- data.frame(study_id = c("a", "b"), sem = c(2, 3), sem_ci_lo = c(1.5, 2.4),
                  sem_ci_up = c(2.05, 3.9), n_sample = c(10, 40))
  s <- .sem_bias_summary(d, split_adjusted = FALSE)
  f <- apply(s[, grep("^flags", names(s)), drop = FALSE], 1, paste, collapse = "; ")
  expect_false(any(grepl("ES outside its CI bounds", f, fixed = TRUE)))
  expect_true(all(s$es >= s$es_ci_lo & s$es <= s$es_ci_up))
  expect_equal(s$es_ci_up[1], log(2.05) + 1 / 18)
})

test_that("the SDC route's interval moves with its point", {
  z95 <- qnorm(.975)
  r <- es_from_sdc(sdc = 5.6, sdc_level = 95, sdc_ci_lo = 4.2, sdc_ci_up = 5.7, n_sample = 8)
  b <- 1 / (2 * 7)
  expect_equal(r$sem, log(5.6 / (z95 * sqrt(2))) + b)
  expect_equal(c(r$sem_ci_lo, r$sem_ci_up), log(c(4.2, 5.7) / (z95 * sqrt(2))) + b)
  expect_true(r$sem_ci_lo <= r$sem && r$sem <= r$sem_ci_up)
})

test_that("a reported SE beside a reported interval: the SE weights, the interval moves", {
  r <- es_from_sem(sem = 2, sem_se = 0.12, sem_ci_lo = 1.6, sem_ci_up = 2.05, n_sample = 12)
  b <- 1 / (2 * 11)
  expect_equal(r$sem_se_source, "reported_se")
  expect_equal(r$sem_se, 0.12 / 2)
  expect_equal(c(r$sem_ci_lo, r$sem_ci_up), log(c(1.6, 2.05)) + b)
  expect_true(r$sem_ci_lo <= r$sem && r$sem <= r$sem_ci_up)
})

test_that("nothing moves where there is no bias term: the raw scale, or no df", {
  raw <- es_from_sem(sem = 2, sem_ci_lo = 1.5, sem_ci_up = 2.05, n_sample = 10,
                     sem_to_es = "raw")
  expect_equal(c(raw$sem, raw$sem_ci_lo, raw$sem_ci_up), c(2, 1.5, 2.05))
  nodf <- es_from_sem(sem = 2, sem_ci_lo = 1.5, sem_ci_up = 2.05)
  expect_equal(c(nodf$sem, nodf$sem_ci_lo, nodf$sem_ci_up), log(c(2, 1.5, 2.05)))
  expect_equal(nodf$sem_se_source, "reported_ci")
  # a df-based row is rebuilt around its corrected point, as before
  dfr <- es_from_sem(sem = 2, n_sample = 10)
  expect_equal(c(dfr$sem_ci_lo, dfr$sem_ci_up),
               log(2) + 1 / 18 + c(-1, 1) * qnorm(.975) * sqrt(1 / 18))
})
