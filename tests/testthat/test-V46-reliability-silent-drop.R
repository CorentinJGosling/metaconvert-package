## V46 for alpha and the ICC (audit 2026-09-27, A-11). A reliability row that leaves the
## pool because it has no standard error now says so on all three coefficients: omega
## already did, while an alpha or an ICC whose closed form lacked a MISSING 'n_sample'
## or count, and every bare alpha under alpha_se_source = "reported", left in silence.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.rel <- function(d, m, ...) {
  .q(summary(.q(convert_df(d, measure = m, verbose = FALSE, split_adjusted = FALSE, ...)),
             flags = TRUE))
}

test_that("an alpha missing n_sample or n_items is named, and keeps its estimate", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), cronbach_alpha = c(0.80, 0.82, 0.85, 0.84),
                  n_sample = c(NA, 100, NA, 100), n_items = c(10, NA, NA, 10))
  s <- .rel(d, "alpha")
  expect_match(s$flags[1], "[INFO] 'cronbach_alpha' reported without a standard error or confidence interval, and the closed-form alpha variance cannot be computed for this row because 'n_sample' is missing",
               fixed = TRUE)
  expect_match(s$flags[2], "because 'n_items' is missing", fixed = TRUE)
  expect_match(s$flags[3], "because 'n_sample' and 'n_items' are missing", fixed = TRUE)
  expect_false(grepl("reported without a standard error", s$flags[4]))
  expect_true(all(is.na(s$es[1:3])))
  expect_false(is.na(s$es[4]))
})

test_that("a row with its own SE or CI, or with an impossible count, is not flagged by V46", {
  d <- data.frame(study_id = c("a", "b", "c"), cronbach_alpha = c(0.80, 0.82, 0.85),
                  n_sample = c(NA, NA, 2), n_items = 10,
                  cronbach_alpha_se = c(0.02, NA, NA),
                  cronbach_alpha_ci_lo = c(NA, 0.78, NA), cronbach_alpha_ci_up = c(NA, 0.86, NA))
  f <- .rel(d, "alpha")$flags
  expect_false(any(grepl("reported without a standard error", f)))
  # n = 2 is V50's (a present but impossible count), not a second message
  expect_match(f[3], "[UNUSUAL] 'n_sample' = 2", fixed = TRUE)
})

test_that("under alpha_se_source = 'reported' every bare alpha is named", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.80, 0.82), n_sample = 100,
                  n_items = 10, cronbach_alpha_se = c(NA, 0.02))
  f <- .rel(d, "alpha", alpha_se_source = "reported")$flags
  expect_match(f[1], "[INFO] 'cronbach_alpha' reported without a standard error or confidence interval: under alpha_se_source = 'reported'",
               fixed = TRUE)
  expect_false(grepl("reported without a standard error", f[2]))
})

test_that("an ICC missing n_sample or n_measurements is named too", {
  d <- data.frame(study_id = c("a", "b", "c"), icc = c(0.80, 0.82, 0.75),
                  n_sample = c(NA, 100, 100), n_measurements = c(2, NA, 2))
  f <- .rel(d, "icc")$flags
  expect_match(f[1], "[INFO] 'icc' reported without a standard error or confidence interval, and the closed-form ICC variance cannot be computed for this row because 'n_sample' is missing",
               fixed = TRUE)
  expect_match(f[2], "because 'n_measurements' is missing", fixed = TRUE)
  expect_false(grepl("reported without a standard error", f[3]))
})

test_that("V46 is scoped to the measure analysed", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(0.80, 0.82), icc = c(0.7, 0.8),
                  n_sample = c(NA, 100), n_items = 10, n_measurements = 2)
  expect_false(any(grepl("'cronbach_alpha' reported without", .rel(d, "icc")$flags)))
  expect_false(any(grepl("'icc' reported without", .rel(d, "alpha")$flags)))
})
