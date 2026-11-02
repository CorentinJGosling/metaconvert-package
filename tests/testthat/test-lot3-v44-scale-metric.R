## Lot 3 (2026-09-28), items A9 and B3: V44's floor position on other metrics than a sum
## score, and what its message says about I-squared.
##   A9  scale_metric: "sum" (default), "item_mean", "0-100". On the COLIVE WHODAS sheet
##       (a 0-100 metric) the sum-score reading gave five false [INVALID] and one false
##       [UNUSUAL] (audit 2026-09-27, D-16).
##   B3  the reported I-squared overstates the true-variance one by (c - 1)(1 - I2), which
##       is 1 - 1/c at zero heterogeneity (audit script 61), not "negligible above 90%";
##       the c ranges quoted are the analysed coefficient's own (aggregate 11e, script 64).

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.v44 <- function(d, measure = "alpha", ...) {
  as.data.frame(.q(summary(.q(convert_df(d, measure = measure, verbose = FALSE,
                                          split_adjusted = FALSE, ...)), flags = TRUE)))$flags
}
.base <- function(...) {
  data.frame(study_id = "s", cronbach_alpha = 0.85, n_sample = 300, n_items = 12,
             n_response_categories = 5, scale_min = 1, ...)
}

test_that("a 0-100 mean is placed on its own range instead of being read as a sum score", {
  # WHODAS-like: a mean of 8 on 0-100 read as a 12-item sum is an item mean of 0.67, below
  # the item minimum 1: the false [INVALID] of the COLIVE WHODAS rows
  d <- .base(scale_mean = 8)
  f_sum <- .v44(d)
  expect_match(f_sum, "Scale mean outside its own range", fixed = TRUE)
  d$scale_metric <- "0-100"
  f <- .v44(d)
  expect_false(grepl("Scale mean outside", f, fixed = TRUE))
  expect_match(f, "[UNUSUAL] Floor effect", fixed = TRUE)
  expect_match(f, "nearer endpoint of 0.08", fixed = TRUE)
  # a mean of 22 is the mild band
  d$scale_mean <- 22
  expect_match(.v44(d), "[INFO] Floor effect", fixed = TRUE)
  # out of [0, 100] is still impossible
  d$scale_mean <- 104
  expect_match(.v44(d), "is not within [0, 100] implied by scale_metric = '0-100'", fixed = TRUE)
})

test_that("an item mean is read as one, and an unknown metric skips the row", {
  d <- .base(scale_mean = 1.5, scale_metric = "item_mean")      # (1.5 - 1) / 4 = 0.125
  f <- .v44(d)
  expect_match(f, "[UNUSUAL] Floor effect", fixed = TRUE)
  expect_match(f, "nearer endpoint of 0.12", fixed = TRUE)
  d$scale_metric <- "non precise"
  expect_false(grepl("Floor effect|Scale mean outside", .v44(d)))
  d$scale_metric <- NA                                          # blank: the sum-score default
  expect_match(.v44(d), "Scale mean outside its own range", fixed = TRUE)   # 1.5/12 < 1
})

test_that("the default metric is unchanged: a sum score as before", {
  d <- .base(scale_mean = 12 * 1.5)                             # item mean 1.5 -> 0.125
  expect_match(.v44(d), "[UNUSUAL] Floor effect", fixed = TRUE)
  d$scale_metric <- "sum"
  expect_match(.v44(d), "nearer endpoint of 0.12", fixed = TRUE)
})

test_that("V44 states the consequence for I-squared, without simulation figures", {
  f <- .v44(.base(scale_mean = 12 * 1.5))
  # Re-pinned on 2026-11-02: the maintainer ruled that user-visible text quotes no
  # simulation figures (a separate paper will), so the message keeps its reason in
  # words and the figures are recorded in CLAUDE.md only.
  expect_match(f, "standard error is too small here, which overstates I-squared, ", fixed = TRUE)
  expect_match(f, "tau-squared and the prediction interval of the pool", fixed = TRUE)
  expect_false(grepl("1.5-3.8", f, fixed = TRUE))
  expect_false(grepl("points at a reported", f, fixed = TRUE))
  expect_false(grepl("negligible", f, fixed = TRUE))
  o <- data.frame(study_id = "s", omega = 0.85, n_sample = 300, n_items = 12,
                  n_response_categories = 5, scale_min = 1, scale_mean = 12 * 1.5)
  fo <- .v44(o, measure = "omega", omega_se_source = "closed_form")
  expect_match(fo, "closed-form (n, k) omega standard error", fixed = TRUE)
  # the mild band
  fm <- .v44(.base(scale_mean = 12 * 1.96))                     # (1.96 - 1)/4 = 0.24
  expect_match(fm, "[INFO] Floor effect", fixed = TRUE)
  expect_false(grepl("1.06-1.42", fm, fixed = TRUE))
})

test_that("the identity behind the message: 1 - I2_true = c (1 - I2_reported) at equal v", {
  for (cc in c(1.2, 2, 3.8)) for (i2t in c(0, 0.5, 0.9)) {
    v <- 1; tau2 <- i2t * cc * v / (1 - i2t)
    i2r <- (tau2 + (cc - 1) * v) / (tau2 + cc * v)
    expect_equal(1 - i2t, cc * (1 - i2r), tolerance = 1e-14)
  }
})
