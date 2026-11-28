## The range against the interquartile range of one group, (max - min) / (q3 - q1) (2026-11-28).
## A minimum or a maximum typed with a misplaced decimal in a five-number summary was seen by
## no check under the standardized measures, since two estimates rebuilt from the medians of one
## row are no longer compared with each other. The check is an input check, the same under every
## measure. On the tree before it no block passes: the message does not exist.

skip_on_cran()

.ri_q <- function(e) suppressWarnings(suppressMessages(e))
.ri_iv <- function(d, measure = "g", ...) attr(.ri_q(convert_df(d, measure = measure, verbose = FALSE, ...)), "input_validation")
.ri_msgs <- function(iv, i) grep("Range/IQR ratio", trimws(strsplit(iv[[i]], "; ", fixed = TRUE)[[1]]), value = TRUE)
.ri_n <- function(iv) vapply(seq_along(iv), function(i) length(.ri_msgs(iv, i)), integer(1))
# the band, written here: the ratio a normal sample of n gives, and the ceiling of the default
.ri_expect <- function(n) 2 * stats::qnorm((n - 0.375) / (n + 0.25)) / 1.349
.ri_ceiling <- function(n, k = 8) k * .ri_expect(n) * pmax(1, sqrt(20 / n))
.ri_row <- function(n = 12, lo = 34.1, q1 = 43.2, med = 50.3, q3 = 57.4, hi = 66.2, id = "a") {
  data.frame(study_id = id, n_exp = n, n_nexp = 14, min_exp = lo, q1_exp = q1, med_exp = med, q3_exp = q3, max_exp = hi,
             min_nexp = 31.5, q1_nexp = 42.9, med_nexp = 48.8, q3_nexp = 55.1, max_nexp = 64.9, stringsAsFactors = FALSE)
}

test_that("a maximum typed ten times too large is named, in its group, under every measure, and the data are kept", {
  ok <- .ri_row(); bad <- .ri_row(hi = 662)
  # (662 - 34.1) / (57.4 - 43.2) = 44.22, where 12 values of a normal score give 2.4 and the
  # ceiling is 8 x 2.424 x sqrt(20 / 12) = 25.04
  expect_equal(.ri_expect(12), 2.424076, tolerance = 1e-6)
  expect_equal(.ri_ceiling(12), 25.03575, tolerance = 1e-6)
  msg <- paste0("[UNUSUAL] Range/IQR ratio implausible: ('max_exp' - 'min_exp') / ('q3_exp' - 'q1_exp') = 44.22 ",
                "(expected ~2.4 for n = 12, accepted up to 25.04). Possible misplaced decimal in the minimum or the ",
                "maximum, or a very skewed score")
  for (m in c("d", "g", "md", "or", "r", "z")) {
    expect_identical(.ri_msgs(.ri_iv(bad, m), 1), msg, info = m)
    expect_length(.ri_msgs(.ri_iv(ok, m), 1), 0L)
  }
  # the flag is in the scope of the columns it names, and the values are kept as entered
  r <- .ri_q(convert_df(bad, measure = "g", verbose = FALSE))
  s <- .ri_q(summary(r, flags = TRUE, guidance = TRUE))
  expect_true(grepl(msg, s$flags_crude, fixed = TRUE))
  expect_false(grepl("Range/IQR", ifelse(is.na(s$flags_adjusted), "", s$flags_adjusted)))
  expect_identical(attr(r, "raw_data")$max_exp, 662)
  # a check that keeps the data withdraws no method: the row keeps the estimate it had
  # without the check, and its guidance stays empty
  off <- .ri_q(summary(.ri_q(convert_df(bad, measure = "g", verbose = FALSE,
                                        flag_options = list(range_iqr_hi_mult = Inf))), flags = TRUE))
  expect_identical(s$es_crude, off$es_crude); expect_identical(s$se_crude, off$se_crude)
  expect_true(is.finite(s$es_crude))
  expect_true(is.na(s$es_guidance_crude) || !nzchar(s$es_guidance_crude))
  expect_false(grepl("Range/IQR", ifelse(is.na(off$flags_crude), "", off$flags_crude)))
  # the non-exposed group is read too, and each group has its own message
  both <- bad; both$max_nexp <- 649
  mm <- .ri_msgs(.ri_iv(both), 1)
  expect_length(mm, 2L)
  expect_match(mm[2], "('max_nexp' - 'min_nexp') / ('q3_nexp' - 'q1_nexp') = 50.61 (expected ~2.5 for n = 14, accepted up to 24.21)",
               fixed = TRUE)
  # in the layout without a split between crude and adjusted estimates the message is there once
  un <- .ri_q(summary(.ri_q(convert_df(bad, measure = "g", verbose = FALSE, split_adjusted = FALSE)), flags = TRUE))
  expect_identical(lengths(regmatches(un$flags, gregexpr("Range/IQR ratio", un$flags, fixed = TRUE))), 1L)
})

test_that("the band: the ratio of a normal sample, a ceiling of 8 times it, wider below 20 participants", {
  for (n in c(6, 10, 20, 100, 1000)) {
    b <- .range_iqr_band(n, 0, 8)
    expect_equal(b$expect, .ri_expect(n), tolerance = 1e-12)
    expect_equal(b$hi, .ri_ceiling(n), tolerance = 1e-12)
    expect_identical(b$lo, 0)
  }
  # the widening stops at 20 participants: 8 times the normal ratio from there on
  expect_equal(.range_iqr_band(c(20, 50, 2000), 0, 8)$hi / .range_iqr_band(c(20, 50, 2000), 0, 8)$expect, c(8, 8, 8))
  expect_equal(.range_iqr_band(5, 0, 8)$hi / .range_iqr_band(5, 0, 8)$expect, 16, tolerance = 1e-12)
  # just above and just below the ceiling, on values with two decimals: at n = 100 the ceiling
  # is 8 x 3.704 = 29.63, and the rounding of four values printed to 0.01 leaves the ratio
  # (range - 0.01) / (10 + 0.01)
  expect_equal(.ri_ceiling(100), 29.63488, tolerance = 1e-6)
  rng_at <- function(r) r * 10.01 + 0.01
  above <- .ri_row(n = 100, lo = 10.11, q1 = 40.11, med = 45.11, q3 = 50.11, hi = round(10.11 + rng_at(29.70), 2))
  below <- .ri_row(n = 100, lo = 10.11, q1 = 40.11, med = 45.11, q3 = 50.11, hi = round(10.11 + rng_at(29.57), 2))
  expect_length(.ri_msgs(.ri_iv(above), 1), 1L)
  expect_length(.ri_msgs(.ri_iv(below), 1), 0L)
  # the same range is inside the ceiling of a small group and outside that of a large one
  r20 <- function(n) .ri_row(n = n, lo = 10.11, q1 = 40.11, med = 45.11, q3 = 50.11, hi = 270.11)   # R = 26
  expect_length(.ri_msgs(.ri_iv(r20(8)), 1), 0L)      # ceiling 26.9
  expect_length(.ri_msgs(.ri_iv(r20(20)), 1), 1L)     # ceiling 22.2
  expect_length(.ri_msgs(.ri_iv(r20(300)), 1), 0L)    # ceiling 34.0
  expect_gt(.ri_ceiling(8), 26); expect_lt(.ri_ceiling(20), 26); expect_gt(.ri_ceiling(300), 26)
})

test_that("the rounding of the printed values is taken off before the ratio is called implausible", {
  # quartiles printed 4 and 5 can be 3.5 and 5.5: an interquartile range of 1 printed in integers
  # is one of 0 to 2. At n = 30 the ceiling is 24.20. A range of 49 gives a ratio of 49 as printed
  # and of (49 - 1) / (1 + 1) = 24 at the least: not named. A range of 50 gives 24.5: named.
  expect_equal(.ri_ceiling(30), 24.19897, tolerance = 1e-5)
  int49 <- .ri_row(n = 30, lo = 0, q1 = 4, med = 4, q3 = 5, hi = 49)
  int50 <- .ri_row(n = 30, lo = 0, q1 = 4, med = 4, q3 = 5, hi = 50)
  expect_length(.ri_msgs(.ri_iv(int49), 1), 0L)
  m50 <- .ri_msgs(.ri_iv(int50), 1)
  expect_length(m50, 1L)
  # the message prints the ratio of the values as entered
  expect_match(m50, "= 50.00 (expected ~3.0 for n = 30, accepted up to 24.20)", fixed = TRUE)
  # the same summary printed with one decimal leaves the ratio (49 - 0.1) / (1 + 0.1) = 44.5: named
  dec <- .ri_row(n = 30, lo = 0.1, q1 = 4.1, med = 4.4, q3 = 5.1, hi = 49.1)
  expect_length(.ri_msgs(.ri_iv(dec), 1), 1L)
  # correct integer summaries with a narrow interquartile range are never named: sums of eight
  # items scored 0 to 3 with a floor effect, and integer totals, 6 to 300 participants
  set.seed(20261128)
  rows <- lapply(1:240, function(i) {
    n <- sample(c(6:40, 60, 100, 300), 1)
    x <- if (i %% 2) rowSums(matrix(sample(0:3, 8 * n, TRUE, prob = c(0.6, 0.25, 0.1, 0.05)), n, 8)) else round(stats::rnorm(n, 12, 2))
    y <- round(stats::rnorm(14, 12, 4))
    q <- function(v) unname(stats::quantile(v, c(0, .25, .5, .75, 1)))
    data.frame(study_id = paste0("s", i), n_exp = n, n_nexp = 14, t(stats::setNames(q(x), paste0(c("min", "q1", "med", "q3", "max"), "_exp"))),
               t(stats::setNames(q(y), paste0(c("min", "q1", "med", "q3", "max"), "_nexp"))))
  })
  d <- do.call(rbind, rows)
  expect_identical(sum(.ri_n(.ri_iv(d, "md"))), 0L)
  # and the same rows with the maximum of the exposed group typed 10 times too large are named
  # wherever the interquartile range printed is above 0 and the group has 6 participants or more
  dx <- d; dx$max_exp <- 10 * dx$max_exp
  named <- .ri_n(.ri_iv(dx, "md")) > 0
  readable <- with(dx, q3_exp > q1_exp)
  expect_false(any(named & !readable))
  expect_gt(mean(named[readable]), 0.75)
})

test_that("not read: fewer than 6 participants, an interquartile range of 0, quantiles out of order, a missing value", {
  # five participants: the quartiles are the second and the fourth value
  expect_length(.ri_msgs(.ri_iv(.ri_row(n = 5, hi = 662)), 1), 0L)
  expect_length(.ri_msgs(.ri_iv(.ri_row(n = 6, hi = 662)), 1), 1L)
  expect_identical(.range_iqr_min_n, 6)
  # the two quartiles printed equal: the ratio does not exist
  expect_length(.ri_msgs(.ri_iv(.ri_row(q1 = 50.3, q3 = 50.3, hi = 662)), 1), 0L)
  # quantiles out of order are named by their own check, and by it alone
  iv <- .ri_iv(.ri_row(q3 = 41, hi = 662))
  expect_length(.ri_msgs(iv, 1), 0L)
  expect_true(grepl("Non-monotonic quantile summary for 'exp'", iv[[1]], fixed = TRUE))
  iv2 <- .ri_iv(.ri_row(med = 60, hi = 662))
  expect_length(.ri_msgs(iv2, 1), 0L)
  expect_true(grepl("Non-monotonic quantile summary", iv2[[1]], fixed = TRUE))
  # a minimum above the first quartile, a maximum below the third
  expect_length(.ri_msgs(.ri_iv(.ri_row(lo = 45, hi = 662)), 1), 0L)
  # a value or the group size missing, or infinite
  for (cc in c("min_exp", "q1_exp", "q3_exp", "max_exp", "n_exp")) {
    d <- .ri_row(hi = 662); d[[cc]] <- NA_real_
    expect_length(.ri_msgs(.ri_iv(d), 1), 0L)
  }
  expect_length(.ri_msgs(.ri_q(.ri_iv(.ri_row(hi = Inf), correct_inputs = FALSE)), 1), 0L)
  # the median is not needed
  d <- .ri_row(hi = 662); d$med_exp <- NA_real_
  expect_length(.ri_msgs(.ri_iv(d), 1), 1L)
  d$med_exp <- NULL; d$med_nexp <- NULL
  expect_length(.ri_msgs(.ri_iv(d), 1), 1L)
  # a mean and an SD beside the five numbers change nothing to the check
  d <- cbind(.ri_row(hi = 662), mean_exp = 50, mean_sd_exp = 10, mean_nexp = 49, mean_sd_nexp = 9.5)
  expect_length(.ri_msgs(.ri_iv(d), 1), 1L)
})

test_that("the two options: defaults, a ceiling switched off or moved, a floor, a wrong value, and where they are read", {
  expect_identical(.default_flag_options()$range_iqr_hi_mult, 8)
  bad <- .ri_row(hi = 662); ok <- .ri_row()
  expect_length(.ri_msgs(.ri_iv(bad, flag_options = list(range_iqr_hi_mult = Inf)), 1), 0L)
  expect_length(.ri_msgs(.ri_iv(bad, flag_options = list(range_iqr_hi_mult = 20)), 1), 0L)   # ceiling 62.6
  # a lower ceiling names a correct row: 2.26 above 0.5 x 2.424 x 1.29 = 1.56
  low <- .ri_msgs(.ri_iv(ok, flag_options = list(range_iqr_hi_mult = 0.5)), 1)
  expect_length(low, 2L)      # the two groups of the row
  expect_match(low[1], "= 2.26 (expected ~2.4 for n = 12, accepted up to 1.56)", fixed = TRUE)
  # no floor by default, and one when asked for: the range hardly wider than the interquartile range
  expect_identical(.default_flag_options()$range_iqr_lo_mult, 0)
  narrow <- .ri_row(n = 100, lo = 43.1, q1 = 43.2, med = 50.3, q3 = 57.4, hi = 57.5)     # R = 1.01
  expect_length(.ri_msgs(.ri_iv(narrow), 1), 0L)
  fl <- .ri_msgs(.ri_iv(ok, flag_options = list(range_iqr_lo_mult = 1.2)), 1)
  expect_length(fl, 2L)
  expect_match(fl[1], paste0("[UNUSUAL] Range/IQR ratio implausible: ('max_exp' - 'min_exp') / ('q3_exp' - 'q1_exp') = 2.26 ",
                          "(expected ~2.4 for n = 12, accepted from 2.91). The range is hardly wider than the interquartile range"),
               fixed = TRUE)
  expect_equal(.range_iqr_band(12, 1.2, 8)$lo, 1.2 * .ri_expect(12), tolerance = 1e-12)
  # a negative multiplier is refused with a warning and the default is used
  expect_warning(iv <- suppressMessages(convert_df(bad, measure = "g", verbose = FALSE, flag_options = list(range_iqr_hi_mult = -2))),
                 "'range_iqr_hi_mult' = -2")
  expect_length(.ri_msgs(attr(iv, "input_validation"), 1), 1L)
  # the options are read by convert_df(): given to summary() alone they do nothing, and it says so
  r <- .ri_q(convert_df(bad, measure = "g", verbose = FALSE))
  expect_warning(s <- suppressMessages(summary(r, flags = TRUE, flag_options = list(range_iqr_hi_mult = Inf))),
                 "'range_iqr_hi_mult' had no effect")
  expect_true(grepl("Range/IQR", s$flags_crude))
})
