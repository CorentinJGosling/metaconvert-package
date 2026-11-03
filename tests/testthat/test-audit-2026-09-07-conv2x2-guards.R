# AUDIT-2026-09-07, fix plan item 2: the metafor::conv.2x2() crashes and the phi
# fallback that fired on rows whose margins were present but impossible.
#
# es_from_phi() / es_from_chisq() / es_from_chisq_pval() handed n_sample / n_exp /
# n_cases straight to metafor::conv.2x2(), which stop()s on a margin larger than the
# sample size or a negative count. convert_df() calls those routes on every row for
# every measure, so one such row aborted the whole run -- with no phi or chi-square in
# the data, under correct_inputs = FALSE too. Separately, a phi the margins cannot
# attain (max 0.333 at n_exp 10 / n_cases 50 / N 100) fell back to phi-as-Pearson-r
# under a message claiming the margins were missing, and reached summary() unflagged.
# Every assertion below fails on the pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, ...)),
                               flags = TRUE)))
}

test_that("a margin larger than the sample size degrades to a per-row NA on the direct routes", {
  expect_no_error(p <- .quiet(es_from_phi(phi = c(0.3, 0.3), n_sample = c(100, 100),
                                          n_cases = c(150, 50), n_exp = c(50, 50))))
  ref <- .quiet(es_from_phi(phi = 0.3, n_sample = 100, n_cases = 50, n_exp = 50))
  expect_true(is.na(p$logor[1])); expect_true(is.na(p$d[1])); expect_true(is.na(p$r[1]))
  expect_equal(p$d[2], ref$d); expect_equal(p$logor[2], ref$logor)

  expect_no_error(cq <- .quiet(es_from_chisq(chisq = c(9, 9), n_sample = c(100, 100),
                                             n_cases = c(50, 50), n_exp = c(150, 50))))
  expect_true(is.na(cq$d[1])); expect_false(is.na(cq$d[2]))
  expect_no_error(cp <- .quiet(es_from_chisq_pval(chisq_pval = c(0.01, 0.01),
                                                  n_sample = c(100, 100), n_cases = c(50, 50),
                                                  n_exp = c(150, 50))))
  expect_true(is.na(cp$d[1])); expect_false(is.na(cp$d[2]))

  # negative counts / sample sizes are the other conv.2x2() stop()
  expect_no_error(ng <- .quiet(es_from_phi(phi = 0.3, n_sample = -100, n_cases = 20, n_exp = 50)))
  expect_true(is.na(ng$d))
  # a statistic-less row with impossible margins (what convert_df() hands the route on
  # a means_sd study) is silent
  expect_no_error(.quiet(es_from_chisq(chisq = NA_real_, n_sample = 153, n_exp = 174, n_cases = 62)))
})

test_that("n_exp > n_sample no longer aborts convert_df(), for any measure and either correct_inputs", {
  d <- data.frame(study_id = c("bad", "good"), pearson_r = c(0.28, 0.30),
                  n_sample = c(100, 100), n_exp = c(120, 50))
  expect_no_error(s <- .smry(d, "g"))
  expect_true(grepl("Inconsistent input: 'n_exp' > 'n_sample'", s$flags_crude[1], fixed = TRUE))
  expect_false(is.na(s$es_crude[2]))
  expect_no_error(s2 <- .smry(d, "g", correct_inputs = FALSE))
  expect_true(grepl("'n_exp' = 120 > 'n_sample' = 100", s2$flags_crude[1], fixed = TRUE))
  expect_false(is.na(s2$es_crude[2]))

  # the fuzz auditor's row: means/SDs, an n_cases and an n_sample smaller than n_exp
  d2 <- data.frame(study_id = c("S1", "S2"), n_exp = c(174, 60), n_nexp = c(368, 60),
                   mean_exp = c(16.6, 10), mean_sd_exp = c(11.6, 2),
                   mean_nexp = c(16.7, 12), mean_sd_nexp = c(6.9, 2),
                   n_cases = c(62, NA), n_sample = c(153, NA))
  expect_no_error(s3 <- .smry(d2, "g"))
  expect_false(is.na(s3$es_crude[2]))
  # n_nexp > n_sample too
  d3 <- data.frame(study_id = "A", cohen_d = 0.5, n_sample = 100, n_nexp = 120)
  expect_no_error(s4 <- .smry(d3, "d"))
  expect_true(grepl("'n_nexp' > 'n_sample'", s4$flags_crude, fixed = TRUE))

  # a negative sample size under correct_inputs = FALSE (the second manifestation)
  d4 <- data.frame(study_id = c("S1", "S2"), n_exp = c(-5, 60), n_nexp = c(50, 60),
                   mean_exp = c(10, 11), mean_sd_exp = c(2, 2), mean_nexp = c(12, 13),
                   mean_sd_nexp = c(2, 2), n_cases = c(20, 25), n_sample = c(100, 120))
  expect_no_error(s5 <- .smry(d4, "g", correct_inputs = FALSE))
  expect_false(is.na(s5$es_crude[2]))
})

test_that("a phi (or chi-square) its margins cannot attain is NA, flagged, and never converted as a Pearson r", {
  # max attainable |phi| for N = 100, n_exp = 10, n_cases = 50 is 1/3 (table 10/0/40/50)
  imp <- .quiet(es_from_phi(phi = 0.6, n_sample = 100, n_cases = 50, n_exp = 10))
  expect_true(all(is.na(imp[, c("logor", "d", "g", "r", "z")])))
  att <- .quiet(es_from_phi(phi = 0.25, n_sample = 100, n_cases = 50, n_exp = 10))
  expect_false(is.na(att$d))
  imp_c <- .quiet(es_from_chisq(chisq = 36, n_sample = 100, n_cases = 50, n_exp = 10))
  expect_true(all(is.na(imp_c[, c("logor", "d", "r")])))

  d <- data.frame(study_id = c("impossible_phi", "attainable_phi"), phi = c(0.6, 0.25),
                  n_sample = 100, n_cases = 50, n_exp = 10)
  s <- .smry(d, "d")
  expect_true(is.na(s$es_crude[1]))
  expect_true(grepl("[INVALID] 'phi' = 0.6 exceeds", s$flags_crude[1], fixed = TRUE))
  # re-pinned 2026-11-02 (audit FX4a, B-01): the bound is the largest positive phi
  expect_true(grepl("max phi = 0.333", s$flags_crude[1], fixed = TRUE))
  expect_false(is.na(s$es_crude[2]))
  expect_equal(s$flags_crude[2], "")
  # preserved but flagged when corrections are off; still not converted as a Pearson r
  s2 <- .smry(d, "d", correct_inputs = FALSE)
  expect_true(is.na(s2$es_crude[1]))
  expect_true(grepl("[INVALID] 'phi' = 0.6 exceeds", s2$flags_crude[1], fixed = TRUE))

  dc <- data.frame(study_id = c("imp", "ok"), chisq = c(36, 6), n_sample = 100,
                   n_cases = 50, n_exp = 10)
  sc <- .smry(dc, "d")
  expect_true(is.na(sc$es_crude[1]))
  expect_true(grepl("[INVALID] 'chisq' = 36 exceeds", sc$flags_crude[1], fixed = TRUE))
  expect_false(is.na(sc$es_crude[2]))

  # rounding-aware: a phi printed at 2 dp that rounds to the bound is attainable
  d_edge <- data.frame(study_id = "edge", phi = 0.33, n_sample = 100, n_cases = 50, n_exp = 10)
  expect_equal(.smry(d_edge, "d")$flags_crude, "")
})

test_that("the phi-as-Pearson fallback still applies when the margins really are missing", {
  fb <- .quiet(es_from_phi(phi = 0.3, n_sample = 100))
  ref <- .quiet(es_from_pearson_r(pearson_r = 0.3, n_sample = 100))
  expect_equal(fb$d, ref$d); expect_equal(fb$r, 0.3)
  half <- .quiet(es_from_phi(phi = 0.3, n_sample = 100, n_exp = 40))
  expect_equal(half$d, ref$d)
})
