## Audit of 2026-11-02 (second round), the secondary questions the maintainer decided on
## 2026-11-05 (S1, S5, S9, S12, S18 of the table of fix/*/questions.md). Every block fails on
## the working tree before them (audit/2026-11-02-audit/fix/secondary/pre_tree, proofs in
## fix/secondary/proof_pre.txt and proof_new.txt).

skip_on_cran()

.qs <- function(expr) suppressMessages(suppressWarnings(expr))
.ivs <- function(d, measure, ...) {
  attr(.qs(convert_df(d, measure = measure, verbose = FALSE, ...)), "input_validation")
}
.sms <- function(d, measure, ...) {
  .qs(summary(.qs(convert_df(d, measure = measure, verbose = FALSE, ...)), flags = TRUE))
}

# ---------------------------------------------------------------------------------------
test_that("S1: a five-number summary out of order gives no mean and no SD", {
  # the median above Q3, with q1 < q3: each helper refuses its own cells out of order
  expect_true(is.na(metaConvert:::.mean_sd_from_quarts(q1 = 2, med = 5, q3 = 4, n = 30)$sd))
  expect_true(is.na(metaConvert:::.mean_sd_from_quarts(q1 = 2, med = 5, q3 = 4, n = 30)$mean))
  expect_true(is.na(metaConvert:::.mean_sd_from_range(min = 1, med = 25, max = 20, n = 30)$sd))
  expect_true(is.na(metaConvert:::.mean_sd_from_five(min = 3, q1 = 2, med = 5, q3 = 8, max = 12,
                                                     n = 30)$sd))
  expect_true(is.na(es_from_med_quarts(2, 5, 4, 30, 2, 4, 7, 30)$d))
  expect_true(is.na(es_from_med_min_max(1, 25, 20, 30, 0, 4, 15, 30)$d))
  # pool_arms() reads all the cells of the arm: a minimum above Q1 blocks the quartiles too
  q <- metaConvert:::.mean_sd_from_quantiles(min = 3, q1 = 2, med = 5, q3 = 8, max = 12, n = 30)
  expect_true(is.na(q$mean))
  expect_true(is.na(q$sd))
  # ties are allowed, and a summary in order is still converted
  expect_false(is.na(metaConvert:::.mean_sd_from_quarts(q1 = 2, med = 2, q3 = 4, n = 30)$sd))
  expect_false(is.na(es_from_med_quarts(2, 3, 4, 30, 2, 4, 7, 30)$d))
})

test_that("S1: in convert_df() the quantiles of a group out of order are set to missing", {
  # min (3) above Q1 (2) in the exposed group; its quartiles alone are in order, so the
  # quartile route used to give an estimate from a summary known to be wrong
  d <- data.frame(study_id = "a",
                  min_exp = 3, q1_exp = 2, med_exp = 5, q3_exp = 8, max_exp = 12, n_exp = 30,
                  min_nexp = 0, q1_nexp = 2, med_nexp = 4, q3_nexp = 7, max_nexp = 11, n_nexp = 30)
  iv <- .ivs(d, "d")
  expect_match(iv[1], "Non-monotonic quantile summary for 'exp'", fixed = TRUE)
  expect_match(iv[1], "set to missing", fixed = TRUE)
  expect_true(is.na(.sms(d, "d")$es_crude[1]))
  # under correct_inputs = FALSE the values are kept and the quartile route reads them
  expect_false(is.na(.sms(d, "d", correct_inputs = FALSE)$es_crude[1]))
  # the other group, in order, is not touched
  ok <- d; ok$min_exp <- 1
  expect_false(grepl("Non-monotonic", .ivs(ok, "d")[1], fixed = TRUE))
  expect_false(is.na(.sms(ok, "d")$es_crude[1]))
})

# ---------------------------------------------------------------------------------------
test_that("S5: a standardized coefficient of 1 or more is named", {
  d <- data.frame(study_id = c("a", "b", "c"), beta_std = c(1.2, -1, 0.4), n_exp = 20, n_nexp = 22)
  iv <- .ivs(d, "d")
  expect_match(iv[1], "[INVALID] 'beta_std' = 1.2", fixed = TRUE)
  expect_match(iv[2], "[INVALID] 'beta_std' = -1", fixed = TRUE)
  expect_false(grepl("beta_std", iv[3], fixed = TRUE))
  s <- .sms(d, "d")
  expect_true(all(is.na(s$es_crude[1:2])))
  expect_false(is.na(s$es_crude[3]))
  expect_match(s$flags_crude[1], "'beta_std' = 1.2", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("S9: an RD interval ending beyond [-1, 1] is kept and named", {
  d <- data.frame(study_id = "a", rd = 0.95, rd_ci_lo = 0.85, rd_ci_up = 1.05)
  iv <- .ivs(d, "rd")
  expect_false(grepl("[INVALID]", iv[1], fixed = TRUE))
  expect_match(iv[1], "[UNUSUAL] Reported CI bound outside the valid range of a risk difference: 'rd_ci_up' = 1.05",
               fixed = TRUE)
  s <- .sms(d, "rd")
  expect_equal(s$es_crude[1], 0.95, tolerance = 1e-12)
  expect_equal(s$se_crude[1], 0.2 / (2 * qnorm(0.975)), tolerance = 1e-12)
  # under rd the output interval is the same one, named by its own check: one message
  expect_match(s$flags_crude[1], "[UNUSUAL] RD CI bound outside [-1, 1]", fixed = TRUE)
  expect_false(grepl("Reported CI bound outside", s$flags_crude[1], fixed = TRUE))
  # under nnt nothing else sees the bound
  expect_match(.sms(d, "nnt")$flags_crude[1], "Reported CI bound outside the valid range of a risk difference",
               fixed = TRUE)
  # the risk difference itself outside [-1, 1] is still set to missing
  iv2 <- .ivs(data.frame(study_id = "a", rd = 10, rd_ci_lo = 5, rd_ci_up = 15), "rd")
  expect_match(iv2[1], "'rd' = 10 (valid: [-1, 1]), set to missing", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("S12: no total is derived from an invalid group size", {
  # an empty group (n_exp = 0) used to give n_sample = 0 + 50 = 50, which the correlation
  # read as a known total
  z <- data.frame(study_id = c("a", "b"), pearson_r = 0.3, n_exp = c(0, 20), n_nexp = c(50, 20))
  s <- .sms(z, "r")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$se_crude[2], (1 - 0.3^2) / sqrt(40 - 1), tolerance = 1e-12)
  expect_match(.ivs(z, "r")[1], "Zero sample size: 'n_exp' = 0", fixed = TRUE)
  # a negative group gave n_sample = -10 + 50 = 40, below the other group, so the
  # part-total check named a total the user never entered and also set the valid
  # group of 50 to missing
  d <- data.frame(study_id = "a", pearson_r = 0.3, n_exp = -10, n_nexp = 50)
  iv <- .ivs(d, "r")
  expect_match(iv[1], "Negative input: 'n_exp'", fixed = TRUE)
  expect_false(grepl("'n_sample'", iv[1], fixed = TRUE))
  # a total the user entered is the user's and is kept
  u <- data.frame(study_id = "a", pearson_r = 0.3, n_exp = -10, n_nexp = 50, n_sample = 60)
  expect_equal(.sms(u, "r")$se_crude[1], (1 - 0.3^2) / sqrt(60 - 1), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------------------
test_that("S18: every count of df.haza is a whole number", {
  # rows 14, 33, 51 and 62 had cells rebuilt from a rounded proportion (40.016 and 0.984 on
  # row 51); rounded on 2026-11-06, each pair still adds up to its group
  cnt <- grep("^n_(cases|controls)", names(df.haza), value = TRUE)
  for (cc in cnt) {
    v <- df.haza[[cc]]
    expect_true(all(is.na(v) | v == round(v)), info = cc)
  }
  expect_equal(df.haza$n_cases_nexp[51], 40)
  expect_equal(df.haza$n_controls_nexp[51], 1)
  expect_equal(unlist(df.haza[33, c("n_cases_exp", "n_controls_exp", "n_cases_nexp", "n_controls_nexp")],
                      use.names = FALSE), c(102, 38, 112, 8))
  r <- c(14, 33, 51, 62)
  expect_equal(df.haza$n_cases_exp[r] + df.haza$n_controls_exp[r], df.haza$n_exp[r])
  expect_equal(df.haza$n_cases_nexp[r] + df.haza$n_controls_nexp[r], df.haza$n_nexp[r])
})

# ---------------------------------------------------------------------------------------
test_that("S3: a blank label under logvr or logcvr gives no estimate", {
  d <- data.frame(study_id = c("a", "b"), user_es_crude = c(0.3, 0.2), user_se_crude = 0.1,
                  user_es_original_measure_crude = c(NA, "logvr"))
  w <- character(0)
  s <- withCallingHandlers(
    suppressMessages(summary(convert_df(d, measure = "logvr", verbose = FALSE))),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.2)
  expect_true(any(grepl("blank user_es_original_measure_crude under measure = 'logvr'", w, fixed = TRUE)))
  # the same under logcvr, and on a direct call to the adjusted route
  s2 <- .qs(summary(.qs(convert_df(d[1, ], measure = "logcvr", verbose = FALSE))))
  expect_true(is.na(s2$es_crude[1]))
  expect_warning(a <- es_from_user_adj(user_es_adj = 0.3, user_se_adj = 0.1,
                                       user_es_original_measure_adj = NA,
                                       user_es_target_measure_adj = "logvr"),
                 "blank user_es_original_measure_adj under measure = 'logvr'", fixed = TRUE)
  expect_true(is.na(a$logvr))
  # a blank label under another measure keeps its passthrough
  s3 <- .qs(summary(.qs(convert_df(data.frame(study_id = "a", user_es_crude = 0.3, user_se_crude = 0.1),
                                   measure = "d", verbose = FALSE))))
  expect_equal(s3$es_crude[1], 0.3)
})
