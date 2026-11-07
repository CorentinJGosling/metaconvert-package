## Review of the checks added after the pre-release audit (2026-11-02): F2's ceiling for a
## within-group SMD, the pairs E10 compares, V40 on a cleaned interval, V10 on the
## regression SDs, V66's scope. Each block fails on the tree before the fixes and holds a
## specificity check: the flag still fires on the error it targets.

.af_sum <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.af_issues <- function(d, measure, ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...))),
       "input_validation")
}
.af_has <- function(f, pattern) grepl(pattern, f, fixed = TRUE)
.af_prec <- "Precision disagreement between estimates"

test_that("F2 reads a within-group SMD against the variance of its own standardizer", {
  # Baseline SD 3 (restricted by an inclusion threshold), follow-up SD 9, r = 0.2, n = 30:
  # the baseline-SD (default) dw has Var = (9 + 81 - 10.8) / (9 n) x n / (n - 1) + ...,
  # SE 0.558, above the d_z ceiling 2.5 sqrt(1/n + d^2/(2n)) = 0.505.
  d <- data.frame(study_id = c("restricted baseline", "SD ratio 4"), n_exp = 30,
                  mean_pre_exp = 20, mean_exp = 18, mean_pre_sd_exp = 3,
                  mean_sd_exp = c(9, 12), r_pre_post_exp = 0.2)
  for (m in c("dw", "gw")) {
    s <- .af_sum(d, m)
    expect_equal(as.numeric(s$se_crude[1]), c(dw = 0.5578, gw = 0.5432)[[m]], tolerance = 1e-3,
                 info = m)
    expect_false(any(.af_has(s$flags_crude, "Implausibly large SE")), info = m)
  }
  # under the other standardizers the SE was never near the ceiling, and stays unflagged
  for (p in c("morris_dav", "morris_drm", "morris_dz")) {
    expect_false(any(.af_has(.af_sum(d, "dw", pre_post_to_smd = p)$flags_crude,
                             "Implausibly large SE")), info = p)
  }
  # specificity: an SE entered by the user is still read against the d_z bound, also
  # beside pre/post SDs that would raise the ceiling of the means route
  u <- data.frame(study_id = c("user only", "user beside the SDs"), user_es_crude = 0.5,
                  user_se_crude = 1.0, user_es_original_measure_crude = "dw", n_exp = 30,
                  mean_pre_exp = c(NA, 20), mean_exp = c(NA, 18), mean_pre_sd_exp = c(NA, 3),
                  mean_sd_exp = c(NA, 9), r_pre_post_exp = c(NA, 0.2))
  su <- .af_sum(u, "dw")
  expect_identical(su$info_used_crude, c("user_input_crude", "user_input_crude"))
  expect_true(all(.af_has(su$flags_crude, "Implausibly large SE for N=30: SE=1.000 (ceiling ~0.48)")))
})

test_that("E10 does not compare a binary route with a continuous one", {
  # exact normal-model data (delta = 0.3, n = 200 per arm): the means and the responder
  # counts of the same outcome at a control rate of 5% and 3%. Dichotomising costs
  # precision: SE ratio 2.2 and 2.8, both rows correct.
  mk <- function(p0, n = 200, delta = 0.3) {
    cut <- qnorm(1 - p0); p1 <- 1 - pnorm(cut - delta)
    data.frame(study_id = sprintf("p0 = %.2f", p0), n_exp = n, n_nexp = n,
               mean_exp = 10 + delta, mean_nexp = 10, mean_sd_exp = 1, mean_sd_nexp = 1,
               n_cases_exp = round(n * p1), n_cases_nexp = round(n * p0))
  }
  d <- rbind(mk(0.05), mk(0.03))
  for (m in c("d", "g", "or")) {
    s <- .af_sum(d, m)
    expect_true(all(c(s$min_info_crude, s$max_info_crude) %in% c("means_sd", "2x2_sum")), info = m)
    expect_false(any(.af_has(s$flags_crude, .af_prec)), info = m)
  }
  # specificity: two binary routes are still compared (an OR whose CI is 3 times too narrow
  # beside its own table)
  a <- 30; b <- 70; cc <- 20; dd <- 80; or <- a * dd / (b * cc); se <- sqrt(1/a + 1/b + 1/cc + 1/dd)
  t3 <- data.frame(study_id = "OR CI too narrow", n_cases_exp = a, n_controls_exp = b,
                   n_cases_nexp = cc, n_controls_nexp = dd, n_exp = 100, n_nexp = 100,
                   or = round(or, 3), or_ci_lo = round(exp(log(or) - 1.96 * se / 3), 3),
                   or_ci_up = round(exp(log(or) + 1.96 * se / 3), 3))
  expect_match(.af_sum(t3, "or")$flags_crude, "ratio 3.0 (threshold: 2)", fixed = TRUE)
})

test_that("E10 does not compare a conversion at a fixed baseline risk with a table", {
  # one correct table, 50/100 against 2/100, entered as its cells and as its exact OR and
  # CI with the control risk: the RD from the OR holds the baseline risk fixed, and its SE
  # is sqrt(TR(1 - TR) / (BR(1 - BR))) = 3.6 times the binomial one
  a <- 50; b <- 50; cc <- 2; dd <- 98
  or <- a * dd / (b * cc); se <- sqrt(1/a + 1/b + 1/cc + 1/dd)
  d <- data.frame(study_id = "harm", n_cases_exp = a, n_controls_exp = b, n_cases_nexp = cc,
                  n_controls_nexp = dd, n_exp = 100, n_nexp = 100, or = or,
                  or_ci_lo = exp(log(or) - 1.96 * se), or_ci_up = exp(log(or) + 1.96 * se),
                  baseline_risk = 0.02)
  s <- .af_sum(d, "rd")
  expect_setequal(c(s$min_info_crude, s$max_info_crude), c("or_ci", "2x2"))
  expect_false(.af_has(s$flags_crude, .af_prec))
  # specificity: an RD whose SE is 3 times too small beside its table is still reported
  a <- 30; b <- 70; cc <- 20; dd <- 80
  t4 <- data.frame(study_id = "RD SE too small", n_cases_exp = a, n_controls_exp = b,
                   n_cases_nexp = cc, n_controls_nexp = dd, n_exp = 100, n_nexp = 100,
                   rd = -0.1, rd_se = round(sqrt(.3 * .7 / 100 + .2 * .8 / 100) / 3, 4))
  expect_match(.af_sum(t4, "rd")$flags_crude, "ratio 3.0 (threshold: 2)", fixed = TRUE)
})

test_that("E10 on md divides out the Welch / pooled-SD difference of the row", {
  # n 10 / 100, SD 3 / 1: the Welch SE of the means (0.954) is 2.23 times the pooled-SD SE
  # of a Student t interval of the same data (0.428), both correct
  n1 <- 10; n2 <- 100; s1 <- 3; s2 <- 1
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  se_pool <- sp * sqrt(1/n1 + 1/n2); tq <- qt(.975, n1 + n2 - 2)
  d <- data.frame(study_id = c("pooled t interval", "SE taken for SD"), n_exp = n1, n_nexp = n2,
                  mean_exp = 11, mean_nexp = 10, mean_sd_exp = s1, mean_sd_nexp = s2, md = 1,
                  md_ci_lo = c(round(1 - tq * se_pool, 3), 1 - 1.96 * 0.1),
                  md_ci_up = c(round(1 + tq * se_pool, 3), 1 + 1.96 * 0.1))
  f <- .af_sum(d, "md")$flags_crude
  expect_false(.af_has(f[1], .af_prec))
  # specificity: an interval built on an SE ten times too small is still reported (4.3 once
  # the Welch / pooled ratio is divided out). Re-pinned on 2026-11-07 (audit of that day,
  # mE-02): the ratio printed is the one compared, se_pool / 0.0989 = 0.428 / 0.0989 = 4.3
  # (the ratio of the two SEs shown, 9.6, was printed), and the message says what was set aside
  expect_match(f[2], paste0("SE = 0.954 (means_sd) vs 0.099 (md_ci), ratio 4.3 once the difference ",
                            "between a Welch and a pooled-SD standard error is set aside (threshold: 2)"),
               fixed = TRUE)
  expect_equal(round(se_pool / (2 * 1.96 * 0.1 / (2 * qt(0.975, n1 + n2 - 2))), 1), 4.3)
  # equal arms: Welch and pooled coincide, nothing divided out, an SE taken for an SD reported
  e <- data.frame(study_id = "md_se too small", n_exp = 60, n_nexp = 60, mean_exp = 52,
                  mean_nexp = 50, mean_sd_exp = 10, mean_sd_nexp = 10, md = 2, md_se = 0.4)
  expect_match(.af_sum(e, "md")$flags_crude, "ratio 4.6 (threshold: 2)", fixed = TRUE)
})

test_that("V40 reads the interval the CI checks leave, with the route's own rule", {
  d <- data.frame(study_id = paste0("a", 1:5), cronbach_alpha = 1,
                  cronbach_alpha_se = c(0.01, NA, NA, NA, NA),
                  cronbach_alpha_ci_lo = c(NA, 0.98, 0.95, 0.98, 0.99),
                  cronbach_alpha_ci_up = c(NA, 1.00, 0.98, 0.97, 0.99),
                  n_sample = 100, n_items = 10)
  s <- .af_sum(d, "alpha", alpha_to_es = "raw")
  enters <- "so this row enters the pool at 1"
  drops <- "drops out of the pool"
  # an interval the value lies outside (refused by V3), one inverted by one printed unit
  # (the route does not read an interval that does not bracket its estimate) and a
  # zero-width one: the row has no SE and is dropped, and V40 says so
  for (i in 3:5) {
    expect_true(is.na(s$es_crude[i]), info = paste("row", i))
    expect_false(.af_has(s$flags_crude[i], enters), info = paste("row", i))
    expect_true(.af_has(s$flags_crude[i], drops), info = paste("row", i))
  }
  # specificity: a reported SE, or an interval ending at 1, keeps the row in the pool
  for (i in 1:2) {
    expect_equal(as.numeric(s$es_crude[i]), 1, info = paste("row", i))
    expect_true(.af_has(s$flags_crude[i], enters), info = paste("row", i))
  }
})

test_that("V10 names a zero SD of the outcome or of the predictor", {
  d <- data.frame(study_id = c("sd_dv 0", "sd_iv 0", "ok"), beta_unstd = 2,
                  sd_dv = c(0, 4, 4), sd_iv = c(1, 0, 1), n_exp = 50, n_nexp = 50, n_sample = 100)
  iv <- .af_issues(d, "d")
  expect_match(iv[1], "[INVALID] Zero SD: 'sd_dv' = 0", fixed = TRUE)
  expect_match(iv[2], "[INVALID] Zero SD: 'sd_iv' = 0", fixed = TRUE)
  expect_identical(iv[3], "")
  s <- .af_sum(d, "d")
  expect_true(is.na(s$es_crude[1]))
  expect_match(s$flags_crude[1], "Zero SD: 'sd_dv' = 0", fixed = TRUE)
  expect_equal(as.numeric(s$es_crude[3]), 0.514, tolerance = 1e-3)
})

test_that("V66 reads only the rows whose entered measure the run can use", {
  d <- data.frame(study_id = c("prop out", "r out", "rd out"),
                  user_es_crude = c(0.88, 0.95, -0.2), user_ci_lo_crude = c(0.73, 0.85, -1.1),
                  user_ci_up_crude = c(1.04, 1.05, 0.4),
                  user_es_original_measure_crude = c("prop", "r", "rd"), n_sample = 100)
  msg <- "Reported CI bound outside the valid range"
  # measures the three rows cannot reach: nothing
  for (m in c("icc", "alpha", "md")) {
    expect_false(any(.af_has(.af_issues(d, m), msg)), info = m)
  }
  # under "or" the proportion is out of scope, the correlation and the risk difference not
  iv_or <- .af_issues(d, "or")
  expect_identical(.af_has(iv_or, msg), c(FALSE, TRUE, TRUE))
  # specificity: each row still flagged under a measure it reaches
  expect_match(.af_issues(d, "prop")[1], "valid range of a proportion", fixed = TRUE)
  expect_match(.af_issues(d, "z")[2], "valid range of a correlation", fixed = TRUE)
  expect_match(.af_issues(d, "nnt")[3], "valid range of a risk difference", fixed = TRUE)
  # a direct call without a measure reads every row, as before
  expect_true(all(.af_has(metaConvert:::.validate_input_data(
    suppressWarnings(metaConvert:::.check_data(d)), verbose = FALSE)$issues, msg)))
})
