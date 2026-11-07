# Audit of the diff d2d8d14..8b318e1 (2026-11-06), corrector P4 (Tier-1 input checks,
# .validate_input_data()). Every block FAILs or ERRORs on 8b318e1 and PASSes on the
# corrected tree (fix/run_test_tree.R pre|new).
skip_on_cran()

.p4_quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.p4_conv <- function(d, measure, ...) .p4_quiet(convert_df(d, measure = measure, verbose = FALSE, ...))
.p4_iv <- function(d, measure, ...) attr(.p4_conv(d, measure, ...), "input_validation")
.p4_sum <- function(d, measure, ...) .p4_quiet(summary(.p4_conv(d, measure, ...), flags = TRUE))
.p4_vid <- function(d, ...) .p4_quiet(.validate_input_data(d, verbose = FALSE, ...))$issues

test_that("nB-03 / nD-13 / nB-01: a user value outside the range of its type is [INVALID] at Tier 1", {
  # a risk difference of 15 (typed as a percentage): RD is a difference of two proportions
  rd <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "rd",
                   user_es_crude = c(15, .1), user_se_crude = c(5, .05))
  s <- .p4_sum(rd, "rd")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.1)
  expect_match(s$flags_crude[1], paste0("[INVALID] Out-of-range risk difference: 'user_es_crude' = 15 ",
                                        "entered as 'rd' (valid: [-1, 1]), set to missing"), fixed = TRUE)
  expect_false(grepl("Out-of-range", s$flags_crude[2]))
  # a correlation of 1.2 under r, a partial correlation of 1.2 under zp
  r <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "r",
                  user_es_crude = c(1.2, .3), user_se_crude = .1, n_sample = 50)
  expect_match(.p4_iv(r, "r")[1], "Out-of-range correlation: 'user_es_crude' = 1.2 entered as 'r' (valid: [-1, 1])",
               fixed = TRUE)
  rp <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "rp",
                   user_es_crude = c(1.2, .3), user_se_crude = .1)
  expect_match(.p4_iv(rp, "zp")[1], "Out-of-range partial correlation: 'user_es_crude' = 1.2", fixed = TRUE)
  # nB-01: an NNT of 1/15 (|NNT| < 1 is |RD| > 1) leaves a pool of NNTs, and is named
  nn <- data.frame(study_id = paste0("s", 1:4), user_es_original_measure_crude = "nnt",
                   user_es_crude = c(8, 12, 10, 1 / 15), user_se_crude = c(4, 6, 5, 5 / 225))
  s <- .p4_sum(nn, "nnt")
  expect_equal(s$es_crude[1:3], c(8, 12, 10))
  expect_true(is.na(s$es_crude[4]))
  expect_match(s$flags_crude[4], "[INVALID] Out-of-range number needed to treat: 'user_es_crude'", fixed = TRUE)
  expect_match(s$flags_crude[4], "(valid: <= -1 or >= 1), set to missing", fixed = TRUE)
  # a proportion of 1.2 with its interval: the interval goes with the value (the user route
  # reads an estimate from an interval alone), so the row gives no estimate
  pr <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "prop",
                   user_es_crude = c(1.2, .3), user_ci_lo_crude = c(1.08, .2),
                   user_ci_up_crude = c(1.32, .4), n_sample = 50)
  s <- .p4_sum(pr, "prop")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.3)
  expect_match(s$flags_crude[1], "'user_es_crude' = 1.2 entered as 'prop' (valid: [0, 1]), set to missing with its interval",
               fixed = TRUE)
  # an alpha above 1 under the raw scale (where the user value is passed through)
  al <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "alpha",
                   user_es_crude = c(1.1, .8), user_se_crude = c(.02, .03))
  s <- .p4_sum(al, "alpha", alpha_to_es = "raw")
  expect_true(is.na(s$es_crude[1]))
  expect_match(s$flags_crude[1], "Out-of-range alpha coefficient: 'user_es_crude' = 1.1 entered as 'alpha' (valid: <= 1)",
               fixed = TRUE)
  # correct_inputs = FALSE: named and kept in the data, but the user route refuses a value
  # outside the range of its measure (audit 2026-11-07, mD-01 / mD-02, route side), so the
  # proportion of 1.2 is no longer pooled at its value
  s <- .p4_sum(pr, "prop", correct_inputs = FALSE)
  expect_true(is.na(s$es_crude[1]))
  expect_match(s$flags_crude[1], "[INVALID] Out-of-range proportion: 'user_es_crude' = 1.2 entered as 'prop' (valid: [0, 1])",
               fixed = TRUE)
  expect_false(grepl("set to missing", s$flags_crude[1], fixed = TRUE))
  # the adjusted scope and its routing
  adj <- data.frame(study_id = c("a", "b"), user_es_original_measure_adj = "rd",
                    user_es_adj = c(15, .1), user_se_adj = c(5, .05))
  s <- .p4_sum(adj, "rd")
  expect_match(s$flags_adjusted[1], "Out-of-range risk difference: 'user_es_adj' = 15", fixed = TRUE)
  expect_false(grepl("Out-of-range", s$flags_crude[1]))
  # inside the range, nothing (an NNT of -1 and of 1, an r of -1 is V64's)
  ok <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "nnt",
                   user_es_crude = c(-1, 1), user_se_crude = c(.1, .1))
  expect_false(any(grepl("Out-of-range", .p4_iv(ok, "nnt"))))
})

test_that("nD-05: a partial correlation of +-1 entered by the user is named as a perfect correlation", {
  d <- data.frame(study = c("a", "b"), user_es_crude = c(1, 0.3), user_se_crude = c(0.05, 0.1),
                  user_es_original_measure_crude = "rp", n_sample = 40)
  s <- .p4_sum(d, "rp")
  expect_true(is.na(s$es_crude[1]))
  expect_match(s$flags_crude[1], "[INVALID] Perfect correlation: 'user_es_crude' = 1 (entered as 'rp')", fixed = TRUE)
  # a zp whose tanh is 1 to machine precision, and an rp of -1 analysed as zp
  z <- data.frame(study = c("a", "b"), user_es_crude = c(20, 0.3), user_se_crude = c(0.05, 0.1),
                  user_es_original_measure_crude = "zp", n_sample = 40)
  expect_match(.p4_iv(z, "zp")[1], "Perfect correlation: 'user_es_crude' = 20 (entered as 'zp')", fixed = TRUE)
  d$user_es_crude[1] <- -1
  expect_match(.p4_iv(d, "zp")[1], "Perfect correlation: 'user_es_crude' = -1 (entered as 'rp')", fixed = TRUE)
  expect_false(grepl("Perfect correlation", .p4_iv(d, "zp")[2]))
})

test_that("nD-04: the interval of a partial correlation analysed as zp is read by V66", {
  d <- data.frame(study = "a", user_es_crude = 0.90, user_ci_lo_crude = 0.78, user_ci_up_crude = 1.02,
                  user_es_original_measure_crude = "rp", n_sample = 40)
  expect_match(.p4_iv(d, "zp"), "valid range of a partial correlation: 'user_ci_up_crude' = 1.02", fixed = TRUE)
  # data kept: z = atanh(0.9), SE = half-width / 1.96 / (1 - 0.9^2)
  s <- .p4_sum(d, "zp")
  expect_equal(s$es_crude, atanh(0.9), tolerance = 1e-8)
  expect_equal(s$se_crude, (1.02 - 0.78) / (2 * qnorm(.975)) / (1 - 0.81), tolerance = 1e-8)
})

test_that("nD-01 / nD-02: a value printed as an integer has a rounding pad of 0.5 in V67 (c) and V29", {
  # every two-point sample at the ends of [0, 100], n 10 to 40, mean and SD printed as
  # integers: the SD attains the largest one its mean allows, and the ratio (max - min) / SD
  # lies within the David-Hartley-Pearson bounds, so nothing is impossible
  rows <- do.call(rbind, lapply(10:40, function(n) do.call(rbind, lapply(seq_len(n - 1), function(k) {
    v <- c(rep(100, k), rep(0, n - k))
    data.frame(score_min_possible = 0, score_max_possible = 100, min_exp = 0, max_exp = 100,
               mean_exp = round(mean(v)), mean_sd_exp = round(sd(v)), n_exp = n)
  }))))
  iv <- .p4_vid(rows, measure = "md")
  expect_equal(sum(grepl("largest possible SD", iv, fixed = TRUE)), 0)
  expect_equal(sum(grepl("arithmetically impossible", iv, fixed = TRUE)), 0)
  # the two cases of the findings: one at 100 and nine at 0 (SD 31.62, printed 32), five at 0
  # and five at 100 (SD 52.70, printed 53)
  expect_equal(sd(c(100, rep(0, 9))), sqrt(90 * 10 * 10 / 9))
  expect_equal(.p4_vid(data.frame(score_min_possible = 0, score_max_possible = 100, mean_exp = 10,
                                  mean_sd_exp = 32, n_exp = 10), measure = "md"), "")
  expect_equal(.p4_vid(data.frame(min_exp = 0, max_exp = 100, mean_exp = 50, mean_sd_exp = 53,
                                  n_exp = 10), measure = "md"), "")
  # one unit further is still impossible: SD 33 - 0.5 = 32.5 above sqrt(89.5 x 10.5 x 10 / 9) =
  # 32.31, and (100 + 1) / (55 - 0.5) = 1.853 below sqrt(10 x 9 / 25) = 1.897
  expect_match(.p4_vid(data.frame(score_min_possible = 0, score_max_possible = 100, mean_exp = 10,
                                  mean_sd_exp = 33, n_exp = 10), measure = "md"),
               "largest possible SD is 32.3", fixed = TRUE)
  expect_match(.p4_vid(data.frame(min_exp = 0, max_exp = 100, mean_exp = 50, mean_sd_exp = 55,
                                  n_exp = 10), measure = "md"), "arithmetically impossible", fixed = TRUE)
})

test_that("nD-07: V44, V21 and V18 print the threshold with its own decimals", {
  d44 <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 12.044,
                    item_min = 1, item_max = 3)
  # position (12.044 / 10 - 1) / 2 = 0.1022, below a severe threshold of 0.1025
  iv <- .p4_iv(d44, "alpha", flag_options = list(floor_position_severe = 0.1025))
  expect_false(grepl("of 0.10, below 0.10", iv, fixed = TRUE))
  expect_match(iv, "of 0.1022, below 0.1025)", fixed = TRUE)
  # the defaults print as before
  expect_match(.p4_iv(d44, "alpha"), "of 0.10, below 0.20)", fixed = TRUE)
  # measure = "sem": the threshold is floor_position_severe / 2, 0.075 for 0.15
  dsem <- data.frame(study = "s", scale_sd = 10, cronbach_alpha = 0.85, n_sample = 200, n_items = 10,
                     scale_mean = 12.96, item_min = 1, item_max = 5)
  iv <- .p4_iv(dsem, "sem", flag_options = list(floor_position_severe = 0.15))
  expect_false(grepl("0.07, below 0.07", iv, fixed = TRUE))
  expect_match(iv, "of 0.074, below 0.075)", fixed = TRUE)
  # V21: |10.3062 - 10| / 1 = 0.3062 above 0.3051
  d21 <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_exp = 10.3062, mean_pre_nexp = 10,
                    mean_pre_sd_exp = 1, mean_pre_sd_nexp = 1)
  iv <- .p4_vid(d21, baseline_imbalance_max = 0.3051)
  expect_false(grepl("0.31 (above 0.31)", iv, fixed = TRUE))
  expect_match(iv, "= 0.3062 (above 0.3051)", fixed = TRUE)
  # V18 (the same defect at its default threshold): 6.98 / 10 = 0.698 below 0.70
  d18 <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_sd_exp = 6.98, mean_pre_sd_nexp = 6.98,
                    mean_sd_exp = 10, mean_sd_nexp = 10)
  iv <- .p4_vid(d18)
  expect_false(grepl("= 0.70 (below 0.70)", iv, fixed = TRUE))
  expect_match(iv, "SD_baseline / SD_endpoint = 0.698 (below 0.70)", fixed = TRUE)
})

test_that("nD-08 (Q2 = B): a stated scale_metric decides the position, the score range serves a sum score", {
  # alpha 0.85, 10 items on 1-5, an item mean of 2.1, the range of the sum [10, 50]:
  # position (2.1 - 1) / 4 = 0.275, below 0.28
  d <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 2.1,
                  scale_metric = "item_mean", item_min = 1, item_max = 5, score_min_possible = 10,
                  score_max_possible = 50, mean_exp = 21, mean_nexp = 28)
  iv <- .p4_iv(d, "alpha")
  expect_false(grepl("[INVALID]", iv, fixed = TRUE))
  expect_match(iv, "[INFO] Floor effect in the response distribution ('scale_mean' implies a standardised distance to the nearer endpoint of 0.275, below 0.28)",
               fixed = TRUE)
  expect_match(iv, "[UNUSUAL] Possible score range and scale_metric disagree: 'score_min_possible' = 10, 'score_max_possible' = 50 is the range of the sum of the 10 items",
               fixed = TRUE)
  # a 0-100 metric: the position is scale_mean / 100 = 0.15, not (15 - 0) / 50 = 0.30
  d100 <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 15,
                     scale_metric = "0-100", score_min_possible = 0, score_max_possible = 50)
  expect_match(.p4_iv(d100, "alpha"), "[UNUSUAL] Floor effect", fixed = TRUE)
  expect_match(.p4_iv(d100, "alpha"), "endpoint of 0.15, below 0.20)", fixed = TRUE)
  # a sum score (blank metric) still reads the range: (21 - 10) / 40 = 0.275
  dsum <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 21,
                     score_min_possible = 10, score_max_possible = 50)
  expect_match(.p4_iv(dsum, "alpha"), "endpoint of 0.275, below 0.28)", fixed = TRUE)
  expect_false(grepl("scale_metric disagree", .p4_iv(dsum, "alpha"), fixed = TRUE))
})

test_that("nD-09 (Q3 = B): an NNT interval printed as integers keeps the rounding pad of an integer", {
  # the NNT intervals of audit script D/12: the exact inverses of symmetric risk-difference
  # intervals, printed as integers
  set.seed(12)
  k <- 2000
  rd <- runif(k, 0.05, 0.4)
  se <- rd / runif(k, 2.2, 6)
  lo <- rd - 1.96 * se; up <- rd + 1.96 * se
  d <- data.frame(study = paste0("s", 1:k), user_es_crude = round(1 / rd), user_ci_lo_crude = round(1 / up),
                  user_ci_up_crude = round(1 / lo), user_es_original_measure_crude = "nnt")
  d <- d[d$user_ci_lo_crude >= 1 & d$user_ci_lo_crude < d$user_es_crude & d$user_es_crude < d$user_ci_up_crude, ]
  expect_equal(nrow(d), 1988)
  iv <- .p4_vid(d, measure = "nnt")
  expect_equal(sum(grepl("Asymmetric CI", iv, fixed = TRUE)), 0)
  # elsewhere the floor of two decimals stays: the same intervals printed to one decimal
  d1 <- data.frame(study = paste0("s", 1:k), user_es_crude = round(1 / rd, 1),
                   user_ci_lo_crude = round(1 / up, 1), user_ci_up_crude = round(1 / lo, 1),
                   user_es_original_measure_crude = "nnt")
  expect_gt(sum(grepl("Asymmetric CI", .p4_vid(d1, measure = "nnt"), fixed = TRUE)), 0)
  # and an interval that is asymmetric on the risk-difference scale beyond any rounding is
  # still noted: NNT 10 [9, 100] is RD 0.10 [0.01, 0.11]
  dd <- data.frame(user_es_crude = 10, user_ci_lo_crude = 9, user_ci_up_crude = 100,
                   user_es_original_measure_crude = "nnt")
  expect_match(.p4_vid(dd, measure = "nnt"), "Asymmetric CI for 'user_es_crude'", fixed = TRUE)
})

test_that("nD-03: V46 reads the standard error from the route, so an interval the route cannot read is named", {
  # an upper bound of 1.00 has no Bonett transform (ln 0), and the closed form needs n_sample
  a <- data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89,
                  cronbach_alpha_ci_up = 1.00, n_items = 5)
  iv <- .p4_iv(a, "alpha")
  expect_match(iv, "[INFO] 'cronbach_alpha' reported with a confidence interval that the bonett analysis scale cannot read",
               fixed = TRUE)
  expect_match(iv, "cannot be computed for this row because 'n_sample' is missing", fixed = TRUE)
  # one bound only (the arbitration's case), ICC and omega
  expect_match(.p4_iv(data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89, n_items = 5),
                      "alpha"), "with one confidence bound only", fixed = TRUE)
  expect_match(.p4_iv(data.frame(study = "a", icc = 0.95, icc_ci_lo = 0.89, icc_ci_up = 1, n_measurements = 2),
                      "icc"), "[INFO] 'icc' reported with a confidence interval that the bonett analysis scale cannot read",
               fixed = TRUE)
  expect_match(.p4_iv(data.frame(study = "a", omega = 0.95, omega_ci_lo = 0.89, omega_ci_up = 1, n_items = 5),
                      "omega"), "[INFO] 'omega' reported with a confidence interval that the bonett analysis scale cannot read",
               fixed = TRUE)
  # an interval the route reads is the study's standard error: nothing to say
  ok <- data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89,
                   cronbach_alpha_ci_up = 0.99, n_items = 5)
  expect_equal(.p4_iv(ok, "alpha"), "")
  # on the raw scale the bound of 1 is read
  expect_equal(.p4_iv(a, "alpha", alpha_to_es = "raw"), "")
})

test_that("nD-11: under measure = 'sem' a negative reliability is told that the SD route gives no SEM", {
  d <- data.frame(study = c("icc_neg", "alpha_neg"), scale_sd = 10, n_sample = 50, icc = c(-0.2, NA),
                  n_measurements = c(2, NA), cronbach_alpha = c(NA, -0.2), n_items = c(NA, 10))
  iv <- .p4_iv(d, "sem")
  expect_match(iv[1], "[UNUSUAL] Negative ICC: 'icc' = -0.2. SD x sqrt(1 - ICC) needs a reliability between 0 and 1, so the sd_icc route gives no SEM for this row and it drops out of the pool",
               fixed = TRUE)
  expect_match(iv[2], "so the sd_alpha route gives no SEM for this row and it drops out of the pool", fixed = TRUE)
  expect_false(grepl("Mathematically possible", iv[2], fixed = TRUE))
  # a reported SEM beside it: the row is pooled through it
  d2 <- d; d2$sem <- c(4, 4)
  expect_false(grepl("drops out of the pool", .p4_iv(d2, "sem")[1], fixed = TRUE))
  # outside "sem" the message is unchanged
  expect_match(.p4_iv(d[2, ], "alpha"), "Mathematically possible", fixed = TRUE)
})

test_that("nD-12: an item range entered inverted or empty is named like the score range", {
  d <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 12,
                  item_min = 5, item_max = 1)
  r <- .p4_quiet(.validate_input_data(d, measure = "alpha", verbose = FALSE))
  expect_match(r$issues, "[INVALID] Item score range empty or inverted: 'item_min' = 5, 'item_max' = 1, both set to missing",
               fixed = TRUE)
  expect_true(is.na(r$data$item_min) && is.na(r$data$item_max))
  r0 <- .p4_quiet(.validate_input_data(d, measure = "alpha", verbose = FALSE, correct_inputs = FALSE))
  expect_match(r0$issues, "'item_min' = 5, 'item_max' = 1", fixed = TRUE)
  expect_equal(r0$data$item_min, 5)
  # one response category, where the categories give the item range
  d1 <- data.frame(study = "s", cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 12,
                   item_min = 1, n_response_categories = 1)
  expect_match(.p4_vid(d1, measure = "alpha"), "[INVALID] 'n_response_categories' = 1: an item needs at least two response categories",
               fixed = TRUE)
  # in the right order the floor note is there, position (1.2 - 1) / 4 = 0.05
  d$item_min <- 1; d$item_max <- 5
  expect_match(.p4_vid(d, measure = "alpha"), "endpoint of 0.05, below 0.20)", fixed = TRUE)
})

test_that("nD-10 (P1 handoff): a group whose two 2x2 cells are 0 is named", {
  d <- data.frame(study = "a", n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 5, n_controls_nexp = 45)
  res <- .p4_conv(d, "or")
  expect_match(attr(res, "input_validation"), "[INVALID] Empty group: 'n_cases_exp' = 0 and 'n_controls_exp' = 0",
               fixed = TRUE)
  expect_true(is.na(.p4_quiet(summary(res))$es_crude))
  # an entered size of 0 is V52's, not this message
  d$n_exp <- 0
  iv <- .p4_iv(d, "or")
  expect_match(iv, "Zero sample size: 'n_exp' = 0", fixed = TRUE)
  expect_false(grepl("Empty group", iv, fixed = TRUE))
})

test_that("nC-01 (P1 / P3 handoffs): V49 says that a two-way model label with average measures is read", {
  d <- data.frame(study = "a", icc = 0.9, n_sample = 100, n_measurements = 3,
                  icc_type = "Two-Way Random, Average Measures")
  iv <- .p4_iv(d, "icc")
  expect_match(iv, paste0("[UNUSUAL] Incomplete 'icc_type' value 'Two-Way Random, Average Measures' - it is read ",
                          "as an absolute-agreement ICC (the default definition) of average measures."), fixed = TRUE)
  expect_match(iv, "not the definition", fixed = TRUE)
  expect_false(grepl("treated as the default single-measures", iv, fixed = TRUE))
  # a model named alone is still unread
  d$icc_type <- "two-way mixed"
  expect_match(.p4_iv(d, "icc"), "[UNUSUAL] Unrecognised 'icc_type' value 'two-way mixed' - it is treated as the default single-measures agreement ICC.",
               fixed = TRUE)
})

test_that("nD-01 / nD-02 (V28): a mean printed as an integer has a rounding pad of 0.5 against its range", {
  # a mean printed 10 lies in [9.5, 10.5), a minimum printed 10.3 in [10.25, 10.35): a mean
  # of 10.4 fits both
  d <- data.frame(mean_exp = 10, min_exp = 10.3, max_exp = 20)
  expect_false(grepl("Mean outside its reported range", .p4_vid(d), fixed = TRUE))
  # beyond the rounding of both it stays [INVALID]: 10 + 0.5 < 11.5 - 0.05
  d$min_exp <- 11.5
  expect_match(.p4_vid(d), "[INVALID] Mean outside its reported range for 'exp': mean = 10 not in [min = 11.5, max = 20]",
               fixed = TRUE)
})

test_that("nD-03 (n_sample): a reported interval the route does not read, replaced by the closed form, is named", {
  # alpha 0.95 [0.89, 1.00], n 80, k 5: the bound of 1 has no Bonett transform, and the row is
  # pooled with the closed-form SE sqrt(2k / ((k - 1)(n - 2))) = sqrt(10 / (4 x 78))
  a <- data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89,
                  cronbach_alpha_ci_up = 1.00, n_items = 5, n_sample = 80)
  s <- .p4_sum(a, "alpha")
  expect_equal(s$se_crude, sqrt(10 / (4 * 78)), tolerance = 1e-8)
  expect_match(s$flags_crude, paste0("[INFO] 'cronbach_alpha' reported with a confidence interval that the bonett ",
                                     "analysis scale cannot read (a bound of 1 has no transform there): the reported ",
                                     "interval is not used, and the standard error comes from the closed-form alpha variance"),
               fixed = TRUE)
  # one bound only, the ICC (consistency) and omega under omega_se_source = 'closed_form'
  a1 <- data.frame(study = "a", cronbach_alpha = 0.95, cronbach_alpha_ci_lo = 0.89, n_items = 5, n_sample = 80)
  expect_match(.p4_iv(a1, "alpha"), "with one confidence bound only, which gives no standard error: the reported interval is not used",
               fixed = TRUE)
  ic <- data.frame(study = "a", icc = 0.95, icc_ci_lo = 0.89, icc_ci_up = 1, n_measurements = 2, n_sample = 50,
                   icc_type = "consistency")
  expect_match(.p4_iv(ic, "icc"), "[INFO] 'icc' reported with a confidence interval that the bonett analysis scale cannot read",
               fixed = TRUE)
  om <- data.frame(study = "a", omega = 0.95, omega_ci_lo = 0.89, omega_ci_up = 1, n_items = 5, n_sample = 80)
  expect_match(.p4_iv(om, "omega", omega_se_source = "closed_form"),
               "the standard error comes from the closed-form omega (alpha's formula) variance", fixed = TRUE)
  # a readable interval is the study's: nothing to say
  ok <- a; ok$cronbach_alpha_ci_up <- 0.99
  expect_false(grepl("is not used", .p4_iv(ok, "alpha"), fixed = TRUE))
  # an agreement ICC under icc_agreement_se = 'drop' has no closed form: not this message
  ic$icc_type <- "agreement"
  expect_false(grepl("is not used", .p4_iv(ic, "icc", icc_agreement_se = "drop"), fixed = TRUE))
})
