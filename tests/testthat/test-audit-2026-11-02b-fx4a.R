## Audit of 2026-11-02 (second round), Tier-1 input checks (corrector FX4a): E-01 to E-21
## (E-04 and E-15 excepted), B-01, B-03, C-12, A-02, E-14 / H-03, D-12, MAIN-03 and the
## handoffs of FX2 (the user label read as the route reads it) and FX3 (V49 for a model
## named without its definition, V43 under fisher_tf). Every block fails on d2d8d14
## (audit/2026-11-02-audit/fix/FX4a/proof_pre.txt). Expected values are computed here by
## hand (Bonett's closed form, the bounds of phi by enumeration of every integer table).

skip_on_cran()

.q4 <- function(expr) suppressMessages(suppressWarnings(expr))
.iv4 <- function(d, measure, ...) {
  attr(.q4(convert_df(d, measure = measure, verbose = FALSE, ...)), "input_validation")
}
.sm4 <- function(d, measure, ...) {
  .q4(summary(.q4(convert_df(d, measure = measure, verbose = FALSE, ...)), flags = TRUE))
}
.has4 <- function(x, p) grepl(p, x, fixed = TRUE)

test_that("E-01: V40 and V25 read alpha and omega only in the runs that read them", {
  d <- data.frame(study_id = c("A", "B"), cronbach_alpha = c(1, 0.85), n_items = 6,
                  omega = c(1, 0.86), icc = c(0.80, 0.75), n_measurements = 2,
                  n_sample = c(120, 90))
  iv <- .iv4(d, "icc")
  expect_false(.has4(iv[1], "'cronbach_alpha' = 1 exactly"))
  expect_false(.has4(iv[1], "'omega' = 1 exactly"))
  s <- .sm4(d, "icc")
  # the ICC row is pooled: ln(1 - 0.8), sqrt(2 (1 + 0.8)^2 / (2 x 1 x 119))
  expect_equal(s$es_crude[1], log(0.2), tolerance = 1e-10)
  expect_equal(s$se_crude[1], sqrt(2 * 1.8^2 / (2 * 1 * 119)), tolerance = 1e-10)
  expect_false(.has4(s$flags_crude[1], "drops out of the pool"))
  # still named under their own measure
  expect_true(.has4(.iv4(d, "alpha")[1], "'cronbach_alpha' = 1 exactly"))
  expect_true(.has4(.iv4(d, "omega")[1], "'omega' = 1 exactly"))
  # under "sem" only where SD x sqrt(1 - rho) reads it, and said in those terms
  expect_false(.has4(.iv4(d, "sem")[1], "= 1 exactly"))
  ivs <- .iv4(cbind(d, scale_sd = 10), "sem")
  expect_true(.has4(ivs[1], "'cronbach_alpha' = 1 exactly. SD x sqrt(1 - alpha) is then 0"))
  expect_false(.has4(ivs[1], "bonett transform"))
  # V25: a negative alpha is not described in an ICC run
  dn <- data.frame(study_id = c("A", "B"), cronbach_alpha = c(-0.2, 0.85), n_items = 6,
                   icc = c(0.80, 0.75), n_measurements = 2, n_sample = 100)
  expect_false(.has4(.iv4(dn, "icc")[1], "Negative alpha"))
  expect_true(.has4(.iv4(dn, "alpha")[1], "Negative alpha"))
})

test_that("E-02 / E-07: V50 says what the route does with the row, after the CI checks", {
  # a count below its minimum beside a reported SE: the row is pooled, se = 0.02 / (1 - 0.8)
  d <- data.frame(study_id = c("A", "B"), cronbach_alpha = c(0.80, 0.85),
                  cronbach_alpha_se = c(0.02, NA), n_items = c(1, 10), n_sample = c(200, 150))
  iv <- .iv4(d, "alpha")
  expect_true(.has4(iv[1], "[INVALID] 'n_items' = 1"))
  expect_false(.has4(iv[1], "drops out of the pool"))
  expect_true(.has4(iv[1], "pooled with the standard error the study reports"))
  s <- .sm4(d, "alpha")
  expect_equal(s$se_crude[1], 0.02 / 0.2, tolerance = 1e-10)
  # the ICC: a usable interval rescues the row, its absence does not
  di <- data.frame(study_id = c("A", "B"), icc = c(0.70, 0.8), icc_ci_lo = c(0.60, NA),
                   icc_ci_up = c(0.78, NA), n_measurements = 1, n_sample = 80)
  ivi <- .iv4(di, "icc")
  expect_false(.has4(ivi[1], "drops out of the pool"))
  expect_true(.has4(ivi[2], "drops out of the pool"))
  # E-07: an interval V63 or V3 refuses leaves the row without an SE at n = 2
  d7 <- data.frame(study_id = c("A", "B", "C"), cronbach_alpha = c(0.80, 0.80, 0.85),
                   cronbach_alpha_ci_lo = c(0.80, 0.85, NA), cronbach_alpha_ci_up = c(0.80, 0.95, NA),
                   n_items = 10, n_sample = 2)
  iv7 <- .iv4(d7, "alpha")
  for (i in 1:3) {
    expect_true(.has4(iv7[i], "'n_sample' = 2: the closed-form alpha variance needs n >= 3"),
                info = paste("row", i))
  }
  expect_true(all(is.na(.sm4(d7, "alpha")$es_crude)))
})

test_that("E-03: V49 labels through .group_label(), V66 and V65 (a) are routed by their column", {
  # (a) a '; ' in an unread label does not split the message
  da <- data.frame(study_id = c("A", "B"), icc = c(0.7, 0.8), n_measurements = 2,
                   n_sample = c(50, 60), icc_type = c("two raters; unclear", "agreement"))
  f <- strsplit(.sm4(da, "icc")$flags_crude[1], "; ", fixed = TRUE)[[1]]
  expect_true(all(grepl("^\\[", f)))
  expect_true(any(.has4(f, "'two raters, unclear'")))
  # (b) V66 on an adjusted bound is routed to the adjusted scope
  msg <- .validate_input_data(data.frame(user_es_adj = 0.9, user_ci_lo_adj = 0.6,
                                         user_ci_up_adj = 1.2, user_es_original_measure_adj = "alpha"),
                              verbose = FALSE)$issues[1]
  expect_true(.has4(msg, "Reported CI bound outside the valid range"))
  expect_true(.v_flag_matches_scope(msg, "_adjusted"))
  expect_false(.v_flag_matches_scope(msg, "_crude"))
  # ... and is not raised on a scope the measure does not read
  da2 <- data.frame(study_id = "A", user_es_adj = 0.9, user_ci_lo_adj = 0.6, user_ci_up_adj = 1.2,
                    user_es_original_measure_adj = "alpha", cronbach_alpha = 0.8, n_items = 10,
                    n_sample = 100)
  expect_false(.has4(.iv4(da2, "alpha")[1], "Reported CI bound outside"))
  # (c) V65 (a) without study_id stays in the crude scope
  dc <- data.frame(n_cases_exp = c(12, 12, 5), n_cases_nexp = c(20, 20, 9),
                   n_exp = c(50, 50, 40), n_nexp = c(52, 52, 41))
  sc <- .sm4(dc, "or")
  expect_true(.has4(sc$flags_crude[1], "Identical 2x2"))
  expect_false(.has4(sc$flags_adjusted[1], "Identical 2x2"))
})

test_that("E-05: V4 prices rounding at the triplet's precision, and an NNT pad on 1/x", {
  v4 <- function(es, lo, up, m, a = 50) {
    .validate_input_data(data.frame(user_es_crude = es, user_ci_lo_crude = lo,
                                    user_ci_up_crude = up, user_es_original_measure_crude = m),
                         max_asymmetry = a, verbose = FALSE)$issues[1]
  }
  # RD 0.10 [0.02, 0.30]: (0.20 - 0.08) / 0.14 = 86% asymmetry, rounding at 2 dp explains
  # 2 x 3 x 0.005 / 0.14 = 21%, so the threshold is 50%
  expect_true(.has4(v4(0.10, 0.02, 0.30, "rd"), "Asymmetric CI"))
  expect_true(.has4(v4(0.11, 0.03, 0.31, "rd"), "Asymmetric CI"))
  # NNT 10 [3, 100] read as RD 0.1 [0.01, 0.333]: 89% asymmetry
  rd <- c(1 / 10, 1 / 100, 1 / 3)
  asym <- abs((rd[3] - rd[1]) - (rd[1] - rd[2])) / (((rd[1] - rd[2]) + (rd[3] - rd[1])) / 2) * 100
  expect_gt(asym, 50)
  expect_true(.has4(v4(10, 3, 100, "nnt"), "Asymmetric CI"))
  # a symmetric RD interval stays silent
  expect_false(.has4(v4(0.10, 0.05, 0.15, "rd", a = 10), "Asymmetric CI"))
})

test_that("E-06: V58 prints no NA for a row without a sample size", {
  d <- data.frame(study_id = c("P1", "P2", "P3"), cohort_id = c("C1", "C1", "C2"),
                  cronbach_alpha = c(0.80, 0.82, 0.85), cronbach_alpha_se = 0.02, n_items = 10,
                  n_sample = c(NA, 200, 150))
  iv <- .iv4(d, "alpha")
  expect_true(.has4(iv[1], "Same sample in two papers"))
  expect_false(.has4(iv[1], "= NA"))
  expect_true(.has4(iv[1], "'n_sample' not reported"))
})

test_that("E-08 / Q9: a lone-arm SD tie with fewer than 3 significant digits is [INFO]", {
  v <- .validate_input_data(data.frame(
    mean_pre_sd_exp = c(0.85, 1.05, 0.85, 0.85), mean_sd_exp = c(0.85, 1.05, 0.85, 0.85),
    mean_pre_sd_nexp = c(1, 1, 0.92, 1), mean_sd_nexp = c(1.1, 1.1, 0.92, 1.1),
    # row 4 repeats a mean of 3 significant digits: since the maintainer's answer of 2026-11-13
    # (question 2 of F3) an integer mean repeating (5 -> 5) no longer strengthens the tie (re-pinned)
    mean_pre_exp = c(5, 5, 5, 5.12), mean_exp = c(4, 4, 4, 5.12)), verbose = FALSE)$issues
  # 0.85: 2 significant digits, one arm
  expect_true(startsWith(v[1], "[INFO] Baseline SD repeated in the endpoint slot"))
  expect_false(.has4(v[1], "[UNUSUAL]"))
  # 1.05: 3 significant digits on one arm, a note since the maintainer's QH3 = A (broad audit of
  # 59f8bb0, hC-06, 2026-11-22, re-pinned: a tie on one arm needs 4 significant digits for the alarm)
  expect_true(startsWith(v[2], "[INFO] Baseline SD repeated in the endpoint slot"))
  # both arms, 2 significant digits each, the exposed arm's mean moving: [INFO] too since the
  # maintainer's QI = A (audit 2026-11-07b, kM-11, re-pinned; it was [UNUSUAL] under Q9)
  expect_true(startsWith(v[3], "[INFO] Baseline SD repeated in the endpoint slot"))
  # the same arm's mean repeated too: re-pinned on 2026-11-16 (QJ12 of the audit of the diff
  # 0e78fae..0222fd2, jB-06), a repeated mean strengthens the tie only when the SD of its arm is
  # 100 printing units of the mean or more, and 0.85 is 85 units of 0.01, so the tie stays a note
  expect_true(startsWith(v[4], "[INFO] Baseline SD repeated in the endpoint slot"))
})

test_that("E-09: an ICC at -1/(k-1) is named with what happens to the row", {
  # closed form at rho = -1/(k - 1): sqrt(2 (1 + (k - 1) rho)^2 / (k (k - 1)(n - 1))) = 0
  expect_equal(sqrt(2 * (1 + 2 * (-0.5))^2 / (3 * 2 * 49)), 0)
  d <- data.frame(study_id = c("A", "B", "C"), icc = c(-0.5, 0.8, 0.7), n_measurements = 3,
                  n_sample = 50, icc_type = "consistency")
  s <- .sm4(d, "icc")
  expect_true(is.na(s$se_crude[1]))
  expect_true(.has4(s$flags_crude[1], "at the lower bound -1/(k-1) = -0.5"))
  expect_true(.has4(s$flags_crude[1], "drops out of the pool"))
  expect_false(.has4(s$flags_crude[1], "Mathematically possible"))
  # a reported SE keeps it: 0.05 / (1 - (-0.5))
  s2 <- .sm4(cbind(d, icc_se = c(0.05, NA, NA)), "icc")
  expect_equal(s2$se_crude[1], 0.05 / 1.5, tolerance = 1e-10)
  expect_true(.has4(s2$flags_crude[1], "pooled with the standard error the study reports"))
  # k = 2: -1 is the bound, blank type (agreement) too
  d2 <- data.frame(study_id = c("A", "B"), icc = c(-1, 0.8), n_measurements = 2, n_sample = 50)
  expect_true(.has4(.iv4(d2, "icc")[1], "at the lower bound -1/(k-1) = -1"))
})

test_that("E-10: a pre-post correlation of +-1 is named, set to missing and replaced by the default", {
  d <- data.frame(study_id = c("A", "B", "C"), n_exp = 30, mean_pre_exp = 10, mean_pre_sd_exp = 2,
                  mean_exp = c(8, 8, 8.5), mean_sd_exp = 2.1, r_pre_post_exp = c(1, -1, 0.8))
  iv <- .iv4(d, "dw")
  expect_true(.has4(iv[1], "[INVALID] Perfect correlation: 'r_pre_post_exp' = 1"))
  expect_true(.has4(iv[2], "[INVALID] Perfect correlation: 'r_pre_post_exp' = -1"))
  expect_false(.has4(iv[3], "Perfect correlation"))
  s <- .sm4(d, "dw")
  ref <- .sm4(transform(d, r_pre_post_exp = c(0.8, 0.8, 0.8)), "dw")
  expect_equal(s$es_crude[1:2], ref$es_crude[1:2], tolerance = 1e-12)
  expect_equal(s$se_crude[1:2], ref$se_crude[1:2], tolerance = 1e-12)
  expect_true(all(is.finite(s$se_crude)))
})

test_that("E-11: a p-value of 0, and of 1 where the SE is |estimate| / z, is named", {
  iv <- .iv4(data.frame(study_id = c("A", "B"), n_exp = 40, n_nexp = 40,
                        student_t_pval = c(0, 0.03)), "d")
  expect_true(.has4(iv[1], "[INVALID] 'student_t_pval' = 0"))
  expect_identical(iv[2], "")
  ivm <- .iv4(data.frame(study_id = c("A", "B"), n_exp = 40, n_nexp = 40, md = 2,
                         md_pval = c(1, 0.03)), "md")
  expect_true(.has4(ivm[1], "[INVALID] 'md_pval' = 1"))
  # p = 1 is the ordinary t = 0 on a route that inverts it into a statistic
  ivt <- .iv4(data.frame(study_id = c("A", "B"), n_exp = 40, n_nexp = 40,
                         student_t_pval = c(1, 0.03)), "d")
  expect_false(.has4(ivt[1], "student_t_pval"))
  # rd_pval, anova_f_pval
  ivr <- .iv4(data.frame(study_id = c("A", "B"), rd = 0.1, rd_pval = c(0, 0.03)), "rd")
  expect_true(.has4(ivr[1], "'rd_pval' = 0"))
})

test_that("E-12: a person-time of 0 is named and set to missing", {
  d <- data.frame(study_id = c("A", "B", "C"), n_cases_exp = 10, n_cases_nexp = 5,
                  time_exp = c(0, 100, 100), time_nexp = c(120, 0, 120))
  iv <- .iv4(d, "irr")
  expect_identical(iv[1], "[INVALID] Zero person-time: 'time_exp' = 0, set to missing")
  expect_identical(iv[2], "[INVALID] Zero person-time: 'time_nexp' = 0, set to missing")
  s <- .sm4(d, "irr")
  expect_equal(s$es_crude[3], (10 / 100) / (5 / 120), tolerance = 1e-10)
})

test_that("E-13 / Q10: an identical 2x2 table with a cell of 0 or 1 is [INFO]", {
  d <- data.frame(study_id = c("A", "B", "C", "D"), n_cases_exp = c(1, 1, 12, 12),
                  n_cases_nexp = c(0, 0, 20, 20), n_exp = 50, n_nexp = 50)
  iv <- .iv4(d, "or")
  expect_true(startsWith(iv[1], "[INFO] Identical 2x2 table shared with 'B' (row 2)"))
  expect_true(startsWith(iv[3], "[UNUSUAL] Identical 2x2 table shared with 'D' (row 4)"))
  expect_true(.has4(iv[3], "unlikely to report the same four counts by chance"))
  expect_false(any(.has4(iv, "cannot report")))
})

test_that("E-14 / H-03: V22 is silent under a raw mean difference and cites no section", {
  d <- data.frame(study_id = c("A", "B", "C"), n_exp = 40, n_nexp = 40,
                  ancova_mean_exp = c(12, NA, 12), ancova_mean_nexp = c(10, NA, 10),
                  ancova_mean_sd_pooled = c(4, NA, NA), ancova_mean_sd_exp = c(NA, NA, 4),
                  ancova_mean_sd_nexp = c(NA, NA, 4), ancova_md = c(NA, 2, NA),
                  ancova_md_sd = c(NA, 4, NA))
  expect_false(any(.has4(.iv4(d, "md"), "ANCOVA residual SD provided")))
  ivd <- .iv4(d, "d")
  expect_true(all(.has4(ivd, "ANCOVA residual SD provided")))
  expect_false(any(.has4(ivd, "Cochrane")))
})

test_that("E-16: V36 reads a reliability column only in a run of that coefficient (or sem)", {
  d <- data.frame(study_id = c("A", "B", "C"), pearson_r = c(0.3, 0.35, 0.4),
                  n_sample = c(100, 120, 90), cronbach_alpha = c(0.873, 0.873, 0.81), n_items = 10)
  expect_false(.has4(.iv4(d, "r")[1], "Same 'cronbach_alpha'"))
  expect_false(.has4(.iv4(d, "d")[1], "Same 'cronbach_alpha'"))
  expect_true(.has4(.iv4(d, "alpha")[1], "Same 'cronbach_alpha'"))
})

test_that("E-17 / Q4: V7 and V10 say what they set to missing", {
  d <- data.frame(study_id = c("A", "B"), n_exp = 50, n_nexp = 50, mean_exp = 12, mean_sd_exp = 4,
                  mean_nexp = 10, mean_sd_nexp = 4, n_cases_exp = c(20, NA),
                  n_controls_exp = c(25, NA))
  iv <- .iv4(d, "d")
  expect_true(.has4(iv[1], "2x2 inconsistency: n_cases_exp + n_controls_exp != n_exp (sum=45, total=50), all three set to missing"))
  v10 <- .validate_input_data(data.frame(mean_sd_exp = c(0, 2)), verbose = FALSE)$issues
  expect_true(.has4(v10[1], "[INVALID] Zero SD: 'mean_sd_exp' = 0"))
  expect_true(endsWith(v10[1], "set to missing"))
  v10k <- .validate_input_data(data.frame(mean_sd_exp = c(0, 2)), verbose = FALSE,
                               correct_inputs = FALSE)$issues
  expect_false(.has4(v10k[1], "set to missing"))
})

test_that("E-18: V44 and V21 are not decided by the last bit of a value on the threshold", {
  # (6 / 10 - 0) / 3 = 0.2 exactly, below 0.28 and not below 0.20, by either path
  a <- data.frame(cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 6,
                  item_min = 0, n_response_categories = 4)
  b <- data.frame(cronbach_alpha = 0.85, n_sample = 200, n_items = 10, scale_mean = 20,
                  scale_metric = "0-100")
  for (d in list(a, b)) {
    m <- .iv4(d, "alpha")[1]
    expect_true(startsWith(m, "[INFO] Floor effect"))
    expect_true(.has4(m, "of 0.20, below 0.28"))
  }
  # a position just below the threshold is not printed as the threshold
  m3 <- .iv4(transform(a, scale_mean = 5.99), "alpha")[1]
  expect_false(.has4(m3, "0.20, below 0.20"))
  v21 <- .validate_input_data(data.frame(mean_pre_exp = c(10.3, 10.6), mean_pre_nexp = c(10.0, 10.3),
                                         mean_pre_sd_exp = 1, mean_pre_sd_nexp = 1,
                                         n_exp = 30, n_nexp = 30), verbose = FALSE)$issues
  expect_identical(v21, c("", ""))
})

test_that("E-19: V31 is raised where the closed-form SE is used, and knows about 'drop'", {
  d <- data.frame(study_id = c("A", "B", "C"), icc = c(0.80, 0.75, 0.70), icc_ci_lo = c(0.70, NA, NA),
                  icc_ci_up = c(0.87, NA, NA), icc_se = c(NA, 0.05, NA), n_measurements = 2,
                  n_sample = 60)
  iv <- .iv4(d, "icc")
  expect_false(.has4(iv[1], "ICC agreement-type SE"))
  expect_false(.has4(iv[2], "ICC agreement-type SE"))
  expect_true(startsWith(iv[3], "[INFO] ICC agreement-type SE"))
  ivd <- .validate_input_data(d, measure = "icc", icc_agreement_se = "drop", verbose = FALSE)$issues
  expect_true(startsWith(ivd[3], "[INFO] ICC agreement-type SE"))
  expect_true(.has4(ivd[3], "left out of the pool"))
  expect_false(.has4(ivd[3], "or set icc_agreement_se = 'drop'"))
})

test_that("E-20 / D-12: the ICC label and average-measures checks run under measure = 'sem'", {
  d <- data.frame(study_id = c("A", "B", "C"), icc = c(0.90, 0.80, 0.85),
                  icc_type = c("agreement", "agreement", "ICC(2,k)"), n_measurements = c(3, 2, NA),
                  n_sample = 80, scale_sd = 10)
  iv <- .iv4(d, "sem")
  expect_true(.has4(iv[3], "Average-measures ICC needs 'n_measurements'"))
  # 'ICC(2,3)' (read as ICC(2,k) since nC-02 of the audit of 2026-11-06) gave way to a code
  # no table holds
  d12 <- data.frame(study_id = "a", icc = 0.9, scale_sd = 6, n_sample = 100, n_measurements = 3,
                    icc_type = "ICC(4,1)")
  expect_true(.has4(.iv4(d12, "sem")[1], "Unrecognised 'icc_type'"))
  # V40's ICC branch: SD x sqrt(1 - 1) = 0
  d40 <- data.frame(study_id = c("a", "b"), icc = c(1, 0.8), scale_sd = 6, n_sample = 100,
                    n_measurements = 2)
  expect_true(.has4(.iv4(d40, "sem")[1], "'icc' = 1 exactly. SD x sqrt(1 - ICC) is then 0"))
  # and stay out of an alpha run
  expect_false(.has4(.iv4(cbind(d12, cronbach_alpha = 0.8, n_items = 5), "alpha")[1], "icc_type"))
})

test_that("E-21: V36's message holds at any pool size", {
  d <- data.frame(study_id = c("A", "B"), cronbach_alpha = 0.873, n_items = 10,
                  n_sample = c(120, 200))
  m <- .iv4(d, "alpha")[1]
  expect_true(.has4(m, "prompt to check the primary sources"))
  expect_false(.has4(m, "in a pool of 2 studies"))
  expect_true(.has4(m, "values repeat by chance, the more often the larger the pool"))
})

test_that("B-01: V48 bounds phi and a chi-square by the extreme of their own sign", {
  # every integer table with these margins (N, n_exp, n_cases)
  phi_rng <- function(N, n1, m1) {
    a <- max(0, n1 + m1 - N):min(n1, m1)
    b <- n1 - a; cc <- m1 - a; dd <- N - n1 - m1 + a
    range((a * dd - b * cc) / sqrt(n1 * (N - n1) * m1 * (N - m1)))
  }
  grid <- expand.grid(n1 = c(10, 30, 50), m1 = c(20, 40, 60, 90))
  rows <- list(); expect_bad <- logical(0)
  for (g in seq_len(nrow(grid))) {
    rg <- phi_rng(100, grid$n1[g], grid$m1[g])
    # 0.06 from the bound: beyond the rounding pad V48 gives any stored value (0.05 at most)
    for (v in c(rg[1] - 0.06, rg[1] + 0.06, rg[2] - 0.06, rg[2] + 0.06)) {
      v <- round(v, 3)
      if (abs(v) > 1) next
      rows[[length(rows) + 1]] <- data.frame(phi = v, n_sample = 100, n_exp = grid$n1[g],
                                             n_cases = grid$m1[g])
      expect_bad <- c(expect_bad, v < rg[1] || v > rg[2])
    }
  }
  d <- do.call(rbind, rows)
  d$study_id <- paste0("s", seq_len(nrow(d)))
  iv <- .iv4(d, "or")
  got <- grepl("[INVALID] 'phi'", iv, fixed = TRUE)
  expect_identical(got, expect_bad)
  # the finding's rows: -0.6 at 30 / 60 is valid, -0.6 at 30 / 40 is not
  expect_false(any(.has4(.iv4(data.frame(study_id = "a", phi = -0.6, n_sample = 100, n_exp = 30,
                                         n_cases = 60), "or"), "'phi'")))
  # 10 / 90: phi = -0.5 is the table 5 / 5 against 85 / 5, logOR = log(5 x 5 / (5 x 85))
  s <- .sm4(data.frame(study_id = "a", phi = -0.5, n_sample = 100, n_exp = 10, n_cases = 90), "or")
  expect_equal(log(s$es_crude[1]), log(25 / 425), tolerance = 1e-4)
  # a chi-square of 36 at 30 / 60 (|phi| = 0.6): attainable negative, not positive
  rg <- phi_rng(100, 30, 60)
  expect_true(100 * 0.6^2 < 100 * rg[1]^2 && 100 * 0.6^2 > 100 * rg[2]^2)
  ivc <- .iv4(data.frame(study_id = c("a", "b"), chisq = 36, reverse_chisq = c(TRUE, FALSE),
                         n_sample = 100, n_exp = 30, n_cases = 60), "or")
  expect_false(.has4(ivc[1], "'chisq'"))
  expect_true(.has4(ivc[2], "[INVALID] 'chisq' = 36"))
  # a chi-square p-value is read too: p = 1e-12 gives qchisq() = 49.2, beyond 100 x (1/3)^2
  ivp <- .iv4(data.frame(study_id = c("a", "b"), chisq_pval = c(1e-12, 0.2), n_sample = 100,
                         n_exp = 10, n_cases = 50), "or")
  expect_true(.has4(ivp[1], "[INVALID] 'chisq_pval'"))
  expect_false(.has4(ivp[2], "chisq_pval"))
})

test_that("B-03: a risk difference outside [-1, 1] is set to missing, its bounds are named", {
  # since 2026-11-05 (S9) the bounds are an [UNUSUAL] with the data kept, as V66 does for
  # a user interval: a Wald interval of a risk difference near 1 can end beyond it
  d <- data.frame(study_id = c("a", "b", "c"), rd = c(15, 0.1, 0.12), rd_se = c(5, 0.05, 0.04))
  iv <- .iv4(d, "nnt")
  expect_true(.has4(iv[1], "'rd' = 15 (valid: [-1, 1]), set to missing"))
  expect_true(is.na(.sm4(d, "nnt")$es_crude[1]))
  ivc <- .iv4(data.frame(study_id = "a", rd = 10, rd_ci_lo = 5, rd_ci_up = 15), "rd")
  expect_true(.has4(ivc[1], "'rd_ci_lo' = 5"))
})

test_that("C-12: a contrast of Mathur's conversion at or below 0 is set to missing", {
  d <- data.frame(study_id = c("a", "b", "c"), pearson_r = 0.3, n_sample = 100, sd_iv = 2,
                  unit_increase_iv = c(0, -1, 1))
  iv <- .iv4(d, "d", cor_to_smd = "mathur")
  expect_true(.has4(iv[1], "'unit_increase_iv' = 0"))
  expect_true(.has4(iv[2], "'unit_increase_iv' = -1"))
  expect_identical(iv[3], "")
})

test_that("A-02: V16 does not say the SMD cannot be estimated on an endpoint row", {
  d <- data.frame(study_id = "a", n_exp = 1, n_nexp = 20, mean_exp = 12, mean_sd_exp = 3,
                  mean_nexp = 10, mean_sd_nexp = 3)
  iv <- .iv4(d, "d")
  expect_true(.has4(iv[1], "n_exp = 1"))
  expect_false(.has4(iv[1], "SMD cannot be estimated"))
  # d is computed: (12 - 10) / 3, the pooled SD resting on the control arm's 19 df
  expect_equal(.sm4(d, "d")$es_crude[1], 2 / 3, tolerance = 1e-10)
})

test_that("MAIN-03: V52 does not name an n_sample derived from an invalid arm", {
  d <- data.frame(study_id = "a", n_exp = -50, n_nexp = 50, mean_exp = 12, mean_sd_exp = 3,
                  mean_nexp = 10, mean_sd_nexp = 3)
  iv <- .iv4(d, "d")
  expect_true(.has4(iv[1], "Negative input: 'n_exp'"))
  expect_false(.has4(iv[1], "'n_sample' = 0"))
  # an n_sample of 0 entered beside valid arms is still named
  iv2 <- .iv4(data.frame(study_id = "a", n_exp = 20, n_nexp = 20, n_sample = 0,
                         pearson_r = 0.3), "r")
  expect_true(.has4(iv2[1], "Zero sample size: 'n_sample' = 0"))
})

test_that("FX3 handoff: V49 names a model without its definition, V43 is right under fisher_tf", {
  d <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 100, n_measurements = 2,
                  icc_type = c("two-way mixed", "agreement"))
  m <- .iv4(d, "icc")[1]
  expect_true(.has4(m, "Unrecognised 'icc_type' value 'two-way mixed'"))
  expect_true(.has4(m, "names the model"))
  d43 <- data.frame(study_id = c("a", "b"), icc = c(0.9, 0.8), n_sample = 100, n_measurements = 2,
                    icc_type = c("consistency", "agreement"))
  m43 <- .iv4(d43, "icc", icc_to_es = "fisher_tf")[1]
  expect_true(.has4(m43, "Pool mixes ICC estimands"))
  expect_false(.has4(m43, "the arithmetic is identical"))
  expect_true(.has4(m43, "on the Bonett and raw scales so is the standard error"))
})

test_that("FX2 handoff (C-05): a user correlation of +-1 is named like a pearson_r of 1", {
  d <- data.frame(study_id = c("a", "b", "c"), user_es_crude = c(1, 0.3, -1),
                  user_se_crude = c(0.05, 0.08, 0.05),
                  user_es_original_measure_crude = c("r", "r", "Pearson r"), n_sample = 100)
  iv <- .iv4(d, "r")
  expect_true(.has4(iv[1], "[INVALID] Perfect correlation: 'user_es_crude' = 1"))
  expect_identical(iv[2], "")
  expect_true(.has4(iv[3], "'user_es_crude' = -1"))
})

test_that("FX2 handoff (C-02): the checks read the user label as the user route reads it", {
  # an OR typed 'OR ' with a lower bound printed 0.00 and no SE
  iv <- .iv4(data.frame(study_id = c("a", "b"), user_es_crude = c(2.5, 1.2),
                        user_ci_lo_crude = c(0, 0.9), user_ci_up_crude = c(6.1, 1.6),
                        user_es_original_measure_crude = c("OR ", "odds ratio")), "or")
  expect_true(.has4(iv[1], "'user_ci_lo_crude' = 0 is read as a lower bound rounded to zero"))
  # a proportion typed 'Proportion' with a bound above 1 (V66)
  ivp <- .iv4(data.frame(study_id = c("a", "b"), user_es_crude = c(0.88, 0.5),
                         user_ci_lo_crude = c(0.75, 0.4), user_ci_up_crude = c(1.01, 0.6),
                         user_es_original_measure_crude = c("Proportion", "prop")), "prop")
  expect_true(.has4(ivp[1], "valid range of a proportion"))
  # an OR interval typed 'Odds ratio' is checked on the log scale (V4): 2 [1, 4] is symmetric there
  iv4 <- .validate_input_data(data.frame(user_es_crude = 2, user_ci_lo_crude = 1, user_ci_up_crude = 4,
                                         user_es_original_measure_crude = "Odds ratio"),
                              verbose = FALSE)$issues[1]
  expect_false(.has4(iv4, "Asymmetric CI"))
})
