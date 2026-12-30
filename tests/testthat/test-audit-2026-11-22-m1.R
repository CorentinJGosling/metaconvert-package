# Third fix round of the broad audit of 59f8bb0 (verification of 2026-11-22, findings f), corrector
# M1: the checks after the computation, E14 and the magnitude of a mean difference. One block per
# finding; every block fails on verif2/tree_qh (the tree before the round) and passes on the
# working tree. Expected values are computed by hand in the comments, or read on the routes.
skip_on_cran()

.m1_q <- function(e) suppressWarnings(suppressMessages(e))
# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.m1_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.m1_s <- function(df, measure, ...) .m1_q(summary(.m1_q(convert_df(df, measure = measure, verbose = FALSE, ...)),
                                                 flags = TRUE, flag_options = .m1_gap))
.m1_f <- function(df, measure, scope = "crude", ...) {
  s <- .m1_s(df, measure, ...)
  as.character(s[[paste0("flags_", scope)]])
}
.m1_four <- c("High dispersion", "Large min-max difference", "Low CI overlap", "Zero CI overlap")

test_that("fD-02: on a row of three routes, two routes of one plan are still compared when the min and max are two estimands", {
  # means_sd g 0.258 and the Student t of another outcome g 0.828 (two endpoint routes), the
  # pre/post means g 0.219: the min / max pair (pre/post, t) is two estimands, but the two endpoint
  # routes, 0.57 apart, are of one plan and keep their checks
  d <- data.frame(n_exp = 47, n_nexp = 74, mean_exp = 52.59, mean_nexp = 50, mean_sd_exp = 10.2, mean_sd_nexp = 9.8,
                  student_t = 4.47, mean_pre_exp = 50.39, mean_pre_nexp = 50, mean_pre_sd_exp = 9.9, mean_pre_sd_nexp = 10.1)
  f <- .m1_f(d, "g")
  # the pair of one plan is named with its plan and its two routes (eA-04 of the verification of
  # 2026-11-23, decided by the maintainer on 2026-11-25; re-pinned from "between min/max estimates"
  # and "- min: means_sd, max: student_t")
  expect_match(f, "[DISCORDANT] Low CI overlap between two endpoint estimates", fixed = TRUE)
  expect_match(f, "- means_sd and student_t", fixed = TRUE)
  # two endpoint routes read no pre-post correlation: no r note on their pair
  expect_false(grepl("r-sensitive", f, fixed = TRUE))
  # the endpoint and the pre/post means agree (0.258 against 0.219): no message on the two estimands
  expect_false(grepl("differ beyond chance", f, fixed = TRUE))
  # the same row with the t of this outcome (4.47 -> 1.39, g 0.258): nothing
  f2 <- .m1_f(transform(d, student_t = 1.39), "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f2, fixed = TRUE), info = w)
})

test_that("fD-03: under md a mean difference is read in the SD its route's d is standardized by", {
  # ANCOVA md 15, SE 0.872, R 0.9, 40 / 40: the residual SD 0.872 / sqrt(1/40 + 1/40) = 3.90 is the
  # SD of the outcome times sqrt(1 - 0.81), so |md| / SD = 15 / (3.90 / 0.436) = 1.68 (the d of the
  # route), under the threshold of 3, as the row is under d
  a <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, ancova_md = 15, ancova_md_se = 0.872,
                  cov_outcome_r = 0.9, n_cov_ancova = 1)
  fa <- .m1_f(a, "md", scope = "adjusted")
  expect_false(grepl("Large mean difference", fa, fixed = TRUE))
  d_route <- .m1_q(es_from_ancova_md_se(ancova_md = 15, ancova_md_se = 0.872, cov_outcome_r = 0.9,
                                        n_cov_ancova = 1, n_exp = 40, n_nexp = 40))$d
  expect_lt(d_route, 3)
  # a difference of changes, r 0.9: the SD of the change, 4.47 = 10 sqrt(2 (1 - 0.9)), is not the SD
  # of the outcome; the route's d is 15 / 10 = 1.5
  ch <- data.frame(study_id = "c", n_exp = 40, n_nexp = 40, mean_change_exp = 15, mean_change_sd_exp = 4.47,
                   mean_change_nexp = 0, mean_change_sd_nexp = 4.47, r_pre_post_exp = 0.9, r_pre_post_nexp = 0.9)
  expect_false(grepl("Large mean difference", .m1_f(ch, "md"), fixed = TRUE))
  # a mean difference far too large for the SD of its route is still named, with that SD: md 15 with
  # the SD of the outcome 4 (the ANCOVA SD 4 sqrt(1 - 0.81) = 1.74, SE 1.74 sqrt(2 / 40) = 0.39)
  a3 <- transform(a, ancova_md_se = 0.39)
  f3 <- .m1_f(a3, "md", scope = "adjusted")
  expect_match(f3, "[UNUSUAL] Large mean difference: |md| = 15 is", fixed = TRUE)
  # the SD named is that of the scores pooled over the groups (eF-03 of the verification of
  # 2026-11-23; re-pinned from "the SD the d of the same route is standardized by"): 15 / 4 = 3.75
  expect_match(f3, "is 3.75 standard deviations (SD = 4, the SD of the scores pooled over the two groups, from the same route)",
               fixed = TRUE)
  # an entered mean difference with its SE keeps the SD its SE implies (the case of the bench, a
  # change md entered as such): 0.872 / sqrt(1/40 + 1/40) = 3.90, 15 / 3.90 = 3.85 SDs
  u <- data.frame(study_id = "u", n_exp = 40, n_nexp = 40, user_es_crude = 15, user_se_crude = 0.872,
                  user_es_original_measure_crude = "md")
  expect_match(.m1_f(u, "md"), sprintf("[UNUSUAL] Large mean difference: |md| = 15 is %s standard deviations",
                                       round(15 / (0.872 / sqrt(1 / 40 + 1 / 40)), 2)), fixed = TRUE)
  # and the message says where that SD comes from: the SE and the group sizes, not the SD of the scores
  # (an entered change md divides by the SD of the change; Findling 2000 on the bench, fourth round)
  expect_match(.m1_f(u, "md"), sprintf("(SD = %s from its standard error and the group sizes)",
                                       signif(0.872 / sqrt(1 / 40 + 1 / 40), 3)), fixed = TRUE)
  # the guard of the direction check reads the same SD (eH-05 of the verification of 2026-11-23): an
  # endpoint md of -1.5 (SD 10) against a change md of +0.6 whose SD of the change, 4.47, is the SD of
  # the scores 10 x sqrt(2 (1 - 0.9)): 0.6 / 10 = 0.06 SD, under the guard of 0.1 (0.134 read in the SD
  # of the change), so no direction message on this correct row
  e5 <- data.frame(study_id = "e5", n_exp = 50, n_nexp = 50, mean_exp = 48.5, mean_nexp = 50, mean_sd_exp = 10,
                   mean_sd_nexp = 10, mean_change_exp = 0.6, mean_change_sd_exp = 4.47, mean_change_nexp = 0,
                   mean_change_sd_nexp = 4.47, r_pre_post_exp = 0.9, r_pre_post_nexp = 0.9)
  expect_false(grepl("Direction disagreement", .m1_f(e5, "md"), fixed = TRUE))
})

test_that("fD-01: a mean against a median route is read with the chance gap of the mean the route rebuilds", {
  # 60 / 60, the exposed mean taken at another time point (53.3 for 50.3): md 8.1 from the means,
  # 4.711 from the quartiles (Luo, w = 0.7 + 0.39 / 60). The chance SD of the gap is that of the Luo
  # mean of the quartiles, 0.387 per sigma / sqrt(n) at n = 60 (0.402 asymptotically): under md
  # 1.8168 x 0.387 = 0.703 (the SE of the means route sqrt(10.1^2 / 60 + 9.8^2 / 60) = 1.8168), so
  # z = 3.389 / 0.703 = 4.82, where 0.756 (the raw median) gave 2.47
  d <- data.frame(study_id = "q", n_exp = 60, n_nexp = 60, mean_exp = 53.3, mean_sd_exp = 10.1, mean_nexp = 45.2,
                  mean_sd_nexp = 9.8, q1_exp = 43.0, med_exp = 50.1, q3_exp = 56.6, q1_nexp = 38.6, med_nexp = 45.0,
                  q3_nexp = 51.9)
  se_m <- sqrt(10.1^2 / 60 + 9.8^2 / 60)
  w <- 0.7 + 0.39 / 60
  md_med <- (w * (43 + 56.6) / 2 + (1 - w) * 50.1) - (w * (38.6 + 51.9) / 2 + (1 - w) * 45)
  z <- (8.1 - md_med) / (se_m * 0.387)
  fm <- .m1_f(d, "md")
  expect_match(fm, sprintf("[DISCORDANT] Estimates from the means and from the medians differ beyond chance: md = %s (med_quarts) and 8.1 (means_sd)",
                           signif(md_med, 4)), fixed = TRUE)
  expect_match(fm, sprintf("%s times what the gap between the mean rebuilt from the median and quartiles and the sample mean gives",
                           round(z, 1)), fixed = TRUE)
  # under g the pair is read on its md, with the same margin (Q-M1-4, decided by the maintainer on
  # 2026-11-23): the two g divide by different SDs, the md do not
  fg <- .m1_f(d, "g")
  expect_match(fg, sprintf("[DISCORDANT] Estimates from the means and from the medians differ beyond chance: g = %s (med_quarts) and %s (means_sd), md = %s and 8.1, a difference of %s, %s times",
                           signif(.m1_q(es_from_med_quarts(q1_exp = 43, med_exp = 50.1, q3_exp = 56.6, q1_nexp = 38.6,
                                                           med_nexp = 45, q3_nexp = 51.9, n_exp = 60, n_nexp = 60))$g, 4),
                           signif(.m1_q(es_from_means_sd(mean_exp = 53.3, mean_sd_exp = 10.1, mean_nexp = 45.2,
                                                         mean_sd_nexp = 9.8, n_exp = 60, n_nexp = 60))$g, 4),
                           signif(md_med, 4), signif(8.1 - md_med, 3), round(z, 1)), fixed = TRUE)
  # the correct row (50.3): nothing of the five
  ok <- transform(d, mean_exp = 50.3)
  for (m in c("md", "g")) {
    f0 <- .m1_f(ok, m)
    for (x in c(.m1_four, "differ beyond chance")) expect_false(grepl(x, f0, fixed = TRUE), info = paste(m, x))
  }
})

test_that("fD-07: E14 reads the gap at 2.58 below 40 participants in all, at 3.29 beyond", {
  expect_equal(.default_flag_options()$estimand_gap_z_small, 3.29)
  expect_equal(.default_flag_options()$estimand_gap_small_n, 40)
  # 15 / 15, endpoint d 1 (12.01 against 10.01, SD 2), change d -0.07 (baseline 12.15 against 10.01). Since 2.0.3 E14
  # reads the pair on the mean difference (eB3, decided by the maintainer on 2026-12-07): the endpoint md 2 and the
  # change md -0.14 differ by the baseline difference 2.14, 2.13 once the rounding of the two printed baseline means is
  # taken off (1a), 2.13 / sqrt(8 / 15) = 2.92 SEs of a baseline difference, a Welch t on 28 df whose normal equivalent
  # 2.70 is above 2.58 (re-pinned: the row had integer means 12 and 10, whose rounding of 0.5 each now leaves the gap
  # within chance; the message gives the md and the gap beyond the rounding)
  d <- data.frame(study_id = "s", n_exp = 15, n_nexp = 15, mean_exp = 12.01, mean_nexp = 10.01, mean_sd_exp = 2,
                  mean_sd_nexp = 2, mean_pre_exp = 12.15, mean_pre_nexp = 10.01, mean_pre_sd_exp = 2,
                  mean_pre_sd_nexp = 2, r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7)
  t15 <- 2.13 / sqrt(8 / 15)
  expect_gt(qnorm(pt(t15, 28, lower.tail = FALSE), lower.tail = FALSE), 2.58)
  f <- .m1_f(d, "d")
  expect_match(f, sprintf("Endpoint and change estimates differ beyond chance: d = -0.07 (means_sd_pre_post) and 1 (means_sd), md = -0.14 and 2, a difference of 2.14 (2.13 beyond the rounding of the printed values), %s times",
                          round(t15, 1)), fixed = TRUE)
  for (w in .m1_four) expect_false(grepl(w, f, fixed = TRUE), info = w)
  # about the same gap at 25 / 25 (N = 50): (11.68 - 10.01 - 0.01) / sqrt(8 / 25) = 2.93, normal equivalent 2.80,
  # below 3.29: nothing
  d25 <- transform(d, n_exp = 25, n_nexp = 25, mean_pre_exp = 11.68)
  t25 <- 1.66 / sqrt(8 / 25)
  expect_lt(qnorm(pt(t25, 48, lower.tail = FALSE), lower.tail = FALSE), 3.29)
  expect_gt(qnorm(pt(t25, 48, lower.tail = FALSE), lower.tail = FALSE), 2.58)
  f25 <- .m1_f(d25, "d")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f25, fixed = TRUE), info = w)
  # the option: 3.29 at every size silences the small trial
  s <- .m1_q(summary(.m1_q(convert_df(d, measure = "d", verbose = FALSE)),
                     flag_options = list(estimand_gap_z_small = 3.29)))
  expect_false(grepl("differ beyond chance", s$flags_crude, fixed = TRUE))
  # validated like the other thresholds
  expect_warning(.validate_flag_options(list(estimand_gap_small_n = -1)), "below 0", fixed = TRUE)
})

test_that("fD-06: a value the user entered that a route gives back at its printing takes the plan of that route", {
  # 9 / 16, the review printed the endpoint g 1.60 [0.67, 2.53], which the endpoint means give back
  # (1.600); the pre/post means give 2.189 at the correlation entered (0.8): the value is represented by the
  # endpoint route, and the endpoint and the pre/post means agree on their mean differences: no message
  d <- data.frame(study_id = "u", n_exp = 9, n_nexp = 16, mean_exp = 64.3, mean_nexp = 49.7, mean_sd_exp = 9.4,
                  mean_sd_nexp = 8.5, mean_pre_exp = 50.8, mean_pre_nexp = 47.5, mean_pre_sd_exp = 5.1,
                  mean_pre_sd_nexp = 10.4, user_es_crude = 1.60, user_ci_lo_crude = 0.67, user_ci_up_crude = 2.53,
                  user_es_original_measure_crude = "g", r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  f <- .m1_f(d, "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f, fixed = TRUE), info = w)
  # a printed value no route gives back (2.9 [1.97, 3.83]) has no plan: since 2.0.3 the row is read in two plans
  # whatever its ends (eA2, decided by the maintainer on 2026-12-07), so the value is read against each plan and
  # named with its nearest pair, here the change estimate (re-pinned: the row was read as one plan and the value
  # was in a "High dispersion" of the three estimates)
  f2 <- .m1_f(transform(d, user_es_crude = 2.9, user_ci_lo_crude = 1.97, user_ci_up_crude = 3.83), "g")
  expect_false(grepl("differ beyond chance", f2, fixed = TRUE))
  expect_match(f2, "[DISCORDANT] Low CI overlap between the entered value and a change estimate", fixed = TRUE)
  # without the correlation the change plan rests on the default r, which the vote does not read (Q-M1-7, decided
  # by the maintainer on 2026-11-23): nothing is said
  f2n <- .m1_f(transform(d, user_es_crude = 2.9, user_ci_lo_crude = 1.97, user_ci_up_crude = 3.83,
                         r_pre_post_exp = NA, r_pre_post_nexp = NA), "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f2n, fixed = TRUE), info = w)
  # a value stored 1.6 was printed 1.60 at least (two decimals for an SMD), so it is read to 0.005 and the endpoint
  # means of exposed mean 64.65, which give 1.638, do not give it back; 1.64 is given back by them (eH-06 of the
  # verification of 2026-11-23). Since 2.0.3 neither is named: 1.64 is represented by the endpoint route, and 1.6,
  # read against each plan, agrees with the endpoint estimate (0.038 apart). Re-pinned: 1.6 was in a "High
  # dispersion" of the row read as one plan; the reading of the printed decimals stays in .e14_rows()
  d6 <- transform(d, mean_exp = 64.65, user_ci_lo_crude = 0.7, user_ci_up_crude = 2.5)
  for (v in c(1.6, 1.64)) {
    f6 <- .m1_f(transform(d6, user_es_crude = v), "g")
    for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f6, fixed = TRUE), info = paste(v, w))
  }
})

test_that("Q-M1-7: a printed value no route gives back is reported only when it agrees with none of the plans of the row", {
  # endpoint g 0.592 [0.071, 1.114] (means_sd), pre/post g 0.974 [0.561, 1.387] (baseline 10 against
  # 12, then 15 against 12, SDs 5, 30 per group, r 0.8 entered): the minimum and the maximum are two
  # estimands. A printed g that neither route gives back at its printing has no known plan, so it is
  # read against each plan, and reported only when the four checks fire against both (decided by the
  # maintainer on 2026-11-23)
  d0 <- data.frame(study_id = "s1", n_exp = 30, n_nexp = 30, mean_pre_exp = 10, mean_pre_sd_exp = 5, mean_exp = 15,
                   mean_sd_exp = 5, mean_pre_nexp = 12, mean_pre_sd_nexp = 5, mean_nexp = 12, mean_sd_nexp = 5)
  d <- transform(d0, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  ep <- .m1_q(es_from_means_sd(mean_exp = 15, mean_sd_exp = 5, mean_nexp = 12, mean_sd_nexp = 5, n_exp = 30, n_nexp = 30))
  pp <- .m1_q(es_from_means_sd_pre_post(mean_pre_exp = 10, mean_exp = 15, mean_pre_sd_exp = 5, mean_sd_exp = 5,
                                        mean_pre_nexp = 12, mean_nexp = 12, mean_pre_sd_nexp = 5, mean_sd_nexp = 5,
                                        n_exp = 30, n_nexp = 30, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8))
  u <- function(es, lo, up) transform(d, user_es_crude = es, user_ci_lo_crude = lo, user_ci_up_crude = up,
                                      user_es_original_measure_crude = "g")
  ov <- function(lo1, up1, lo2, up2) (min(up1, up2) - max(lo1, lo2)) / (max(up1, up2) - min(lo1, lo2))
  # 0.95 [0.54, 1.36]: 0.024 from the change estimate (below the 0.1 the overlap checks need), but
  # an overlap of 44.5% with the endpoint interval: it agrees with the change, no message (it was
  # "Low CI overlap" against the endpoint means)
  expect_lt(abs(0.95 - pp$g), 0.1)
  expect_lt(ov(0.54, 1.36, ep$g_ci_lo, ep$g_ci_up), 0.85)
  fa <- .m1_f(u(0.95, 0.54, 1.36), "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fa, fixed = TRUE), info = w)
  # 0.76 [0.38, 1.14]: between the two, 0.168 from the endpoint (overlap 68.6%) and 0.214 from the
  # change (57.5%): it agrees with neither, and the message is that of its nearest pair
  expect_lt(ov(0.38, 1.14, pp$g_ci_lo, pp$g_ci_up), 0.85)
  expect_lt(abs(0.76 - ep$g), abs(0.76 - pp$g))
  fb <- .m1_f(u(0.76, 0.38, 1.14), "g")
  # named as the entered value and the kind of estimate of its pair (eA-04 of the verification of
  # 2026-11-23; re-pinned from "between min/max estimates: ... - min: means_sd, max: user_input_crude"),
  # a note since the version after 2.0.3: 0.168 is below overlap_alert_diff_smd
  expect_match(fb, sprintf("[INFO] Low CI overlap between the entered value and an endpoint estimate: %s%% (threshold: 85%%) - means_sd and user_input_crude",
                           round(100 * ov(0.38, 1.14, ep$g_ci_lo, ep$g_ci_up), 2)), fixed = TRUE)
  expect_false(grepl("user_input_crude and means_sd_pre_post", fb, fixed = TRUE))
  # 0.65 [0.13, 1.17]: 0.058 from the endpoint estimate, it agrees with it: nothing
  expect_lt(abs(0.65 - ep$g), 0.1)
  fc <- .m1_f(u(0.65, 0.13, 1.17), "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fc, fixed = TRUE), info = w)
  # the same 0.76 [0.38, 1.14] with r not entered: its disagreement with the change rests on the
  # interval of the pre/post means at the default r, a pair that is not compared (as two routes of
  # one plan of which one uses that correlation are not), so the change plan cannot be shown to
  # disagree and nothing is said (decided by the maintainer on 2026-11-23)
  fd <- .m1_f(transform(d0, user_es_crude = 0.76, user_ci_lo_crude = 0.38, user_ci_up_crude = 1.14,
                        user_es_original_measure_crude = "g"), "g")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fd, fixed = TRUE), info = w)
})

test_that("fG-03: under morris_dz the change route is brought to the SD of the scores with the row's correlation", {
  # equal baselines (30 and 30), endpoint d (36 - 30) / 6 = 1, change d_z 6 / 2.7 = 2.222 at r 0.9:
  # 2.222 x sqrt(2 (1 - 0.9)) = 0.994, the endpoint d: no message
  d <- data.frame(study_id = "s1", n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz",
                  mean_pre_exp = 30, mean_pre_sd_exp = 6, mean_exp = 36, mean_sd_exp = 6,
                  mean_pre_nexp = 30, mean_pre_sd_nexp = 6, mean_nexp = 30, mean_sd_nexp = 6,
                  mean_change_exp = 6, mean_change_sd_exp = 2.7, mean_change_nexp = 0, mean_change_sd_nexp = 2.7,
                  r_pre_post_exp = 0.9, r_pre_post_nexp = 0.9)
  f <- .m1_f(d, "d")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f, fixed = TRUE), info = w)
  # the correlation read on the row's own SDs (r not entered): (36 + 36 - 2.7^2) / 72 = 0.899, the same
  f_own <- .m1_f(transform(d, r_pre_post_exp = NA, r_pre_post_nexp = NA), "d")
  expect_false(grepl("differ beyond chance", f_own, fixed = TRUE))
  # the SE of the change taken for its SD (2.7 / sqrt(40) = 0.43): d_z 6 / 0.43 = 13.95, 6.24 on the
  # SD of the scores, against 1. Since 2.0.3 E14 reads the endpoint and the change on their mean differences (eB3,
  # decided by the maintainer on 2026-12-07), 6 and 6 here, so it says nothing; the two change estimates, read at the
  # correlation entered, are compared with each other (eA2) and the error is named there. Re-pinned from "[DISCORDANT]
  # Endpoint and change estimates differ beyond chance: d = 1 (means_sd) and 13.95 (mean_change_sd), the change
  # estimate brought to the SD of the scores with the pre-post correlation of the row (0.90): 1 and 6.24"
  fe <- .m1_f(transform(d, mean_change_sd_exp = 0.43, mean_change_sd_nexp = 0.43), "d")
  expect_match(fe, "[DISCORDANT] Zero CI overlap between two change estimates - means_sd_pre_post and mean_change_sd",
               fixed = TRUE)
  expect_false(grepl("differ beyond chance", fe, fixed = TRUE))
  # the same SE taken for the SD of the change, r not entered: the row's own r, (36 + 36 - 0.43^2) / 72 = 0.9974, is
  # above what 40 participants give for a true correlation of 0.99 or less (E12's band). On 2.0.2 E14 compared the
  # pair unscaled and named that correlation in an [UNUSUAL] (Q-M1-6, eD-05). Since 2.0.3 nothing names this row:
  # E14 reads the md, the pre/post means route rests on the default correlation and the mean-change route on none,
  # so the two are not compared (eR). A loss of the rules of 2.0.3, put to the maintainer on 2026-12-07
  # (audit/2026-12-07-fausses-alertes-prepost/questions.md); pinned as it stands
  expect_gt((72 - 0.435^2) / 72, tanh(atanh(0.99) + qnorm(0.999) / sqrt(37)))
  fo <- .m1_f(transform(d, mean_change_sd_exp = 0.43, mean_change_sd_nexp = 0.43,
                        r_pre_post_exp = NA, r_pre_post_nexp = NA), "d")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fo, fixed = TRUE), info = w)
  # an SD of the change of 13 beside SDs of 6 and 6, r not entered and no baseline means: only within the rounding of
  # the integers (6.5 + 6.5 = 13), at a correlation of -0.85 at most, outside the band; with SDs of 6.1 no correlation
  # gives it (12.5 > 6.15 + 6.15). On 2.0.2 E14 compared the pair unscaled and named the SD of the change (cD-04).
  # Since 2.0.3 the endpoint and change md are 6 and 6 (no baseline difference) and nothing names it: the same loss,
  # pinned as it stands
  h <- data.frame(study_id = "s1", n_exp = 100, n_nexp = 100, pre_post_to_smd = "morris_dz",
                  mean_pre_sd_exp = 6, mean_exp = 36, mean_sd_exp = 6, mean_pre_sd_nexp = 6, mean_nexp = 30,
                  mean_sd_nexp = 6, mean_change_exp = 6, mean_change_sd_exp = 13, mean_change_nexp = 0,
                  mean_change_sd_nexp = 13)
  expect_lt((6.5^2 + 6.5^2 - 12.5^2) / (2 * 6.5 * 6.5), tanh(atanh(0) - qnorm(0.999) / sqrt(97)))
  h61 <- transform(h, mean_pre_sd_exp = 6.1, mean_sd_exp = 6.1, mean_pre_sd_nexp = 6.1, mean_sd_nexp = 6.1)
  expect_gt(12.5, 6.15 + 6.15)
  for (hh in list(h, h61)) {
    fh <- .m1_f(hh, "d")
    for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fh, fixed = TRUE), info = w)
  }
  # the default correlation alone (no r, no statistic of the change): the pair is not compared
  g <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_pre_exp = 10, mean_exp = 17, mean_pre_sd_exp = 4,
                  mean_sd_exp = 4, mean_pre_nexp = 10, mean_nexp = 10, mean_pre_sd_nexp = 4, mean_sd_nexp = 4)
  fg <- .m1_f(g, "d", pre_post_to_smd = "morris_dz")
  for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, fg, fixed = TRUE), info = w)
})

test_that("fD-04: E14 reads an endpoint and a change route under r, z and or on their d", {
  # endpoint d 1.0, change d -0.3 (baseline 12.61 against 10.01, SD 2), 20 / 20. Since 2.0.3 the pair is read on its
  # mean differences (eB3, decided by the maintainer on 2026-12-07): 2 and -0.6, the baseline difference 2.6, 2.59
  # once the rounding of the two printed baseline means is taken off (1a), 2.59 / sqrt(8 / 20) = 4.1 SEs of a
  # baseline difference (a Welch t on 38 df, normal equivalent 3.7, above 3.29), under every measure. Re-pinned:
  # the row had integer means 12 and 10 and printed "d = -0.3 and 1, a difference of 1.3"
  d <- data.frame(study_id = "a", n_exp = 20, n_nexp = 20, mean_exp = 12.01, mean_nexp = 10.01, mean_sd_exp = 2,
                  mean_sd_nexp = 2, mean_pre_exp = 12.61, mean_pre_nexp = 10.01, mean_pre_sd_exp = 2,
                  mean_pre_sd_nexp = 2, r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7)
  expect_gt(qnorm(pt(2.59 / sqrt(0.4), 38, lower.tail = FALSE), lower.tail = FALSE), 3.29)
  for (m in c("r", "z", "or")) {
    f <- .m1_f(d, m)
    lab <- if (m == "or") "or" else m
    expect_match(f, paste0("[DISCORDANT] Endpoint and change estimates differ beyond chance: ", lab, " = "), fixed = TRUE, info = m)
    expect_match(f, sprintf("(means_sd), md = -0.6 and 2, a difference of 2.6 (2.59 beyond the rounding of the printed values), %s times",
                            round(2.59 / sqrt(0.4), 1)), fixed = TRUE, info = m)
    for (w in .m1_four) expect_false(grepl(w, f, fixed = TRUE), info = paste(m, w))
  }
  # within chance (baseline 11.01: 0.99 / 0.632 = 1.6 SEs): nothing of the five under r, z, or
  for (m in c("r", "z", "or")) {
    f2 <- .m1_f(transform(d, mean_pre_exp = 11.01), m)
    for (w in c(.m1_four, "differ beyond chance")) expect_false(grepl(w, f2, fixed = TRUE), info = paste(m, w))
  }
})

test_that("fA-01: B5 allows the correction gap on a table with an empty exposed cell entered by its proportions, phi or chi-square", {
  # 0 / 121 against 7 / 52, baseline risk 0.13: corrected rd 7.5 / 53 - 0.5 / 122 = 0.13741, under
  # the bound 0.13 + 0.005 + 0.5 / 53 = 0.14443 (the cells route says nothing on it). The phi of
  # the table is -847 / sqrt(121 x 52 x 7 x 166) = -0.31325, printed -0.3132 (the most negative phi
  # its margins admit, so -0.3133 is beyond it)
  rows <- list(
    prop = data.frame(study_id = "prop", prop_cases_exp = 0, prop_cases_nexp = 0.1346, n_exp = 121, n_nexp = 52,
                      baseline_risk = 0.13),
    phi = data.frame(study_id = "phi", phi = -0.3132, n_exp = 121, n_nexp = 52, n_cases = 7, n_controls = 166,
                     baseline_risk = 0.13),
    chisq = data.frame(study_id = "chisq", chisq = 16.975, reverse_chisq = TRUE, n_exp = 121, n_nexp = 52,
                       n_cases = 7, n_controls = 166, baseline_risk = 0.13),
    # the same table by the p-value of its chi-square, pchisq(173 x 0.31325^2, 1, lower.tail = FALSE) =
    # 3.79e-05 (eH-02 of the verification of 2026-11-23: the third route the gap is granted to)
    chisq_pval = data.frame(study_id = "chisq_pval", chisq_pval = 3.79e-05, reverse_chisq_pval = TRUE, n_exp = 121,
                            n_nexp = 52, n_cases = 7, n_controls = 166, baseline_risk = 0.13))
  for (k in names(rows)) {
    s <- .m1_s(rows[[k]], "nnt")
    expect_equal(s$es_crude, 1 / (7.5 / 53 - 0.5 / 122), tolerance = 1e-3, info = k)
    expect_false(grepl("Minimum possible NNT", s$flags_crude, fixed = TRUE), info = k)
  }
  # beside a baseline risk the table cannot have (0.10: bound 0.10 + 0.005 + 0.0094 = 0.114) it is named
  bad <- transform(rows$prop, baseline_risk = 0.10)
  expect_match(.m1_f(bad, "nnt"), "[INVALID] Minimum possible NNT", fixed = TRUE)
})

test_that("fF-01: the direction of a logistic-regression row is read on the ratio the route read", {
  # rr 3 with reverse_rr, an odds ratio of 0 kept under correct_inputs = FALSE: the route reads the
  # RR (an OR of 0 is no ratio), so the NNT before reversal is -5 (harm side, bound 1 / 0.9)
  d <- data.frame(study_id = "a", n_exp = 100, n_nexp = 100, baseline_risk = 0.1, rr = 3, logreg_t = 2.5,
                  reverse_rr = TRUE, or = 0)
  s <- .m1_s(d, "nnt", correct_inputs = FALSE)
  expect_equal(s$info_used_crude, "logreg_t")
  expect_false(grepl("Minimum possible NNT", s$flags_crude, fixed = TRUE))
  o <- .m1_q(convert_df(data.frame(n_exp = 100, n_nexp = 100, rr = 1.5, or = 0, logreg_t = 1.62, reverse_rr = TRUE),
                        measure = "logor", correct_inputs = FALSE, verbose = FALSE))
  expect_identical(attr(o, "logreg_ratio_read"), "rr")
  expect_true(.route_reversed("logreg_t", attr(o, "raw_data"), 1L, ratio_read = attr(o, "logreg_ratio_read")))
  # an object without the record keeps the rule read on the columns
  expect_false(.route_reversed("logreg_t", attr(o, "raw_data"), 1L))
})

test_that("fE-01: the note of the row's own correlation does not advise an r the estimate of the row does not read", {
  # mdw, the estimate from the SD of the change (11.832 / sqrt(30) = 2.160, no correlation)
  d <- data.frame(n_exp = 30, mean_pre_exp = 50, mean_pre_sd_exp = 10, mean_exp = 45, mean_sd_exp = 10,
                  mean_change_exp = -5, mean_change_sd_exp = 11.832)
  s <- .m1_s(d, "mdw")
  expect_equal(s$info_used_crude, "mean_change_sd_single_group")
  expect_equal(s$se_crude, 11.832 / sqrt(30), tolerance = 1e-6)
  expect_false(grepl("passes it to the calculation", s$flags_crude, fixed = TRUE))
  expect_match(s$flags_crude, "[INFO] Pre-post correlation of this row from its own data: 0.30 (pre/post SDs and the SD of the change) - the estimate of this row (from mean_change_sd_single_group) uses no correlation",
               fixed = TRUE)
  # passing it moves nothing
  s2 <- .m1_s(transform(d, r_pre_post_exp = 0.3), "mdw")
  expect_equal(s2$se_crude, s$se_crude, tolerance = 1e-12)
  # where the pre/post means give the estimate (dw, bonett), the note keeps its advice
  sd <- .m1_s(d, "dw")
  expect_match(sd$flags_crude, "r_pre_post_exp = 0.30 passes it to the calculation", fixed = TRUE)
})

test_that("fE-06: a p-value the route of a row reads at a bound value is named", {
  # mdw, the change -12 with p = 0.001: SE 12 / qt(0.9995, 29) = 3.279, the true one 2.16
  d <- data.frame(study_id = "A", n_exp = 30, mean_pre_exp = 50, mean_pre_sd_exp = 10, mean_exp = 38, mean_sd_exp = 10,
                  mean_change_exp = -12, mean_change_pval_exp = 0.001)
  s <- .m1_s(d, "mdw")
  expect_equal(s$se_crude, 12 / qt(0.9995, 29), tolerance = 1e-6)
  expect_match(s$flags_crude, "[INFO] 'mean_change_pval_exp' = 0.001 sets the standard error of this row: if the study printed p < 0.001, the value is a bound and the standard error is too large",
               fixed = TRUE)
  # the sisters: a mean difference with its p-value (the SE), a Student t's p-value (the effect)
  md <- data.frame(study_id = "m", md = 5, md_pval = 0.001, n_exp = 30, n_nexp = 30)
  expect_match(.m1_f(md, "md"), "[INFO] 'md_pval' = 0.001 sets the standard error of this row", fixed = TRUE)
  tp <- data.frame(study_id = "t", student_t_pval = 0.0005, n_exp = 30, n_nexp = 30)
  expect_match(.m1_f(tp, "g"), "[INFO] 'student_t_pval' = 0.0005 sets the effect size of this row: if the study printed p < 0.0005, the value is a bound and the effect size is too close to no effect",
               fixed = TRUE)
  # an exact p-value (0.003) is not named, and no estimate moves
  expect_false(grepl("is a bound", .m1_f(transform(d, mean_change_pval_exp = 0.003), "mdw"), fixed = TRUE))
})
