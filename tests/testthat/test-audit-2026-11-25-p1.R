# Fifth fix round of the broad audit of 59f8bb0 (verification of 2026-11-25, findings d), corrector P1: the
# checks after the computation, E14 and the magnitude of a mean difference. One block per finding (or per
# group of one cause); every block fails on verif4/tree_fix4 (the tree before the round) and passes on the
# working tree, except the guard pins of question 8 (dH-03, dH-05, dH-06) and of dH-08, which pass on both
# and fail on their mutation. Expected values are computed by hand in the comments.
skip_on_cran()

.p1_q <- function(e) suppressWarnings(suppressMessages(e))
# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.p1_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.p1_o <- function(df, measure, ...) .p1_q(convert_df(df, measure = measure, verbose = FALSE, ...))
.p1_s <- function(df, measure, ..., fo = .p1_gap) .p1_q(summary(.p1_o(df, measure, ...), flags = TRUE, flag_options = fo))
.p1_f <- function(df, measure, scope = "crude", ...) {
  s <- .p1_s(df, measure, ...)
  f <- s[[paste0("flags_", scope)]]
  if (is.null(f)) f <- s$flags
  f[is.na(f)] <- ""
  as.character(f)
}
.p1_msgs <- function(f) trimws(strsplit(f, "; ", fixed = TRUE)[[1]])
.p1_four <- c("High dispersion", "Large min-max difference", "Low CI overlap", "Zero CI overlap",
              "Large difference between")
.p1_none <- function(f, words = .p1_four) {
  for (w in words) expect_false(grepl(w, f, fixed = TRUE), info = w)
}
# messages of the checks of one estimand that name a route
.p1_names <- function(f, route) {
  m <- .p1_msgs(f)
  any(grepl("[DISCORDANT]", m, fixed = TRUE) & grepl(route, m, fixed = TRUE))
}

test_that("dF-02: under md a row of mixed dispersions is read as the route that computed it", {
  # mean changes 30 / 0, change SD 8 in one group and its SE 8 / sqrt(30) in the other (30 per group): the
  # route that computed the row is mean_change_sd on SDs 8 and 8; at the default r 0.8 the SD of the scores
  # is 8 / sqrt(2 x 0.2) = 12.649, and 30 / 12.649 = 2.37 SDs, under 3: no message, as with two SDs (the SD
  # its SE implies, 8, gave 3.75)
  d <- data.frame(study_id = "s", n_exp = 30, n_nexp = 30, mean_change_exp = 30, mean_change_nexp = 0,
                  mean_change_sd_exp = 8, mean_change_se_nexp = 8 / sqrt(30))
  expect_lt(30 / (8 / sqrt(0.4)), 3)
  o <- .p1_o(d, "md")
  expect_identical(as.character(.p1_q(summary(o))$info_used_crude), "mean_change_se")
  expect_true(isTRUE(attr(o, "mixed_dispersion")$rows$mean_change_se))
  expect_false(grepl("Large mean difference", .p1_f(d, "md"), fixed = TRUE))
  d2 <- transform(d, mean_change_se_nexp = NA, mean_change_sd_nexp = 8)
  expect_false(grepl("Large mean difference", .p1_f(d2, "md"), fixed = TRUE))
  # endpoint means 40 / 10, SD 14 in 20 and SE 6 / sqrt(80) in 80: pooled SD sqrt((19 x 196 + 79 x 36) / 98)
  # = 8.187, 30 / 8.187 = 3.66 SDs, a message as with two SDs (the Welch SE gave 12.81 and none)
  sp <- sqrt((19 * 196 + 79 * 36) / 98)
  e <- data.frame(study_id = "s", n_exp = 20, n_nexp = 80, mean_exp = 40, mean_nexp = 10,
                  mean_sd_exp = 14, mean_se_nexp = 6 / sqrt(80))
  fe <- .p1_f(e, "md")
  expect_match(fe, sprintf("[UNUSUAL] Large mean difference: |md| = 30 is %s standard deviations (SD = %s, the SD of the scores pooled over the two groups, from the same route)",
                           round(30 / sp, 2), signif(sp, 3)), fixed = TRUE)
  expect_match(fe, "(from means_se)", fixed = TRUE)
  # an endpoint md of 3 (SD 12) beside changes 4 and 5, mixed: -1 / 12.649 = -0.079 SDs of the scores, under
  # the 0.1 of the direction guard: no Direction disagreement
  g <- data.frame(study_id = "s", n_exp = 30, n_nexp = 30, mean_exp = 13, mean_nexp = 10, mean_sd_exp = 12,
                  mean_sd_nexp = 12, mean_change_exp = 4, mean_change_nexp = 5,
                  mean_change_sd_exp = 8, mean_change_se_nexp = 8 / sqrt(30))
  expect_lt(abs(-1 / (8 / sqrt(0.4))), 0.1)
  expect_false(grepl("Direction disagreement", .p1_f(g, "md"), fixed = TRUE))
})

test_that("dF-02 (sister): the two standardizations of a mean change are read on a row of mixed dispersions", {
  # changes 6 (SD 6) and 0 (SE 2 / sqrt(30), an SD of 2), 30 per group, r 0.8 by default: each arm by its own
  # SD 6 / 6 x sqrt(0.4) = 0.632, one SD pooled sqrt((29 x 36 + 29 x 4) / 58) = 4.472, 6 / 4.472 x sqrt(0.4)
  # = 0.849: they differ by 0.216, above 0.2, as on the same row with two SDs
  d <- data.frame(study_id = "s", n_exp = 30, n_nexp = 30, mean_change_exp = 6, mean_change_nexp = 0,
                  mean_change_sd_exp = 6, mean_change_se_nexp = 2 / sqrt(30))
  v1 <- 6 / 6 * sqrt(0.4); v2 <- 6 / sqrt((29 * 36 + 29 * 4) / 58) * sqrt(0.4)
  expect_gt(v2 - v1, 0.2)
  f <- .p1_f(d, "d")
  expect_match(f, sprintf("[INFO] Standardizations disagree: d = %s with each arm standardized by its own SD (pool_sd = FALSE, from mean_change_se), %s with one SD pooled across arms",
                          formatC(v1, digits = 3, format = "fg", flag = "#"), formatC(v2, digits = 3, format = "fg", flag = "#")),
               fixed = TRUE)
  f2 <- .p1_f(transform(d, mean_change_se_nexp = NA, mean_change_sd_nexp = 2), "d")
  expect_match(f2, "(pool_sd = FALSE, from mean_change_sd)", fixed = TRUE)
})

test_that("dF-04: under morris_dz the change route of a row of mixed dispersions is brought to the SD of the scores", {
  # endpoint d 5 / 10 = 0.5; changes 10 (SD 2) and 0 (SE 2 / sqrt(40), an SD of 2), r 0.8 entered: d_z 10 / 2
  # = 5, brought to the SD of the scores 5 x sqrt(2 x 0.2) = 3.162, against 0.5: 2.66 for a chance of
  # sqrt(2 / 40) = 0.224, 11.9 times (the SE of the change entered as its SD), as on the row with two SDs
  d <- data.frame(study_id = "s", n_exp = 40, n_nexp = 40, mean_exp = 55, mean_nexp = 50, mean_sd_exp = 10,
                  mean_sd_nexp = 10, mean_change_exp = 10, mean_change_nexp = 0, r_pre_post_exp = 0.8,
                  r_pre_post_nexp = 0.8, mean_change_sd_exp = 2, mean_change_se_nexp = 2 / sqrt(40))
  z <- (5 * sqrt(0.4) - 0.5) / sqrt(2 / 40)
  f <- .p1_f(d, "d", pre_post_to_smd = "morris_dz")
  expect_match(f, sprintf("[DISCORDANT] Endpoint and change estimates differ beyond chance: d = 0.5 (means_sd) and 5 (mean_change_se), the change estimate brought to the SD of the scores with the pre-post correlation of the row (0.80): 0.5 and 3.162, a difference of 2.66, %s times",
                          round(z, 1)), fixed = TRUE)
})

test_that("dD-03: the pre/post means route is brought to the SD of the scores with the r it was computed with, whatever the row's own", {
  # 200 per group, SDs 6, change 6 (SD 6: own r 0.5) and 0 (SD 0.5: own r 0.9965, above E12's band at n =
  # 200, tanh(atanh(0.99) + qnorm(0.999) / sqrt(197)) = 0.9936). The pre/post means route d_z at the default
  # 0.8, 6 / sqrt(72 - 57.6) = 1.581, brought back with that 0.8: 1.581 x sqrt(0.4) = 1, the endpoint d 6 / 6
  d <- data.frame(n_exp = 200, n_nexp = 200, pre_post_to_smd = "morris_dz", mean_pre_exp = 30, mean_pre_sd_exp = 6,
                  mean_exp = 36, mean_sd_exp = 6, mean_change_exp = 6, mean_change_sd_exp = 6, mean_pre_nexp = 30,
                  mean_pre_sd_nexp = 6, mean_nexp = 30, mean_sd_nexp = 6, mean_change_nexp = 0, mean_change_sd_nexp = 0.5)
  expect_gt((72 - 0.25) / 72, tanh(atanh(0.99) + qnorm(0.999) / sqrt(197)))
  expect_equal(6 / sqrt(72 - 2 * 0.8 * 36) * sqrt(0.4), 1)
  for (m in c("d", "g")) {
    expect_false(grepl("differ beyond chance", .p1_f(d, m), fixed = TRUE), info = m)
  }
})

test_that("dD-01: the correlation of the rescaling is printed with the decimals that give the scaled value back", {
  # SDs 12.13, change -2 (SD 1.23) and 0 (SD 1.23), 40 per group: own r 1 - 1.23^2 / (2 x 12.13^2) = 0.994859.
  # The scaled value -2 / 1.23 x sqrt(2 (1 - r)) = -0.1649 is given back by 0.99486 and not by 0.9949
  # (-0.1646) nor 0.99 (-0.2300)
  r <- 1 - 1.23^2 / (2 * 12.13^2)
  v <- signif(-2 / 1.23 * sqrt(2 * (1 - r)), 4)
  sc <- function(x) signif(-2 / 1.23 * sqrt(2 * (1 - x)), 4)
  expect_equal(sc(0.99486), v)
  expect_false(sc(0.9949) == v)
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the endpoint
  # enters as its Cohen's d, (95 - 85) / 12.13 = 0.8244)
  d <- data.frame(n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz", cohen_d = 0.8244, mean_sd_exp = 12.13,
                  mean_sd_nexp = 12.13, mean_change_exp = -2, mean_change_sd_exp = 1.23,
                  mean_change_nexp = 0, mean_change_sd_nexp = 1.23, mean_pre_sd_exp = 12.13, mean_pre_sd_nexp = 12.13)
  f <- .p1_f(d, "d")
  expect_match(f, sprintf("with the pre-post correlation of the row (0.99486): %s and 0.8244", v), fixed = TRUE)
  # an entered correlation is printed as entered (0.994 gives back -2 / 1.33 x sqrt(0.012) = -0.1647)
  d2 <- transform(d, r_pre_post_exp = 0.994, r_pre_post_nexp = 0.994, mean_change_sd_exp = 1.33,
                  mean_change_sd_nexp = 1.33)
  expect_match(.p1_f(d2, "d"), sprintf("with the pre-post correlation of the row (0.994): %s and 0.8244",
                                       signif(-2 / 1.33 * sqrt(0.012), 4)), fixed = TRUE)
  d3 <- transform(d, r_pre_post_exp = 0.855, r_pre_post_nexp = 0.855, mean_change_sd_exp = 6.53,
                  mean_change_sd_nexp = 6.53)
  expect_match(.p1_f(d3, "d"), "with the pre-post correlation of the row (0.855)", fixed = TRUE)
  # the helper: two decimals for a value they give exactly
  expect_identical(.r_scale_txt(c(0.8, 0.5, 0.994, 1, NA), 0.3), c("0.80", "0.50", "0.994", NA, NA))
})

test_that("dD-02: a group whose correlation is unknown does not borrow the other group's", {
  # 400 per group, endpoint 55 / 50 (SD 10): d 0.5. Changes 10 (SD 4.899: true r 0.88, entered) and 5 (SD
  # 11.75: true r 0.31, not entered, no baseline SD): the change d at the SD of the scores is 10 / 4.899 x
  # sqrt(0.24) - 5 / 11.75 x sqrt(1.38) = 1 - 0.5 = 0.5. Borrowing 0.88 for the second group gave
  # 1 - 5 / 11.75 x sqrt(0.24) = 0.79, 4.1 times the chance sqrt(2 / 400): not compared now
  d <- data.frame(study_id = "s", n_exp = 400, n_nexp = 400, pre_post_to_smd = "morris_dz", mean_exp = 55,
                  mean_sd_exp = 10, mean_nexp = 50, mean_sd_nexp = 10, mean_change_exp = 10,
                  mean_change_sd_exp = 4.899, mean_change_nexp = 5, mean_change_sd_nexp = 11.75,
                  r_pre_post_exp = 0.88)
  expect_gt((1 - 5 / 11.75 * sqrt(0.24) - 0.5) / sqrt(2 / 400), 3.29)
  expect_lt(abs(10 / 4.899 * sqrt(0.24) - 5 / 11.75 * sqrt(1.38) - 0.5), 0.01)
  o <- .p1_o(d, "d")
  expect_identical(unlist(attr(o, "r_pre_post_entered")), c(exp = TRUE, nexp = FALSE))
  expect_false(grepl("differ beyond chance", .p1_q(summary(o, flags = TRUE, flag_options = .p1_gap))$flags_crude, fixed = TRUE))
  # with both correlations entered the pair is compared: the SE of the second change entered as its SD
  # (11.75 / sqrt(400) = 0.5875) gives 1 - 5 / 0.5875 x sqrt(1.38) = -9
  e <- transform(d, r_pre_post_nexp = 0.31, mean_change_sd_nexp = 0.5875)
  expect_match(.p1_f(e, "d"), "(0.88 and 0.31 in the two groups)", fixed = TRUE)
  expect_match(.p1_f(e, "d"), "Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_false(grepl("differ beyond chance", .p1_f(transform(d, r_pre_post_nexp = 0.31), "d"), fixed = TRUE))
})

test_that("dD-04: the change route is brought to the SD of the scores group by group, a group out of E12's band left as it stands", {
  # 300 per group, baseline SDs 10.35 / 10.92, endpoints 59.74 (10.97) / 49.62 (10.89): d 0.926. Changes 10.04
  # (SD 5.9: own r (10.35^2 + 10.97^2 - 5.9^2) / (2 x 10.35 x 10.97) = 0.848, inside the band) and -0.03 (SD
  # 0.75: own r 0.9976, above it). The exposed group with its r, the other as it stands:
  # 10.04 / 5.9 x sqrt(2 x 0.152) - (-0.03 / 0.75) = 0.98, 0.6 times the chance sqrt(2 / 300): no message.
  # Re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation (f2 with its means
  # is named on its md, 20.11 against 10.12, without the correlation of either group, and f3 with its means is silent,
  # a cost the maintainer is asked about), so the endpoint enters as its Cohen's d 0.93
  d <- data.frame(n_exp = 300, n_nexp = 300, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 10.35, mean_pre_sd_nexp = 10.92,
                  cohen_d = 0.93, mean_sd_exp = 10.97, mean_sd_nexp = 10.89,
                  mean_change_exp = 10.04, mean_change_sd_exp = 5.9, mean_change_nexp = -0.03, mean_change_sd_nexp = 0.75)
  re <- (10.35^2 + 10.97^2 - 5.9^2) / (2 * 10.35 * 10.97)
  rn <- (10.92^2 + 10.89^2 - 0.75^2) / (2 * 10.92 * 10.89)
  band <- tanh(atanh(0.99) + qnorm(0.999) / sqrt(297))
  expect_lt(re, band); expect_gt(rn, band)
  dsc <- 10.04 / 5.9 * sqrt(2 * (1 - re)) + 0.03 / 0.75
  d_end <- (59.74 - 49.62) / sqrt((10.97^2 + 10.89^2) / 2)
  expect_lt(abs(dsc - d_end) / sqrt(2 / 300), 3.29)
  expect_false(grepl("differ beyond chance", .p1_f(d, "d"), fixed = TRUE))
  # the change of the exposed group taken from another outcome (20.08): the exposed group brought back, the
  # other as it stands, an [UNUSUAL] that names the non-exposed group only
  f2 <- .p1_f(transform(d, mean_change_exp = 20.08), "d")
  expect_match(f2, "[UNUSUAL] Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_match(f2, "brought to the SD of the scores with the pre-post correlation of the exposed group (", fixed = TRUE)
  expect_match(f2, "), the non-exposed group as it stands: ", fixed = TRUE)
  expect_match(f2, "own data, 0.99764 (non-exposed group), is above what a sample of this size gives for a true correlation of 0.99 or less, so that group is compared as it stands",
               fixed = TRUE)
  expect_false(grepl("(exposed group), is above", f2, fixed = TRUE))
  # under pool_sd = TRUE one SD of the change is pooled over the two groups: the route is compared as it stands
  f3 <- .p1_f(d, "d", pool_sd = TRUE)
  expect_match(f3, "so the change estimate is compared as it stands", fixed = TRUE)
})

test_that("dA-01: a value a median route gives back takes the exemptions of the median routes", {
  # quartiles and range of 9 / 9, no means: the r of med_quarts (-0.2333 [-0.7068, 0.3472]) printed -0.23
  # [-0.71, 0.35] and typed 'r'. The pair read is med_quarts / med_min_max, which E1, E2b and E3 do not compare
  u <- data.frame(study_id = "s034", n_exp = 9, n_nexp = 9, min_exp = 23.1, q1_exp = 38.1, med_exp = 39.3,
                  q3_exp = 49.4, max_exp = 52.1, min_nexp = 40.5, q1_nexp = 42.7, med_nexp = 46.4, q3_nexp = 47.1,
                  max_nexp = 61.5, user_es_crude = -0.23, user_ci_lo_crude = -0.71, user_ci_up_crude = 0.35,
                  user_es_original_measure_crude = "r")
  rq <- .p1_q(es_from_med_quarts(q1_exp = 38.1, med_exp = 39.3, q3_exp = 49.4, q1_nexp = 42.7, med_nexp = 46.4,
                                 q3_nexp = 47.1, n_exp = 9, n_nexp = 9))
  expect_equal(round(rq$r, 2), -0.23)
  f <- .p1_f(u, "r")
  .p1_none(f)
  # a d printed by the review from the endpoint means (0.85 [0.37, 1.34], typed 'd'), given back by med_quarts
  # (0.85335) before means_sd (0.85446), on a row of two plans: not opposed to med_min_max (1.009)
  row2 <- data.frame(n_exp = 61L, n_nexp = 24L, mean_exp = 58.8, mean_nexp = 50.3, mean_sd_exp = 10.6, mean_sd_nexp = 8,
                     md = 8.5, md_sd = 9.9, md_se = 2.4, md_ci_lo = 3.8, md_ci_up = 13.3, md_pval = 0.001,
                     student_t = 3.58, student_t_pval = 0.001, min_exp = 39.2, q1_exp = 50.8, med_exp = 59.3,
                     q3_exp = 66.7, max_exp = 77.4, min_nexp = 37, q1_nexp = 44.5, med_nexp = 50.1, q3_nexp = 54.1,
                     max_nexp = 68.8, mean_change_exp = 10.1, mean_change_nexp = 2.2, mean_change_sd_exp = 8.8,
                     mean_change_sd_nexp = 6.3, r_pre_post_exp = 0.61, r_pre_post_nexp = 0.72, paired_t_exp = 8.96,
                     paired_t_nexp = 1.74, ancova_mean_exp = 58.7, ancova_mean_nexp = 50.6, ancova_mean_sd_pooled = 7.7,
                     ancova_md = 8.1, ancova_md_sd = 7.7, ancova_md_se = 1.9, ancova_md_ci_lo = 4.4, ancova_md_ci_up = 11.8,
                     ancova_t = 4.34, ancova_f = 18.86, cov_outcome_r = 0.63, n_cov_ancova = 1,
                     user_es_crude = 0.85, user_ci_lo_crude = 0.37, user_ci_up_crude = 1.34,
                     user_es_original_measure_crude = "d", study_id = "s1")
  f2 <- .p1_f(row2, "g")
  expect_false(.p1_names(f2, "user_input_crude"))
  expect_false(grepl("two estimates from medians", f2, fixed = TRUE))
})

test_that("dA-03: a value a route gives back is left out of the pairs of one plan, where that route is", {
  # 106 / 21, endpoints 58.9 (9.8) / 51.3 (7.0), baselines 48.1 (9) / 51 (8): the md of means_sd 7.6 [3.95,
  # 11.25] printed 7.6 [4.0, 11.2] typed 'md'. Under g the user route converts it with the SD its interval
  # implies under equal variances (7.69), means_sd with the pooled SD (9.41): two conversions of one md
  d <- data.frame(study_id = "s019", n_exp = 106L, n_nexp = 21L, mean_exp = 58.9, mean_nexp = 51.3, mean_sd_exp = 9.8,
                  mean_sd_nexp = 7, mean_pre_exp = 48.1, mean_pre_nexp = 51, mean_pre_sd_exp = 9, mean_pre_sd_nexp = 8,
                  user_es_crude = 7.6, user_ci_lo_crude = 4.0, user_ci_up_crude = 11.2, user_es_original_measure_crude = "md")
  sp <- sqrt((105 * 9.8^2 + 20 * 7^2) / 125)
  sd_u <- (11.2 - 4) / (2 * qnorm(0.975)) / sqrt(1 / 106 + 1 / 21)
  expect_gt(abs(sp - sd_u), 1)
  for (m in c("g", "d", "r", "z")) {
    expect_false(.p1_names(.p1_f(d, m), "user_input_crude"), info = m)
  }
})

test_that("dA-04: on a row split by data type, a value of no known plan is in no pair of one plan", {
  # 280 / 227, a 2x2 of the endpoint (115/280 against 81/227), endpoint and pre/post means, r 0.49 / 0.48
  # entered, and the change g printed by the review (0.11 [-0.07, 0.29], standardized by the mean of the
  # baseline and endpoint SDs, which no route gives back): under or the minimum and the maximum are the 2x2
  # and means_sd. The value is a change estimate, not an endpoint one, and agrees with the change plan
  d <- data.frame(study_id = "s4", n_exp = 280, n_nexp = 227, n_cases_exp = 115, n_cases_nexp = 81,
                  mean_exp = 51.57, mean_sd_exp = 10.19, mean_nexp = 50.98, mean_sd_nexp = 10.42,
                  mean_pre_exp = 49.76, mean_pre_sd_exp = 10.42, mean_pre_nexp = 50.26, mean_pre_sd_nexp = 9.90,
                  r_pre_post_exp = 0.49, r_pre_post_nexp = 0.48, user_es_crude = 0.11, user_ci_lo_crude = -0.07,
                  user_ci_up_crude = 0.29, user_es_original_measure_crude = "g")
  for (m in c("or", "g")) {
    f <- .p1_f(d, m)
    expect_false(.p1_names(f, "user_input_crude"), info = m)
    expect_false(grepl("two endpoint estimates - means_sd and user_input_crude", f, fixed = TRUE), info = m)
  }
})

test_that("dF-01: the SD of an adjusted mean difference entered with cov_outcome_r is named as for ancova_md_se", {
  # md 30, SE 8 sqrt(2 / 30) = 2.0656, 30 per group, R 0.5: the SD the SE and the sizes give is 8, the SD of
  # the d of the route 8 / sqrt(1 - 0.25) = 9.2376, and 30 / 9.2376 = 3.25 SDs
  d <- data.frame(study_id = "s", n_exp = 30, n_nexp = 30, user_es_adj = 30, user_se_adj = 8 * sqrt(2 / 30),
                  user_es_original_measure_adj = "md", cov_outcome_r = 0.5, n_cov_ancova = 1)
  f <- .p1_f(d, "md", scope = "adjusted")
  expect_match(f, sprintf("|md| = 30 is %s standard deviations (SD = %s, the SD of the scores pooled over the two groups, from the same route)",
                          round(30 / (8 / sqrt(0.75)), 2), signif(8 / sqrt(0.75), 3)), fixed = TRUE)
  expect_false(grepl("from its standard error", f, fixed = TRUE))
  # without cov_outcome_r the route gives no d: the SD its SE gives, 8
  f2 <- .p1_f(transform(d, cov_outcome_r = NA), "md", scope = "adjusted")
  expect_match(f2, "|md| = 30 is 3.75 standard deviations (SD = 8 from its standard error and the group sizes)",
               fixed = TRUE)
})

test_that("dH-04: E2 does not oppose two median routes under d, g, r and z, and still does under md", {
  # quartiles and range of 500 / 500 (an asymmetric exposed group): the md of the quartiles (Luo) 0.154
  # against -2.891 by the range, two intervals that do not overlap; under g the two d divide by two rebuilt SDs
  d <- data.frame(study_id = "m2", n_exp = 500, n_nexp = 500, q1_exp = 10, med_exp = 12, q3_exp = 20, min_exp = 5,
                  max_exp = 40, q1_nexp = 10, med_nexp = 15, q3_nexp = 17, min_nexp = 5, max_nexp = 40)
  for (m in c("g", "d", "r", "z")) {
    expect_false(grepl("Zero CI overlap", .p1_f(d, m), fixed = TRUE), info = m)
  }
  expect_match(.p1_f(d, "md"), "[DISCORDANT] Zero CI overlap between min and max estimates - min: med_min_max, max: med_quarts",
               fixed = TRUE)
})

test_that("dF-03, dH-02: the page of summary() says how a method without a d and a means / medians pair without an md are read", {
  # the sources of the package loaded (an installed package has none)
  f <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", "functions_summary.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- readLines(f, warn = FALSE)
  smd <- src[grepl("^#' \\| `smd_max`", src)]
  expect_length(smd, 1L)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the page no longer
  # says which SD divides a mean difference, nor on which scale a means / medians pair is
  # compared. The messages say it, pinned in test-audit-2026-11-22-m1.R and -qh.R
  expect_match(smd, "Largest absolute d or g, and largest mean difference in SDs", fixed = TRUE)
  gap <- src[grepl("^#' \\| `estimand_gap_z`", src)]
  expect_length(gap, 1L)
  expect_match(gap, "Comparison of two estimates that measure different things (see below)", fixed = TRUE)
  expect_false(grepl("for the means against the medians, on their d under r, z and or otherwise", gap, fixed = TRUE))
})

test_that("dH-08: convert_df() writes the record of the correlations entered, and the row of eD-04 keeps its message", {
  # guard pin of the writer (it passes on the tree before the round and fails when convert_df() does not
  # write the record): no pre/post means, r 0.80 typed in both groups, the change d_z 6 / 3.79 brought back
  # with it, 1.583 x sqrt(0.4) = 1.001, against the endpoint d 1 / 6: 0.835 / sqrt(2 / 40) = 3.7 times
  d <- data.frame(n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz", mean_exp = 31, mean_sd_exp = 6,
                  mean_nexp = 30, mean_sd_nexp = 6, mean_change_exp = 6, mean_change_sd_exp = 3.79,
                  mean_change_nexp = 0, mean_change_sd_nexp = 3.79, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  o <- .p1_o(d, "d")
  rec <- attr(o, "r_pre_post_entered")
  expect_true(is.data.frame(rec))
  expect_identical(unlist(rec), c(exp = TRUE, nexp = TRUE))
  z <- (6 / 3.79 * sqrt(0.4) - 1 / 6) / sqrt(2 / 40)
  expect_match(.p1_q(summary(o, flags = TRUE, flag_options = .p1_gap))$flags_crude,
               sprintf("(0.80): 0.1667 and 1.001, a difference of 0.835, %s times", round(z, 1)), fixed = TRUE)
})

test_that("dH-03: the words of the plan of the medians", {
  # guard pin (question 8): quartiles, range and changes of 500 / 500 under md, the pair of one plan named
  # as two estimates from medians
  d <- data.frame(study_id = "m2", n_exp = 500, n_nexp = 500, q1_exp = 10, med_exp = 12, q3_exp = 20, min_exp = 5,
                  max_exp = 40, q1_nexp = 10, med_nexp = 15, q3_nexp = 17, min_nexp = 5, max_nexp = 40,
                  mean_change_exp = 3, mean_change_sd_exp = 9, mean_change_nexp = 0, mean_change_sd_nexp = 9)
  expect_match(.p1_f(d, "md"), "[DISCORDANT] Zero CI overlap between two estimates from medians - med_min_max and med_quarts",
               fixed = TRUE)
})

test_that("dH-05: the record of the correlations entered when only the exposed group's is entered", {
  # guard pin (question 8): 400 per group, SDs 10, changes 12 and 9 (SD 10: own r 0.5 in each group), r 0.5
  # entered for the exposed group only. Endpoint d (62 - 50 - 9) / 10 = 0.3; changes brought back with 0.5
  # (entered) and 0.5 (own): 1.2 - 0.9 = 0.3. Read as entered, the second group's default 0.8 gave
  # 1.2 - 0.9 x sqrt(0.4) = 0.63
  d <- data.frame(study_id = "r1", n_exp = 400, n_nexp = 400, pre_post_to_smd = "morris_dz", mean_pre_exp = 50,
                  mean_pre_sd_exp = 10, mean_exp = 62, mean_sd_exp = 10, mean_pre_nexp = 50, mean_pre_sd_nexp = 10,
                  mean_nexp = 59, mean_sd_nexp = 10, mean_change_exp = 12, mean_change_sd_exp = 10, mean_change_nexp = 9,
                  mean_change_sd_nexp = 10, r_pre_post_exp = 0.5, r_pre_post_nexp = NA)
  o <- .p1_o(d, "d")
  expect_identical(unlist(attr(o, "r_pre_post_entered")), c(exp = TRUE, nexp = FALSE))
  expect_false(grepl("differ beyond chance", .p1_q(summary(o, flags = TRUE, flag_options = .p1_gap))$flags_crude, fixed = TRUE))
})

test_that("dH-06: the cap of the group sizes the chance gap of a median route reads, on both groups", {
  # guard pin (question 8): 2000 per group, means 16.35 / 12.2 (SD 5), quartiles 12/16/19 and 9/12/16: md 4.15
  # from the means, 3.3 from the quartiles (Luo), a gap of 0.85. Each group read at 100: 0.85 / (5 sqrt(2 /
  # 100) x 0.394) = 3.05 times, under 3.29
  d <- data.frame(study_id = "c", n_exp = 2000, n_nexp = 2000, mean_exp = 16.35, mean_sd_exp = 5, mean_nexp = 12.2,
                  mean_sd_nexp = 5, q1_exp = 12, med_exp = 16, q3_exp = 19, q1_nexp = 9, med_nexp = 12, q3_nexp = 16)
  expect_lt(0.85 / (5 * sqrt(2 / 100) * 0.394), 3.29)
  for (m in c("g", "md")) {
    expect_false(grepl("differ beyond chance", .p1_f(d, m), fixed = TRUE), info = m)
  }
})
