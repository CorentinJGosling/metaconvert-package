# Fourth fix round of the broad audit of 59f8bb0 (verification of 2026-11-23, findings e), corrector
# N1: the checks after the computation, E14 and the magnitude of a mean difference. One block per
# finding (or per group of one cause); every block fails on verif3/tree_fix3 (the tree before the
# round) and passes on the working tree. Expected values are computed by hand in the comments, or
# read on the routes.
skip_on_cran()

.n1_q <- function(e) suppressWarnings(suppressMessages(e))
# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.n1_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.n1_s <- function(df, measure, ..., fo = .n1_gap) {
  .n1_q(summary(.n1_q(convert_df(df, measure = measure, verbose = FALSE, ...)), flags = TRUE, flag_options = fo))
}
.n1_f <- function(df, measure, scope = "crude", ...) {
  s <- .n1_s(df, measure, ...)
  f <- s[[paste0("flags_", scope)]]
  if (is.null(f)) f <- s$flags
  f[is.na(f)] <- ""
  as.character(f)
}
.n1_four <- c("High dispersion", "Large min-max difference", "Low CI overlap", "Zero CI overlap",
              "Large difference between")
.n1_none <- function(f, words = .n1_four) {
  for (w in words) expect_false(grepl(w, f, fixed = TRUE), info = w)
}
# Hedges' J, exact
.n1_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

test_that("eG-04, eA-06: the statistics of the change are read once per group of each row, the chance of a median route once per row", {
  ns <- asNamespace("metaConvert")
  # 12 rows of endpoint means, pre/post means and the change, 2 of them under morris_dz
  d <- data.frame(study_id = sprintf("s%02d", 1:12), n_exp = 40, n_nexp = 40, mean_pre_exp = 30, mean_pre_sd_exp = 6,
                  mean_exp = 36, mean_sd_exp = 6, mean_pre_nexp = 30, mean_pre_sd_nexp = 6, mean_nexp = 30,
                  mean_sd_nexp = 6, mean_change_exp = 6, mean_change_sd_exp = 2.7, mean_change_nexp = 0,
                  mean_change_sd_nexp = 2.7, pre_post_to_smd = c("morris_dz", "morris_dz", rep("bonett", 10)))
  o <- .n1_q(convert_df(d, measure = "d", verbose = FALSE))
  seen <- integer(0)
  orig <- get(".within_change_stats", envir = ns)
  local_mocked_bindings(.within_change_stats = function(x, idx, ...) {
    seen <<- c(seen, length(idx))
    orig(x, idx, ...)
  }, .package = "metaConvert")
  .n1_q(summary(o, flags = TRUE, flag_options = .n1_gap))
  expect_true(length(seen) > 0)
  # read twice (one per group), on the two rows under morris_dz (it was every row of the data). Re-pinned on 2026-12-07
  # (2.0.3, lot 1 of the false alarms of pre/post rows): the ten rows under bonett are read too, once per group, by the
  # check of a mean change off its pre/post means (cD-02), which runs under every standardizer now; no row is read
  # twice for one group
  expect_equal(sort(seen), c(2L, 2L, 2L, 2L, 10L, 10L))
  # .printed_dec(): the decimals format() gives value by value, for a whole vector at once
  v <- c(0.1, 0.2, 0.1 + 0.2, 1.005, 2.675, 1e-05, 123456.7, 5, 100, -3.25, NA, Inf, 1 / 3, 1e-20)
  ref <- vapply(v, function(z) {
    if (!is.finite(z)) return(NA_real_)
    s <- format(z, scientific = FALSE, drop0trailing = TRUE, digits = 15)
    if (!grepl(".", s, fixed = TRUE)) 0 else min(nchar(sub(".*\\.", "", s)), 10)
  }, numeric(1))
  expect_identical(.printed_dec(v), ref)
  expect_identical(.printed_dec_max(c(0.5, NA, 2), c(0.25, NA, NA)), c(2, NA, 0))
})

test_that("eA-06: the chance of the mean a median route rebuilds is read once per median route of a row", {
  ns <- asNamespace("metaConvert")
  # endpoint means, quartiles and range (three median routes), pre/post means: two plans, six pairs
  # of a mean and a median route (it was read twice per pair, 12 times)
  d <- data.frame(study_id = "q", n_exp = 60, n_nexp = 60, mean_exp = 53.3, mean_sd_exp = 10.1, mean_nexp = 45.2,
                  mean_sd_nexp = 9.8, q1_exp = 43, med_exp = 50.1, q3_exp = 56.6, q1_nexp = 38.6, med_nexp = 45,
                  q3_nexp = 51.9, min_exp = 25, max_exp = 80, min_nexp = 20, max_nexp = 72,
                  mean_pre_exp = 40, mean_pre_sd_exp = 10, mean_pre_nexp = 45, mean_pre_sd_nexp = 10,
                  r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6)
  o <- .n1_q(convert_df(d, measure = "g", verbose = FALSE))
  calls <- 0L
  orig <- get(".e14_med_chance", envir = ns)
  local_mocked_bindings(.e14_med_chance = function(route, method, n) {
    calls <<- calls + 1L
    orig(route, method, n)
  }, .package = "metaConvert")
  .n1_q(summary(o, flags = TRUE, flag_options = .n1_gap))
  expect_gt(calls, 0L)
  expect_lte(calls, 6L)
})

test_that("eA-01: a value typed 'd' under g (or 'g' under d) takes the plan of the route that gives back its d (or g)", {
  # 6 / 13, endpoint means 50.6 / 49.5 (SD 14.6 / 7.5): pooled SD 10.119, d 0.1087, printed 0.11 with
  # its interval and typed 'd'. Under g it is read against the d of the endpoint means route, not the g
  # (0.1038): it takes the endpoint plan, and the pair endpoint / pre-post is E14's
  d <- data.frame(study_id = "s1", n_exp = 6, n_nexp = 13, mean_exp = 50.6, mean_nexp = 49.5, mean_sd_exp = 14.6,
                  mean_sd_nexp = 7.5, mean_pre_exp = 52.8, mean_pre_nexp = 45.6, mean_pre_sd_exp = 10.4,
                  mean_pre_sd_nexp = 7.3, user_es_crude = 0.11, user_ci_lo_crude = -0.86, user_ci_up_crude = 1.08,
                  user_es_original_measure_crude = "d")
  sp <- sqrt((5 * 14.6^2 + 12 * 7.5^2) / 17)
  expect_equal(round(1.1 / sp, 2), 0.11)
  .n1_none(.n1_f(d, "g"))
  # the g of the endpoint means typed 'g' under d: the same
  g <- .n1_J(17) * 1.1 / sp
  dg <- transform(d, user_es_crude = round(g, 2), user_ci_lo_crude = round(g - 1.96 * 0.495, 2),
                  user_ci_up_crude = round(g + 1.96 * 0.495, 2), user_es_original_measure_crude = "g")
  .n1_none(.n1_f(dg, "d"))
})

test_that("eA-05: a blank label under z takes the d of the route that gives the value back", {
  # the z of the endpoint means printed 0.07 [-0.53, 0.67], blank label: read as a z, it takes the plan
  # of means_sd and the pair is read by E14 on the d of that route (no z of the user route)
  d <- data.frame(study_id = "s1", n_exp = 6, n_nexp = 13, mean_exp = 50.6, mean_nexp = 49.5, mean_sd_exp = 14.6,
                  mean_sd_nexp = 7.5, mean_pre_exp = 52.8, mean_pre_nexp = 45.6, mean_pre_sd_exp = 10.4,
                  mean_pre_sd_nexp = 7.3, user_es_crude = 0.07, user_ci_lo_crude = -0.53, user_ci_up_crude = 0.67)
  .n1_none(.n1_f(d, "z"))
})

test_that("eA-02: under split_adjusted = FALSE an ANCOVA route is no means route of a means / medians pair", {
  # a correct trial of 103 / 101 (seed 31 of the verification's grid): endpoint means, quartiles, an
  # ANCOVA md of 4.01 (SE 1.09, R 0.57); the ANCOVA difference is adjusted for the baseline, the
  # quartiles rebuild a crude mean: no message on the pair, and the crude / adjusted pair is not one
  # the checks of one plan compare
  d <- data.frame(study_id = "s7", n_exp = 103, n_nexp = 101, mean_exp = 53.03, mean_nexp = 50.88, mean_sd_exp = 9.78,
                  mean_sd_nexp = 8.92, q1_exp = 46.67, med_exp = 52.6, q3_exp = 58.68, q1_nexp = 43.82,
                  med_nexp = 51.02, q3_nexp = 56.8, ancova_md = 4.01, ancova_md_se = 1.09, cov_outcome_r = 0.57,
                  n_cov_ancova = 1)
  for (m in c("g", "md")) {
    f <- .n1_f(d, m, split_adjusted = FALSE)
    expect_false(grepl("means and from the medians", f, fixed = TRUE), info = m)
    expect_false(grepl("ancova", f, fixed = TRUE), info = m)
  }
})

test_that("eA-03: a plan none of whose routes could be read against a value of no plan counts as agreeing", {
  # a correct trial of 124 / 80 (seed 404 of the verification's grid): endpoint means, quartiles, pre/post
  # means with r not entered, the change g 0.32 [0.10, 0.53] printed by the review (standardized by the
  # mean of the baseline and endpoint SDs, which no route gives back). The change plan rests on the
  # default r alone, so it cannot be shown to disagree: the value is not reported, with or without the
  # quartiles
  d <- data.frame(study_id = "s007", n_exp = 124, n_nexp = 80, mean_exp = 53.89, mean_nexp = 49.07, mean_sd_exp = 10.92,
                  mean_sd_nexp = 9.89, q1_exp = 47.55, med_exp = 53.55, q3_exp = 61.04, q1_nexp = 43.61,
                  med_nexp = 50.03, q3_nexp = 54.24, mean_pre_exp = 49.63, mean_pre_nexp = 48.1, mean_pre_sd_exp = 10.47,
                  mean_pre_sd_nexp = 9.62, user_es_crude = 0.32, user_ci_lo_crude = 0.1, user_ci_up_crude = 0.53,
                  user_es_original_measure_crude = "g")
  names_user <- function(f) {
    m <- strsplit(f, "; ", fixed = TRUE)[[1]]
    any(grepl("[DISCORDANT]", m, fixed = TRUE) & grepl("user_input_crude", m, fixed = TRUE))
  }
  expect_false(names_user(.n1_f(d, "g")))
  expect_false(names_user(.n1_f(d[, !grepl("^(q1|med|q3)_", names(d))], "g")))
})

test_that("eA-07: a means / medians pair one of whose routes gives no mean difference is read on its d", {
  # quartiles of 42 / 135 beside a g of 2.7 of another outcome: the pair is read on the g of its two
  # routes with the margin of two summaries in d units, the group sizes capped at 100 (eD-06):
  # c^2 / n_e + c^2 / n_n + d^2 (w_e^2 s^2 / n_e + w_n^2 s^2 / n_n), c and s of the quartiles (Luo) read
  # at 42 and 100 on the table of the package, d the smaller of the two g
  d <- data.frame(study_id = "s001", n_exp = 42, n_nexp = 135, q1_exp = 55.57, med_exp = 61.72, q3_exp = 71.15,
                  q1_nexp = 43.2, med_nexp = 50.02, q3_nexp = 57.91, hedges_g = 2.7)
  g_med <- .n1_q(es_from_med_quarts(q1_exp = 55.57, med_exp = 61.72, q3_exp = 71.15, q1_nexp = 43.2, med_nexp = 50.02,
                                    q3_nexp = 57.91, n_exp = 42, n_nexp = 135))$g
  tb_n <- c(5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500, 1000, 2000)
  tb_c <- c(0.358, 0.311, 0.314, 0.339, 0.339, 0.364, 0.362, 0.396, 0.375, 0.380, 0.385, 0.387, 0.393, 0.394, 0.398, 0.397, 0.400, 0.400, 0.402, 0.407)
  tb_s <- c(0.991, 0.746, 0.848, 0.831, 0.879, 0.954, 0.895, 0.936, 0.901, 0.915, 0.917, 0.918, 0.924, 0.924, 0.924, 0.924, 0.923, 0.928, 0.919, 0.942)
  ip <- function(y, n) stats::approx(log(tb_n), y, xout = log(n), rule = 2)$y
  ce <- ip(tb_c, 42); cn <- ip(tb_c, 100); se_ <- ip(tb_s, 42); sn_ <- ip(tb_s, 100)
  we <- 41 / 175; wn <- 134 / 175
  ch <- sqrt(ce^2 / 42 + cn^2 / 100 + min(abs(g_med), 2.7)^2 * (we^2 * se_^2 / 42 + wn^2 * sn_^2 / 100))
  z <- (2.7 - g_med) / ch
  f <- .n1_f(d, "g")
  expect_match(f, sprintf("[DISCORDANT] Estimates from the means and from the medians differ beyond chance: g = %s (med_quarts) and 2.7 (hedges_g), a difference of %s, %s times",
                          signif(g_med, 4), signif(2.7 - g_med, 3), round(z, 1)), fixed = TRUE)
  # the g of this outcome beside its quartiles (1.11): nothing
  .n1_none(.n1_f(transform(d, hedges_g = 1.11), "g"), c(.n1_four, "differ beyond chance"))
})

test_that("eA-04: on a row of two plans, the checks of one plan name the plan and the two routes of their pair", {
  # fD-02's row: means_sd g 0.258 and the Student t of another outcome g 0.828 are two endpoint
  # estimates; the minimum and the maximum of the row are two plans (pre/post, t)
  d <- data.frame(n_exp = 47, n_nexp = 74, mean_exp = 52.59, mean_nexp = 50, mean_sd_exp = 10.2, mean_sd_nexp = 9.8,
                  student_t = 4.47, mean_pre_exp = 50.39, mean_pre_nexp = 50, mean_pre_sd_exp = 9.9, mean_pre_sd_nexp = 10.1)
  f <- .n1_f(d, "g")
  expect_match(f, "[DISCORDANT] Low CI overlap between two endpoint estimates: ", fixed = TRUE)
  expect_match(f, "(threshold: 85%) - means_sd and student_t", fixed = TRUE)
  expect_false(grepl("between min/max estimates", f, fixed = TRUE))
  # E1: the dispersion of the endpoint estimates, |0.828 - 0.258| / 2 = 0.285, under 0.5: none here; at a
  # t of 7.5 (g 1.39) it is 0.57, named as the dispersion of the endpoint estimates
  f2 <- .n1_f(transform(d, student_t = 7.5), "g")
  expect_match(f2, "[DISCORDANT] High dispersion across the endpoint estimates: max|ES - median| = ", fixed = TRUE)
  expect_match(f2, "[DISCORDANT] Large difference between two endpoint estimates: ", fixed = TRUE)
  # a value of no plan against one route: named as the entered value and a kind of estimate (Q-M1-7's row)
  d0 <- data.frame(study_id = "s1", n_exp = 30, n_nexp = 30, mean_pre_exp = 10, mean_pre_sd_exp = 5, mean_exp = 15,
                   mean_sd_exp = 5, mean_pre_nexp = 12, mean_pre_sd_nexp = 5, mean_nexp = 12, mean_sd_nexp = 5,
                   r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8, user_es_crude = 0.76, user_ci_lo_crude = 0.38,
                   user_ci_up_crude = 1.14, user_es_original_measure_crude = "g")
  fu <- .n1_f(d0, "g")
  # (a note since the version after 2.0.3: the difference is below overlap_alert_diff_smd)
  expect_match(fu, "[INFO] Low CI overlap between the entered value and an endpoint estimate: ", fixed = TRUE)
  expect_match(fu, "(threshold: 85%) - means_sd and user_input_crude", fixed = TRUE)
})

test_that("eA-08: E1 and E3 do not oppose two median routes of one row", {
  # quartiles and range of 8 / 8, no means: the quartile and the range routes rebuild two different
  # means from one summary (r 0.47 against 0.08, a gap of 0.39 above the 0.3 of E3 under r)
  d <- data.frame(study_id = "m", n_exp = 8, n_nexp = 8, q1_exp = 10, med_exp = 12, q3_exp = 20, min_exp = 9,
                  max_exp = 22, q1_nexp = 10, med_nexp = 15, q3_nexp = 17, min_nexp = 3, max_nexp = 40)
  rq <- .n1_q(es_from_med_quarts(q1_exp = 10, med_exp = 12, q3_exp = 20, q1_nexp = 10, med_nexp = 15, q3_nexp = 17,
                                 n_exp = 8, n_nexp = 8))$r
  rr <- .n1_q(es_from_med_min_max(min_exp = 9, med_exp = 12, max_exp = 22, min_nexp = 3, med_nexp = 15, max_nexp = 40,
                                  n_exp = 8, n_nexp = 8))$r
  expect_gt(max(rq, rr) - min(rq, rr), 0.3)
  f <- .n1_f(d, "r")
  .n1_none(f, c("High dispersion", "Large min-max difference"))
})

test_that("eD-01, eD-02: under morris_dz each change route is brought to the SD of the scores with the correlation it used, each group with its own", {
  # eD-01: bases 30 / 30, SDs 6 everywhere, change 6 (SD 6) against 0 (SD 6), r not entered. The
  # pre/post means route computed d_z at the default 0.8: 6 / sqrt(72 - 57.6) = 1.581, brought back with
  # that 0.8: 1.581 x sqrt(0.4) = 1, the endpoint d; the change route d_z 1 at the row's own r 0.5: 1
  d1 <- data.frame(n_exp = 100, n_nexp = 100, pre_post_to_smd = "morris_dz", mean_pre_exp = 30, mean_pre_sd_exp = 6,
                   mean_exp = 36, mean_sd_exp = 6, mean_pre_nexp = 30, mean_pre_sd_nexp = 6, mean_nexp = 30,
                   mean_sd_nexp = 6, mean_change_exp = 6, mean_change_sd_exp = 6, mean_change_nexp = 0,
                   mean_change_sd_nexp = 6)
  expect_equal(6 / sqrt(72 - 2 * 0.8 * 36) * sqrt(2 * (1 - 0.8)), 1)
  .n1_none(.n1_f(d1, "d"), c(.n1_four, "differ beyond chance"))
  # with unequal SDs (4 before, 8 after) d_rm depends on r: the pre/post means route was brought back with
  # the 0.8 it was computed with, 6 / sqrt(80 - 51.2) x sqrt(0.4) = 0.7071; exposed baseline 6 points above,
  # endpoint d 12 / 8 = 1.5. Re-pinned by eB3 of 2.0.3: beside the endpoint means E14 reads the md of the pair,
  # 6 against 12, a gap of 6 = the baseline difference 36 - 30, less the rounding of the two printed baseline
  # means (1), over the SE of that difference 4 sqrt(2 / 100) = 0.566: 8.8 times, no correlation read
  d1b <- data.frame(n_exp = 100, n_nexp = 100, pre_post_to_smd = "morris_dz", mean_pre_exp = 36, mean_pre_sd_exp = 4,
                    mean_exp = 42, mean_sd_exp = 8, mean_pre_nexp = 30, mean_pre_sd_nexp = 4, mean_nexp = 30,
                    mean_sd_nexp = 8, mean_change_exp = 6, mean_change_sd_exp = 6, mean_change_nexp = 0,
                    mean_change_sd_nexp = 6)
  expect_lt(abs(6 / sqrt(80 - 2 * 0.8 * 32) * sqrt(0.4) - 0.7071), 1e-4)
  expect_match(.n1_f(d1b, "d"), "d = 1.118 (means_sd_pre_post) and 1.5 (means_sd), md = 6 and 12, a difference of 6 (5 beyond the rounding of the printed values), 8.8 times what a baseline difference between the groups gives by chance (0.566)",
               fixed = TRUE)
  # eD-02: r 0.4 and 0.9 entered, change 9 (SD 6.57) against 0 (SD 2.68): each group with its own
  # correlation, 9 / 6.57 x sqrt(1.2) = 1.5006, the endpoint d 1.5 (the mean r 0.65 gave 1.146)
  d2 <- data.frame(n_exp = 200, n_nexp = 200, pre_post_to_smd = "morris_dz", mean_pre_exp = 30, mean_pre_sd_exp = 6,
                   mean_exp = 39, mean_sd_exp = 6, mean_pre_nexp = 30, mean_pre_sd_nexp = 6, mean_nexp = 30,
                   mean_sd_nexp = 6, mean_change_exp = 9, mean_change_sd_exp = 6.57, mean_change_nexp = 0,
                   mean_change_sd_nexp = 2.68, r_pre_post_exp = 0.4, r_pre_post_nexp = 0.9)
  expect_lt(abs(9 / 6.57 * sqrt(2 * 0.6) - 1.5), 0.01)
  expect_false(grepl("differ beyond chance", .n1_f(d2, "d"), fixed = TRUE))
  # the same row with the exposed baseline 3 points above (33 to 42). Re-pinned by eB3 of 2.0.3: E14 reads the md of
  # the pair, 9 against 12, a gap of 3 = the baseline difference, less the rounding of the printed baseline means (1),
  # over the SE of that difference 6 sqrt(2 / 200) = 0.6: 3.3 times, no correlation read
  f2 <- .n1_f(transform(d2, mean_pre_exp = 33, mean_exp = 42), "d")
  expect_match(f2, "md = 9 and 12, a difference of 3 (2 beyond the rounding of the printed values), 3.3 times", fixed = TRUE)
  # each group is brought back with its own correlation where the endpoint gives no md, a Cohen's d: 1.5 (the
  # endpoint d of d2), nothing; 2 (12 / 6), the change at the scores 9 / 6.57 x sqrt(1.2) = 1.501, a gap of 0.499 for a
  # chance of sqrt(2 / 200) = 0.1
  d2c <- transform(d2[, setdiff(names(d2), c("mean_pre_exp", "mean_exp", "mean_pre_nexp", "mean_nexp"))], cohen_d = 1.5)
  expect_false(grepl("differ beyond chance", .n1_f(d2c, "d"), fixed = TRUE))
  f2c <- .n1_f(transform(d2c, cohen_d = 2), "d")
  expect_match(f2c, "Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_match(f2c, "(0.40 and 0.90 in the two groups): ", fixed = TRUE)
  expect_match(f2c, "1.501 and 2, a difference of 0.499", fixed = TRUE)
})

test_that("eD-03: the correlation the change estimate is brought back with is printed below 1", {
  # SD of the change 1.07 beside SDs of 12.13: 1 - 1.07^2 / (2 x 12.13^2) = 0.99611, printed with the
  # decimals that give back the scaled value -2 / 1.07 x sqrt(2 (1 - r)) = -0.1649 at its four digits
  # (re-pinned by dD-01 of the verification of 2026-11-25: 0.996 gives -0.1672, 0.9961 -0.1651)
  r <- 1 - 1.07^2 / (2 * 12.13^2)
  v <- -2 / 1.07 * sqrt(2 * (1 - r))
  expect_false(signif(-2 / 1.07 * sqrt(2 * (1 - 0.9961)), 4) == signif(v, 4))
  expect_equal(signif(-2 / 1.07 * sqrt(2 * (1 - 0.99611)), 4), signif(v, 4))
  # (re-pinned by dD-02 too: the baseline means 85 / 85 beside the exposed change -2 against 70 - 85 = -15
  # left the exposed group's own correlation unread, and its pair is not compared since it borrows none;
  # without them the own correlation of each group is read on its SDs and its change)
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the
  # endpoint enters as its Cohen's d, (70 - 85) / 12.13 = -1.24)
  d <- data.frame(n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 12.13,
                  cohen_d = -1.24, mean_sd_exp = 12.13, mean_change_exp = -2, mean_change_sd_exp = 1.07,
                  mean_pre_sd_nexp = 12.13, mean_sd_nexp = 12.13,
                  mean_change_nexp = 0, mean_change_sd_nexp = 1.07)
  f <- .n1_f(d, "d")
  expect_match(f, "with the pre-post correlation of the row (0.99611)", fixed = TRUE)
  expect_false(grepl("(1.00)", f, fixed = TRUE))
})

test_that("eD-04: a correlation entered equal to the default is read as entered", {
  # no pre/post means, r 0.80 typed in both groups: the change d_z 6 / 3.79 = 1.583 is brought back with
  # it, 1.583 x sqrt(0.4) = 1.001, against the endpoint d 1 / 6 = 0.1667: 0.835 / sqrt(2 / 40) = 3.73
  # times, above 3.29 (0.79 typed gave it, 0.80 did not)
  d <- data.frame(n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz", mean_exp = 31, mean_sd_exp = 6,
                  mean_nexp = 30, mean_sd_nexp = 6, mean_change_exp = 6, mean_change_sd_exp = 3.79,
                  mean_change_nexp = 0, mean_change_sd_nexp = 3.79, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  o <- .n1_q(convert_df(d, measure = "d", verbose = FALSE))
  # the record convert_df() keeps of the arms whose correlation was entered (interface I-G3): it must be
  # there (re-pinned by dH-08 of the verification of 2026-11-25: the block set it itself when it was
  # missing, so it pinned the reader and not the writer)
  rec <- attr(o, "r_pre_post_entered")
  expect_false(is.null(rec))
  expect_identical(as.logical(rec$exp), TRUE)
  expect_identical(as.logical(rec$nexp), TRUE)
  f <- .n1_q(summary(o, flags = TRUE, flag_options = .n1_gap))$flags_crude
  z <- (6 / 3.79 * sqrt(0.4) - 1 / 6) / sqrt(2 / 40)
  expect_match(f, sprintf("with the pre-post correlation of the row (0.80): 0.1667 and 1.001, a difference of 0.835, %s times",
                          round(z, 1)), fixed = TRUE)
})

test_that("eD-05: a correlation of the row above E12's band gives an [UNUSUAL] naming it", {
  # body weight: SDs 12.13, SD of the change 1.07 (own r 0.9961), 200 per group, equal bases: the pair is
  # compared as it stands (17 times the chance of a baseline difference), and named as unusual, with the
  # correlation, not as a baseline difference to check. Re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the
  # md of the pair, -2 against -2, and the row with its means is silent (a cost the maintainer is asked about, question
  # 1 of the answers to lot 1); the endpoint enters as its Cohen's d, -2 / 12.13 = -0.16
  dm <- data.frame(n_exp = 200, n_nexp = 200, pre_post_to_smd = "morris_dz", mean_pre_exp = 85, mean_pre_sd_exp = 12.13,
                   mean_exp = 83, mean_sd_exp = 12.13, mean_change_exp = -2, mean_change_sd_exp = 1.07,
                   mean_pre_nexp = 85, mean_pre_sd_nexp = 12.13, mean_nexp = 85, mean_sd_nexp = 12.13,
                   mean_change_nexp = 0, mean_change_sd_nexp = 1.07)
  expect_false(grepl("differ beyond chance", .n1_f(dm, "d"), fixed = TRUE))
  d <- transform(dm[, setdiff(names(dm), c("mean_pre_exp", "mean_exp", "mean_pre_nexp", "mean_nexp"))], cohen_d = -0.16)
  expect_gt(1 - 1.07^2 / (2 * 12.13^2), tanh(atanh(0.99) + qnorm(0.999) / sqrt(197)))
  f <- .n1_f(d, "d")
  expect_match(f, "[UNUSUAL] Endpoint and change estimates differ beyond chance: d = -1.869 (mean_change_sd) and -0.16 (cohen_d)",
               fixed = TRUE)
  expect_match(f, "the pre-post correlation of this row from its own data, 0.996", fixed = TRUE)
  expect_match(f, "the SE of the change entered as its SD", fixed = TRUE)
  expect_false(grepl("[DISCORDANT] Endpoint and change", f, fixed = TRUE))
  expect_false(grepl("check the baseline means", f, fixed = TRUE))
})

test_that("eD-06, eD-07: the chance gap of a median route reads each group at 100 at most, and a means / medians pair 3.29 at every size", {
  expect_equal(.default_flag_options()$estimand_gap_med_n_max, 100)
  # integer scores of 1500 per group (the population's own means and quartiles): md 3.7 from the means,
  # 3.3 from the quartiles (Luo), the gap of discretisation 0.4. Capped at 100 per group the chance SD is
  # 5 sqrt(2 / 100) x 0.394 = 0.279 (0.074 uncapped), 1.44 times, under 3.29
  d <- data.frame(study_id = "i", n_exp = 1500, n_nexp = 1500, mean_exp = 15.9, mean_sd_exp = 5, mean_nexp = 12.2,
                  mean_sd_nexp = 5, q1_exp = 12, med_exp = 16, q3_exp = 19, q1_nexp = 9, med_nexp = 12, q3_nexp = 16)
  .n1_none(.n1_f(d, "g"), c(.n1_four, "differ beyond chance"))
  # Inf leaves the sizes as they are: the gap is then 5.4 times its chance
  s <- .n1_s(d, "g", fo = list(estimand_gap_med_n_max = Inf))
  expect_match(s$flags_crude, "Estimates from the means and from the medians differ beyond chance", fixed = TRUE)
  # 10 / 10: md 2 from the means (52 against 50, SD 10), -2.4 from the quartiles (Luo, w = 0.739), a gap of
  # 4.4 for a chance SD of 4.472 x 0.339 = 1.516: 2.90 times, under 3.29 at every size (it was read at 2.58)
  w <- 0.7 + 0.39 / 10
  md_q <- (w * (45 + 55) / 2 + (1 - w) * 50) - (w * (47.4 + 57.4) / 2 + (1 - w) * 52.4)
  z <- (2 - md_q) / (10 * sqrt(0.2) * 0.339)
  expect_gt(z, 2.58); expect_lt(z, 3.29)
  d2 <- data.frame(study_id = "s", n_exp = 10, n_nexp = 10, mean_exp = 52, mean_sd_exp = 10, mean_nexp = 50,
                   mean_sd_nexp = 10, q1_exp = 45, med_exp = 50, q3_exp = 55, q1_nexp = 47.4, med_nexp = 52.4,
                   q3_nexp = 57.4)
  expect_false(grepl("differ beyond chance", .n1_f(d2, "md"), fixed = TRUE))
})

test_that("eD-08: under z, E14 reads the d of a route that has no z", {
  # the endpoint SE entered as the SD (0.99 and 1.23): its biserial correlation is above 1, no z, but its
  # d (9.34) exists. Re-pinned by eB3 of 2.0.3: an SE entered as an SD moves the d and not the md, so E14, which reads
  # the md of the pair, no longer sees it, and the check of the SDs of a row names it (eS, answer 2 of 2.0.3)
  d0 <- data.frame(study_id = "s", n_exp = 116, n_nexp = 82, mean_exp = 59.04, mean_sd_exp = 0.99, mean_nexp = 48.81,
                   mean_sd_nexp = 1.23, mean_pre_exp = 48.78, mean_pre_sd_exp = 9.93, mean_pre_nexp = 49.04,
                   mean_pre_sd_nexp = 10.53)
  f0 <- .n1_f(d0, "z")
  expect_false(grepl("differ beyond chance", f0, fixed = TRUE))
  expect_match(f0, "[UNUSUAL] 'mean_sd_exp' = 0.99 is about the other SDs of this row", fixed = TRUE)
  # the route with no z is still named in E14's message where the md of the pair is apart: the exposed baseline 5
  # points lower (43.78), a gap of 5.26 = the baseline difference
  d <- transform(d0, mean_pre_exp = 43.78)
  ep <- .n1_q(es_from_means_sd(mean_exp = 59.04, mean_sd_exp = 0.99, mean_nexp = 48.81, mean_sd_nexp = 1.23,
                               n_exp = 116, n_nexp = 82))
  expect_true(is.na(ep$z))
  f <- .n1_f(d, "z")
  expect_match(f, sprintf("[DISCORDANT] Endpoint and change estimates differ beyond chance: z = %s (means_sd_pre_post) and none (means_sd), md = ",
                          signif(.n1_s(d, "z")$es_crude, 4)), fixed = TRUE)
  expect_match(f, "md = 15.49 and 10.23, a difference of 5.26", fixed = TRUE)
})

test_that("eD-09, eG-03: E1-E3 compare neither a binary route with a continuous one nor two standardizations of one change", {
  # 151 / 295, a 2x2 table of the endpoint (a threshold on the score) and the endpoint means of the same
  # score: correct, the dichotomised interval 1.3 to 1.6 times wider; under or the two are not compared
  d <- data.frame(study_id = "s", n_exp = 151, n_nexp = 295, n_cases_exp = 78, n_controls_exp = 73, n_cases_nexp = 89,
                  n_controls_nexp = 206, mean_pre_exp = 51.2, mean_pre_sd_exp = 10.27, mean_pre_nexp = 50.89,
                  mean_pre_sd_nexp = 9.74, mean_exp = 55.62, mean_sd_exp = 10.06, mean_nexp = 49.79,
                  mean_sd_nexp = 9.99, r_pre_post_exp = 0.39, r_pre_post_nexp = 0.5)
  for (m in c("or", "g")) {
    f <- .n1_f(d, m)
    expect_false(grepl("Low CI overlap", f, fixed = TRUE), info = m)
    expect_false(grepl("2x2", f, fixed = TRUE), info = m)
  }
  # 12 / 12, the pre/post means (from their intervals) standardized by the baseline SD (bonett) and the
  # paired t (d_rm): two standardizations of one change, 0.600 against 0.407 because the follow-up SD of
  # the exposed group is twice its baseline SD
  e <- data.frame(study_id = "s", n_exp = 12, n_nexp = 12, mean_pre_exp = 27.92, mean_exp = 29.86, mean_pre_nexp = 28.19,
                  mean_nexp = 27.28, r_pre_post_exp = 0.44, r_pre_post_nexp = 0.48, mean_pre_ci_lo_exp = 25.23,
                  mean_pre_ci_up_exp = 30.6, mean_ci_lo_exp = 24.46, mean_ci_up_exp = 35.27,
                  mean_pre_ci_lo_nexp = 24.08, mean_pre_ci_up_nexp = 32.29, mean_ci_lo_nexp = 23.11,
                  mean_ci_up_nexp = 31.46, paired_t_exp = 0.88, paired_t_nexp = -0.47)
  fe <- .n1_f(e, "d")
  expect_false(grepl("Low CI overlap", fe, fixed = TRUE))
  # two continuous endpoint routes of the 2x2 row stay compared: the endpoint means against a Student t of
  # another outcome (t 9, g 0.92 against 0.58)
  ft <- .n1_f(transform(d, student_t = 9), "g")
  expect_match(ft, "means_sd and student_t", fixed = TRUE)
  # under md the pre/post means and the change give one mean difference, unstandardized, and stay compared:
  # 50 / 50, r 0.8 entered, change of the pre/post means 10 (SE 1.26) against a reported change 4 (SE 1.2)
  g <- data.frame(n_exp = 50, n_nexp = 50, mean_exp = 40, mean_sd_exp = 10.3, mean_nexp = 30, mean_sd_nexp = 10.3,
                  mean_pre_exp = 30, mean_pre_sd_exp = 10, mean_pre_nexp = 30, mean_pre_sd_nexp = 10,
                  mean_change_exp = 4, mean_change_sd_exp = 6, mean_change_nexp = 0, mean_change_sd_nexp = 6,
                  r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  expect_match(.n1_f(g, "md"), "Zero CI overlap between two change estimates - mean_change_sd and means_sd_pre_post",
               fixed = TRUE)
})

test_that("eF-01, eF-02: the bounded p-value note reads the ANOVA's p-value route, and the NNT's effect on 1 / NNT", {
  f <- .n1_f(data.frame(study_id = "a", anova_f_pval = 0.001, n_exp = 30, n_nexp = 30), "d")
  expect_match(f, "[INFO] 'anova_f_pval' = 0.001 sets the effect size of this row: if the study printed p < 0.001, the value is a bound and the effect size is too close to no effect (from anova_f_pval)",
               fixed = TRUE)
  # the same note as a Student t's p-value on the same row
  ft <- .n1_f(data.frame(study_id = "a", student_t_pval = 0.001, n_exp = 30, n_nexp = 30), "d")
  expect_match(ft, "'student_t_pval' = 0.001 sets the effect size of this row", fixed = TRUE)
  # under nnt the chi-square's p-value sets the NNT too: -4.5455 at p = 0.001, -3.8462 at p / 10
  dn <- data.frame(study_id = "a", chisq_pval = 0.001, n_exp = 100, n_nexp = 100, n_cases = 60, n_controls = 140,
                   baseline_risk = 0.2)
  s1 <- .n1_s(dn, "nnt"); s2 <- .n1_s(transform(dn, chisq_pval = 1e-4), "nnt")
  expect_gt(abs(1 / s2$es_crude), abs(1 / s1$es_crude))
  expect_match(s1$flags_crude, "'chisq_pval' = 0.001 sets the effect size and the standard error of this row", fixed = TRUE)
})

test_that("eF-03, eF-04, eG-02: under md the magnitude and the guard of E5 read the md in the SD of the scores pooled over the groups", {
  # eF-03: mean changes 15 (SD 3) against 1 (SD 6), 30 / 30, r 0.8 by default: the pooled SD of the change
  # sqrt((29 x 9 + 29 x 36) / 58) = 4.743, over sqrt(2 (1 - 0.8)): 7.5, |md| 14 is 1.87 SDs (it was 3.06
  # in the 4.58 of |md / d|, the SD of no group)
  d <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_change_exp = 15, mean_change_nexp = 1,
                  mean_change_sd_exp = 3, mean_change_sd_nexp = 6)
  expect_false(grepl("Large mean difference", .n1_f(d, "md"), fixed = TRUE))
  # a change of 25 against 1: 24 / 7.5 = 3.2 SDs, named with that SD
  expect_match(.n1_f(transform(d, mean_change_exp = 25), "md"),
               "[UNUSUAL] Large mean difference: |md| = 24 is 3.2 standard deviations (SD = 7.5, the SD of the scores pooled over the two groups, from the same route)",
               fixed = TRUE)
  # eF-04: under morris_dz the same reading (cooper at r 0.8: 15 / (4.47 / sqrt(0.4)) = 2.12 SDs), and
  # under smd_denom = "glass" the pooled SD (30 / 10.77 = 2.79 SDs, not 30 / 6 = 5)
  dz <- data.frame(n_exp = 40, n_nexp = 40, mean_change_exp = 15, mean_change_nexp = 0, mean_change_sd_exp = 4.47,
                   mean_change_sd_nexp = 4.47)
  expect_false(grepl("Large mean difference", .n1_f(dz, "md", pre_post_to_smd = "morris_dz"), fixed = TRUE))
  gl <- data.frame(n_exp = 30, n_nexp = 30, mean_exp = 40, mean_nexp = 10, mean_sd_exp = 14, mean_sd_nexp = 6)
  expect_false(grepl("Large mean difference", .n1_f(gl, "md", smd_denom = "glass"), fixed = TRUE))
  # eG-02: changes 3.067 and 3.204 of two groups of 4 whose baseline SDs differ: the difference of the
  # changes, -0.137, is 0.048 pooled baseline SDs, under the 0.1 of E5's guard
  g2 <- data.frame(study_id = "s", n_exp = 4, n_nexp = 4, mean_pre_exp = 35.531, mean_exp = 38.598, mean_pre_sd_exp = 3.233,
                   mean_sd_exp = 5.191, mean_pre_nexp = 31.726, mean_nexp = 34.93, mean_pre_sd_nexp = 2.372,
                   mean_sd_nexp = 3.817)
  expect_lt(0.137 / sqrt((3 * 3.233^2 + 3 * 2.372^2) / 6), 0.1)
  expect_false(grepl("Direction disagreement", .n1_f(g2, "md"), fixed = TRUE))
})

test_that("eF-05, eF-06: B5, E10 and F4 read the empty cell of the table a phi or chi-square route rebuilt", {
  # eF-05: the full table 2 / 16 against 9 / 15 (rd 0.475) entered by its chi-square and margins beside a
  # baseline risk of 0.45: no empty cell, so no correction gap, the bound 0.45 + 0.005 < 0.475
  x2 <- unname(suppressWarnings(stats::chisq.test(matrix(c(2, 14, 9, 6), 2, byrow = TRUE), correct = FALSE))$statistic)
  d <- data.frame(study_id = "a", chisq = round(x2, 3), reverse_chisq = TRUE, n_exp = 16, n_nexp = 15, n_cases = 11,
                  n_controls = 20, baseline_risk = 0.45)
  s <- .n1_s(d, "nnt")
  expect_equal(abs(1 / s$es_crude), 9 / 15 - 2 / 16, tolerance = 1e-3)
  expect_match(s$flags_crude, "[INVALID] Minimum possible NNT", fixed = TRUE)
  # eF-06: the table 0 / 121 against 7 / 45 entered by its chi-square, an OR printed with an SE 2.5 times the
  # corrected one (1.4709): under the threshold 3 of a table with an empty cell, no precision message
  e <- data.frame(study_id = "a", chisq = 16.975, reverse_chisq = TRUE, n_exp = 121, n_nexp = 52, n_cases = 7,
                  n_controls = 166, or = 0.025, logor_se = 3.6773)
  expect_equal(sqrt(1 / 0.5 + 1 / 121.5 + 1 / 7.5 + 1 / 45.5), 1.4709, tolerance = 1e-4)
  expect_false(grepl("Precision disagreement", .n1_f(e, "or"), fixed = TRUE))
  # a full table 30 / 100 against 15 / 100 entered by its chi-square beside an SE 2.5 times its own keeps the
  # threshold of 2
  x2b <- unname(suppressWarnings(stats::chisq.test(matrix(c(30, 70, 15, 85), 2, byrow = TRUE), correct = FALSE))$statistic)
  se_b <- sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85)
  fb <- .n1_f(data.frame(study_id = "b", chisq = round(x2b, 3), n_exp = 100, n_nexp = 100, n_cases = 45, n_controls = 155,
                         or = round(30 * 85 / (70 * 15), 3), logor_se = round(2.5 * se_b, 4)), "or")
  expect_match(fb, "[DISCORDANT] Precision disagreement between estimates", fixed = TRUE)
})

test_that("eF-07: the note of the row's own correlation names the pre/post means route only where the row has one", {
  d <- data.frame(study_id = "a", n_exp = 30, mean_pre_sd_exp = 10, mean_sd_exp = 10, mean_change_exp = -5,
                  mean_change_sd_exp = 11.83)
  f <- .n1_f(d, "mdw")
  expect_match(f, "the estimate of this row (from mean_change_sd_single_group) uses no correlation", fixed = TRUE)
  expect_false(grepl("which only the pre/post means route reads", f, fixed = TRUE))
  # with the pre/post means the route exists: the clause stays
  f2 <- .n1_f(transform(d, mean_pre_exp = 50, mean_exp = 45), "mdw")
  expect_match(f2, "which only the pre/post means route reads (0.80 here)", fixed = TRUE)
})

test_that("eH-01: the page of summary() says the rule of a value of no kind holds on a row of two kinds", {
  f <- file.path(system.file(package = "metaConvert"), "..", "R", "functions_summary.R")
  if (!file.exists(f)) f <- file.path(getNamespaceInfo("metaConvert", "path"), "R", "functions_summary.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the rule moved from
  # the table cell to a subsection, so it is read on the roxygen lines joined
  src <- gsub("\\s+", " ", paste(sub("^#'\\s?", "", readLines(f, warn = FALSE)), collapse = " "))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zA-44): "kind" became
  # "estimates that measure different things" and "each set of estimates"
  expect_match(src, "On a row with estimates that measure different things, an effect entered by the user that no method of the row reproduces is flagged only when it disagrees with each set of estimates of the row",
               fixed = TRUE)
  expect_match(src, "Estimates computed at the default pre-post correlation are left out of that comparison",
               fixed = TRUE)
  expect_match(src, "`estimand_gap_med_n_max` participants per group at most", fixed = TRUE)
  expect_false(grepl("the SD that the d of the same method is divided by", src, fixed = TRUE))
})

test_that("the checks after the computation call routes again without changing the notes of the session", {
  # an endpoint d of 10 at 5 per group: the routes the checks call again (the r-sensitivity of E1 / E3 / E5,
  # the SD of a mean difference) give a biserial correlation above 1, whose note is shown once per session;
  # convert_df() run quietly marks no key, and summary() must not mark it either (the state check of
  # test-sweep-mute-rows.R, eB-01 of the verification of 2026-11-23)
  d <- data.frame(study_id = "a", n_exp = 5, n_nexp = 5, mean_pre_exp = 10, mean_pre_sd_exp = 1, mean_exp = 20,
                  mean_sd_exp = 1, mean_pre_nexp = 10, mean_pre_sd_nexp = 1, mean_nexp = 10, mean_sd_nexp = 1)
  e <- get(".mcv_notices", envir = asNamespace("metaConvert"))
  saved <- as.list(e, all.names = TRUE)
  on.exit({
    rm(list = ls(e, all.names = TRUE), envir = e)
    for (nm in names(saved)) assign(nm, saved[[nm]], envir = e)
  }, add = TRUE)
  st <- function() { l <- as.list(e, all.names = TRUE); l[order(names(l))] }
  for (m in c("d", "md")) {
    rm(list = ls(e, all.names = TRUE), envir = e)
    o <- .n1_q(convert_df(d, measure = m, verbose = FALSE))
    s0 <- st()
    .n1_q(summary(o, flags = TRUE, flag_options = .n1_gap))
    expect_identical(st(), s0, info = m)
  }
})
