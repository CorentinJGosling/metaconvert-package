# Lot 1 of 2.0.3 (branch dev/2.0.3, 2026-12-07): the false alarms of the checks after the computation on correct
# pre/post rows of two groups (audit/2026-12-07-fausses-alertes-prepost, from the code audit of 2026-12-06,
# audit/2026-12-06-audit-code/RAPPORT.md). Every finding block fails on the tree of 2.0.2 (pre_tree of that folder);
# the calibration blocks run a small cell of correct rows simulated here.
skip_on_cran()

.v3_flags <- function(d, m = "g", ...) {
  utils::capture.output(s <- suppressMessages(suppressWarnings(
    summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE))))
  f <- if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
  f[is.na(f)] <- ""
  f
}
.v3_tokens <- function(f) trimws(strsplit(f, "; (?=\\[)", perl = TRUE)[[1]])

# correct two-group pre/post rows (normal scores, rounded to 2 decimals as a study prints them). T1: the four means
# and SDs, the mean change and its SD, the paired t of each group; T2: the four means and SDs, the two mean changes, the
# t of the changes and md_change with its SE
.v3_rows <- function(R, n, r, k, h, delta, seed, profile = "T1") {
  set.seed(seed)
  arm <- function(sd0, ch) {
    z0 <- matrix(stats::rnorm(R * n), R, n)
    z1 <- r * z0 + sqrt(1 - r^2) * matrix(stats::rnorm(R * n), R, n)
    pre <- 50 + sd0 * z0; post <- 50 + ch + k * sd0 * z1; cg <- post - pre
    s <- function(m) sqrt(rowSums((m - rowMeans(m))^2) / (n - 1))
    list(m0 = rowMeans(pre), m1 = rowMeans(post), s0 = s(pre), s1 = s(post), mc = rowMeans(cg), sc = s(cg))
  }
  e <- arm(10 * h, 3 + delta * 10); c0 <- arm(10, 3)
  rd <- function(v) round(v, 2)
  pp <- data.frame(n_exp = n, n_nexp = n,
                   mean_pre_exp = rd(e$m0), mean_exp = rd(e$m1), mean_pre_sd_exp = rd(e$s0), mean_sd_exp = rd(e$s1),
                   mean_pre_nexp = rd(c0$m0), mean_nexp = rd(c0$m1), mean_pre_sd_nexp = rd(c0$s0),
                   mean_sd_nexp = rd(c0$s1), mean_change_exp = rd(e$mc), mean_change_nexp = rd(c0$mc))
  if (identical(profile, "T2")) {
    se <- sqrt((e$sc^2 + c0$sc^2) / 2) * sqrt(2 / n)
    return(cbind(pp, student_t_change = rd((e$mc - c0$mc) / se), md_change = rd(e$mc - c0$mc), md_change_se = rd(se)))
  }
  cbind(pp, mean_change_sd_exp = rd(e$sc), mean_change_sd_nexp = rd(c0$sc),
        paired_t_exp = rd(e$mc / (e$sc / sqrt(n))), paired_t_nexp = rd(c0$mc / (c0$sc / sqrt(n))))
}

test_that("E5 reads the direction on the mean difference where both ends give one", {
  # under morris_dz each group of the pre/post means is standardized by its own SD of the change (31 against 3.7 at
  # baseline): the d is -0.54 while the two differences of the means are 5.80 and 5.81
  d <- data.frame(n_exp = 5, n_nexp = 5, mean_pre_exp = 49.07, mean_exp = 57.3, mean_pre_sd_exp = 31.12,
                  mean_sd_exp = 18.44, mean_pre_nexp = 51.24, mean_nexp = 53.67, mean_pre_sd_nexp = 3.72,
                  mean_sd_nexp = 2.87, mean_change_exp = 8.23, mean_change_nexp = 2.43, student_t_change = 0.99,
                  md_change = 5.81, md_change_se = 5.88)
  f <- .v3_flags(d, "g", pre_post_to_smd = "morris_dz")
  expect_false(grepl("Direction disagreement", f, fixed = TRUE))
  # the same row with the mean changes of the two groups exchanged: the t of the changes says so
  s <- d; s$mean_change_exp <- 2.43; s$mean_change_nexp <- 8.23
  f2 <- .v3_flags(s, "g", pre_post_to_smd = "morris_dz")
  expect_match(f2, "[INVALID] Sign of 'student_t_change'", fixed = TRUE)
})

test_that("cD-02: a mean change that is not the difference of its pre/post means is named under every standardizer", {
  d <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_exp = 53.87, mean_exp = 55.84, mean_pre_sd_exp = 13.59,
                  mean_sd_exp = 10.17, mean_pre_nexp = 48.13, mean_nexp = 52.36, mean_pre_sd_nexp = 10.08,
                  mean_sd_nexp = 6.56, mean_change_exp = 3.5, mean_change_sd_exp = 5.17, mean_change_nexp = 4.23,
                  mean_change_sd_nexp = 4.2)
  msg <- paste0("[INFO] Mean change differs from the pre/post means: 3.5 against 1.97 (exposed group) - a change of ",
                "the completers beside the baseline mean of all participants assessed at baseline, or a change ",
                "estimated by a model (least-squares mean), gives such a gap")
  for (st in c("bonett", "cooper", "morris_dav")) expect_match(.v3_flags(d, "g", pre_post_to_smd = st), msg, fixed = TRUE)
  expect_match(.v3_flags(d, "md"), msg, fixed = TRUE)
  # once only under morris_dz, where it was already given
  f <- .v3_flags(d, "g", pre_post_to_smd = "morris_dz")
  expect_equal(lengths(regmatches(f, gregexpr("Mean change differs", f, fixed = TRUE))), 1L)
  # the change of the row as printed: nothing
  s <- d; s$mean_change_exp <- 1.97
  expect_false(grepl("Mean change differs", .v3_flags(s, "g"), fixed = TRUE))
})

test_that("B (pH2): cD-02 reads each pre/post mean at its own printing", {
  # baseline means printed as integers (50.4 and 49.7 printed 50) beside follow-up means printed to two decimals: the
  # changes 2.93 and 1.53 are those of the unrounded means, 0.40 and 0.30 from 3.33 and 1.23, within the 0.5 a mean
  # printed as an integer leaves (2.0.2 read both means to 0.01, the finest decimal of the row)
  d <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_exp = 50, mean_exp = 53.33, mean_pre_sd_exp = 10,
                  mean_sd_exp = 10.21, mean_pre_nexp = 50, mean_nexp = 51.23, mean_pre_sd_nexp = 10,
                  mean_sd_nexp = 9.87, mean_change_exp = 2.93, mean_change_sd_exp = 6.12, mean_change_nexp = 1.53,
                  mean_change_sd_nexp = 6.05)
  for (st in c("morris_dz", "bonett", "cooper")) {
    expect_false(grepl("Mean change differs", .v3_flags(d, "g", pre_post_to_smd = st), fixed = TRUE), info = st)
  }
  expect_false(grepl("Mean change differs", .v3_flags(d, "md"), fixed = TRUE))
  # a gap beyond that rounding (4.5 against 3.33: 1.17 above 0.51) is still named
  s <- d; s$mean_change_exp <- 4.5
  for (st in c("morris_dz", "bonett")) {
    expect_match(.v3_flags(s, "g", pre_post_to_smd = st),
                 "Mean change differs from the pre/post means: 4.5 against 3.33 (exposed group)", fixed = TRUE, info = st)
  }
  # means printed to two decimals keep their rounding (0.01 in all): 3.6 against 3.33 is named
  t2 <- d; t2$mean_pre_exp <- 50.03; t2$mean_exp <- 53.36; t2$mean_change_exp <- 3.6
  expect_match(.v3_flags(t2, "g"), "Mean change differs from the pre/post means: 3.6 against 3.33 (exposed group)",
               fixed = TRUE)
})

test_that("E10 does not compare an endpoint route with a route of the change", {
  d <- data.frame(n_exp = 200, n_nexp = 200, mean_pre_exp = 49.92, mean_exp = 58.13, mean_pre_sd_exp = 15.75,
                  mean_sd_exp = 11.06, mean_pre_nexp = 47.84, mean_nexp = 51.57, mean_pre_sd_nexp = 10.4,
                  mean_sd_nexp = 7.13, mean_change_exp = 8.21, mean_change_sd_exp = 6.23, mean_change_nexp = 3.73,
                  mean_change_sd_nexp = 4.17, paired_t_exp = 18.65, paired_t_nexp = 12.66, r_pre_post_exp = 0.95,
                  r_pre_post_nexp = 0.95)
  expect_false(grepl("Precision disagreement", .v3_flags(d, "g"), fixed = TRUE))
  # an SE of the endpoint entered as its SD is still named between two endpoint routes
  s <- d; s$mean_se_exp <- 0.78; s$mean_se_nexp <- 0.5
  s$mean_sd_exp <- 0.78
  expect_true(any(grepl("^\\[(UNUSUAL|DISCORDANT|INVALID)\\]", .v3_tokens(.v3_flags(s, "g")))))
})

test_that("E10 does not compare two standardizations of one change under the baseline SD", {
  d <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_exp = 50.54, mean_exp = 58.74, mean_pre_sd_exp = 10.99,
                  mean_sd_exp = 16.67, mean_pre_nexp = 50.06, mean_nexp = 52.74, mean_pre_sd_nexp = 10.48,
                  mean_sd_nexp = 16.64, mean_change_exp = 8.2, mean_change_nexp = 2.68, student_t_change = 3.88,
                  md_change = 5.51, md_change_se = 1.42, r_pre_post_exp = 0.95, r_pre_post_nexp = 0.95)
  expect_false(grepl("Precision disagreement", .v3_flags(d, "g"), fixed = TRUE))
  # the same pair under md is one unstandardized difference and stays compared: nothing to say on a correct row
  expect_false(grepl("Precision disagreement", .v3_flags(d, "md"), fixed = TRUE))
})

test_that("a route read on a p-value printed as a bound is left out of the pairs", {
  d <- data.frame(n_exp = 50, n_nexp = 50, mean_pre_exp = 49.83, mean_exp = 63.4, mean_pre_sd_exp = 9.96,
                  mean_sd_exp = 9.85, mean_pre_nexp = 47.85, mean_nexp = 50.75, mean_pre_sd_nexp = 7.75,
                  mean_sd_nexp = 7.14, md_change = 10.67, md_change_ci_lo = 9.21, md_change_ci_up = 12.13,
                  md_change_pval = 0.001)
  toks <- .v3_tokens(.v3_flags(d, "g"))
  named <- toks[!grepl("^\\[INFO\\]", toks) & grepl("md_change_pval", toks, fixed = TRUE)]
  expect_length(named, 0L)
})

test_that("calibration: correct rows of two groups with unequal SDs get no E5, E10 or cD-02", {
  # T1, 50 per group, true r 0.95, SD after 0.7 times the SD before, the exposed group's SDs 1.5 times the other's, no
  # effect: no change is named against its means, and with the true r entered E10 compares no standard errors (on
  # the grid of the audit it named up to all the rows of such cells)
  rows <- .v3_rows(R = 150, n = 50, r = 0.95, k = 0.7, h = 1.5, delta = 0, seed = 2031)
  toks <- unlist(lapply(.v3_flags(rows, "g"), .v3_tokens))
  expect_equal(sum(grepl("Mean change differs", toks, fixed = TRUE)), 0L)
  rows$r_pre_post_exp <- 0.95; rows$r_pre_post_nexp <- 0.95
  toks2 <- unlist(lapply(.v3_flags(rows, "g"), .v3_tokens))
  expect_equal(sum(grepl("Precision disagreement", toks2, fixed = TRUE)), 0L)
  # T2, 5 per group, r 0.95, SD after 1.5 times the SD before, the exposed group's SDs 1.5 times the other's: E5 read on
  # the d opposed 4 to 10 of these 150 correct rows (each group standardized by its own SD), none on the mean difference
  r2 <- .v3_rows(R = 150, n = 5, r = 0.95, k = 1.5, h = 1.5, delta = 0.5, seed = 2031, profile = "T2")
  for (a in list(list(), list(pre_post_to_smd = "morris_dz"))) {
    t2 <- unlist(lapply(do.call(.v3_flags, c(list(r2, "g"), a)), .v3_tokens))
    expect_lte(sum(grepl("Direction disagreement", t2, fixed = TRUE)), 1L)
  }
})

# ---- The maintainer's answers to the questions of lot 1 (2026-12-07, DECISIONS.md point 4 of the folder) ----

# one correct T1 row (two groups, pre/post means and SDs, mean changes and their SDs, paired t), as printed
.v3_t1 <- function(n, pre_e, post_e, s0e, s1e, pre_n, post_n, s0n, s1n, mce, mcn, sce, scn, te, tn) {
  data.frame(n_exp = n, n_nexp = n, mean_pre_exp = pre_e, mean_exp = post_e, mean_pre_sd_exp = s0e,
             mean_sd_exp = s1e, mean_pre_nexp = pre_n, mean_nexp = post_n, mean_pre_sd_nexp = s0n,
             mean_sd_nexp = s1n, mean_change_exp = mce, mean_change_nexp = mcn, mean_change_sd_exp = sce,
             mean_change_sd_nexp = scn, paired_t_exp = te, paired_t_nexp = tn)
}

test_that("eA2: a row with an endpoint and a change route is read in two plans, whatever its minimum and maximum", {
  # correct rows whose endpoint g fell between the pre/post means route and the mean-change route: read as one plan,
  # E2b compared those two standardizations of one change (26% and 52% overlap)
  a <- .v3_t1(20, 48.97, 62.98, 8.13, 5.9, 53.17, 55.04, 8.24, 5.11, 14.01, 1.87, 9.47, 8.45, 6.62, 0.99)
  b <- .v3_t1(50, 48.94, 57.07, 12.38, 19.2, 49.01, 51.44, 11.11, 17.29, 8.13, 2.43, 13.37, 9.8, 4.3, 1.75)
  for (d in list(a, b)) {
    toks <- .v3_tokens(.v3_flags(d, "g"))
    expect_false(any(grepl("Low CI overlap", toks, fixed = TRUE)))
    expect_false(any(grepl("^\\[(UNUSUAL|DISCORDANT|INVALID)\\]", toks)))
  }
  # the exposed group 8 points higher at baseline and after: its minimum and maximum are two change estimates (the
  # endpoint g falls between them), and the row is still read in two plans, so E14 names the baseline difference
  e <- .v3_t1(50, 55.44, 67.76, 8.45, 16.58, 47.81, 50.34, 12.25, 16.64, 12.32, 2.52, 14.23, 12.67, 6.12, 1.41)
  # (3.6 standard errors: read at the threshold of 2.0.3, the default rose to 3.89 after it)
  expect_match(.v3_flags(e, "g", flag_options = list(estimand_gap_z = 3.29)),
               "[DISCORDANT] Endpoint and change estimates differ beyond chance", fixed = TRUE)
  # a row of the change alone: a d of the changes standardized by the baseline SD (no correlation read) beside the mean
  # changes, read at the default correlation of 0.8. The two are of different groups of routes and not compared
  f <- data.frame(n_exp = 10, n_nexp = 10, mean_change_exp = 1.74, mean_change_nexp = 6.15, mean_change_sd_exp = 13.95,
                  mean_change_sd_nexp = 9.25, paired_t_exp = 0.39, paired_t_nexp = 2.1, cohen_d_change = -0.41,
                  cohen_d_change_type = "raw_score", md_change = -4.41, md_change_se = 5.29)
  expect_false(grepl("Low CI overlap", .v3_flags(f, "g"), fixed = TRUE))
})

test_that("eA2: on a row of one plan read by group, a value of no plan is read by the vote and the pooled element keeps its pair", {
  # mean changes under the baseline SD (the routes of the change read by group) with a d of another outcome typed beside
  # them, r entered: the value is read against each route of the row (Q-M1-7) and named with its nearest pair. On the
  # tree of 2.0.2 it was one end of the row ("Large min-max difference"); with the grouping alone it met no route
  u <- data.frame(study_id = "u", n_exp = 20, n_nexp = 20, mean_change_exp = 0.5, mean_change_sd_exp = 2,
                  mean_change_nexp = 0, mean_change_sd_nexp = 2, user_es_crude = 2.5, user_se_crude = 0.4,
                  user_es_original_measure_crude = "d", r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  expect_match(.v3_flags(u, "d"), "Large difference between the entered value and a change estimate", fixed = TRUE)
  # the t of the changes against the mean changes pooled over the two groups (yA-01) stays read on such a row: the SEs
  # of the change entered as their SDs (1 and 1 where the t, 5 / (6.25 sqrt(2 / 40)) = 3.58, implies about 6.25)
  expect_equal(round(5 / (6.25 * sqrt(2 / 40)), 2), 3.58)
  yb <- data.frame(study_id = "yb", n_exp = 40, n_nexp = 40, mean_change_exp = 6, mean_change_sd_exp = 1, mean_change_nexp = 1,
                   mean_change_sd_nexp = 1, student_t_change = 3.58)
  expect_match(.v3_flags(yb), "[DISCORDANT] Zero CI overlap between min and max estimates - min: student_t_change, max: mean_change_sd with one SD pooled over the two groups",
               fixed = TRUE)
  # but the pooled element is not read against a d of the changes of the raw-score type under the imputed correlation,
  # which differs from it by that correlation alone (decision 12 of 2026-12-01): the correct row of the change alone of
  # the block above, and the row yb with such a d, whose pair stays the t and the pooled element
  f <- data.frame(n_exp = 10, n_nexp = 10, mean_change_exp = 1.74, mean_change_nexp = 6.15, mean_change_sd_exp = 13.95,
                  mean_change_sd_nexp = 9.25, paired_t_exp = 0.39, paired_t_nexp = 2.1, cohen_d_change = -0.41,
                  cohen_d_change_type = "raw_score", md_change = -4.41, md_change_se = 5.29)
  expect_false(grepl("CI overlap", .v3_flags(f), fixed = TRUE))
  ya <- transform(yb, cohen_d_change = 0.5, cohen_d_change_type = "raw_score")
  fa <- .v3_flags(ya)
  expect_match(fa, "- min: student_t_change, max: mean_change_sd with one SD pooled over the two groups", fixed = TRUE)
  expect_false(grepl("cohen_d_change", fa, fixed = TRUE))
  # the groups of routes themselves: a correct row of the change alone under morris_dz, mean changes 5 and 1 (SD of the
  # change 8, 100 per group), their paired t, and within-group d of the raw-score type 0.5 and 0.1 (SDs of 10 at both
  # times, so a true correlation of 0.68). The d are converted to d_z with the imputed 0.8, the other routes read none:
  # not compared (read as one group, Low CI overlap 63.5% between paired_t and paired_d)
  g <- data.frame(study_id = "g", n_exp = 100, n_nexp = 100, mean_change_exp = 5, mean_change_sd_exp = 8,
                  mean_change_nexp = 1, mean_change_sd_nexp = 8, paired_t_exp = 6.25, paired_t_nexp = 1.25,
                  paired_d_exp = 0.5, paired_d_nexp = 0.1, paired_d_type = "raw_score")
  expect_false(grepl("CI overlap", .v3_flags(g, "d", pre_post_to_smd = "morris_dz"), fixed = TRUE))
})

test_that("eR: two routes of the change that read the same imputed correlation are compared", {
  # the exposed paired t of another outcome (15 beside a mean change of 9.37 whose own t is 6.33): the two change
  # estimates are read against each other, at the correlation they both impute (re-pinned by lot 3 of 2.0.3: the row
  # had the t entered with the wrong sign, -6.33, which now gives no estimate and its own [INVALID])
  d <- .v3_t1(50, 48.07, 57.44, 10.48, 8.18, 48.96, 52.14, 9.36, 9.94, 9.37, 3.18, 10.47, 10.55, 15, 2.13)
  f <- .v3_flags(d, "g")
  expect_match(f, "[DISCORDANT] Zero CI overlap between two change estimates - mean_change_sd and paired_t", fixed = TRUE)
  s <- .v3_t1(50, 48.07, 57.44, 10.48, 8.18, 48.96, 52.14, 9.36, 9.94, 9.37, 3.18, 10.47, 10.55, -6.33, 2.13)
  f <- .v3_flags(s, "g")
  expect_match(f, "[INVALID] Sign of 'paired_t_exp' (-6.33) disagrees with 'mean_change_exp' (9.37)", fixed = TRUE)
  expect_false(grepl("CI overlap", f, fixed = TRUE))
})

test_that("eF: E5 does not oppose a route standardized group by group to an endpoint route", {
  # correct row, 50 per group, the exposed group's SDs 1.5 times the other's, no effect: the paired t standardizes each
  # group by its own SD of the change (g 0.13) while the endpoint means are -0.42
  d <- .v3_t1(50, 45.34, 49.97, 15.34, 11.28, 51.67, 54.02, 10.34, 7.38, 4.63, 2.35, 5.52, 3.73, 5.93, 4.45)
  expect_false(grepl("Direction disagreement", .v3_flags(d, "g"), fixed = TRUE))
})

test_that("eB3: E14 reads the endpoint against the change on the mean difference", {
  # correct row, 50 per group, SD after 0.7 times the SD before, a large effect: the endpoint g (1.64) and the change g
  # (0.92) differ by their standardizers, not by chance; their mean differences differ by the baseline difference
  # (-1.24, 1.0 SE)
  d <- .v3_t1(50, 48.44, 62.84, 8.05, 6.47, 49.68, 51.82, 8.5, 6.87, 14.4, 2.14, 8.31, 8.21, 12.25, 1.84)
  expect_false(grepl("Endpoint and change estimates differ", .v3_flags(d, "g"), fixed = TRUE))
  # a real baseline difference (the exposed group 8 points higher at baseline and after): named, read on the md
  e <- d; e$mean_pre_exp <- 56.44; e$mean_exp <- 70.84
  f <- .v3_flags(e, "g")
  expect_match(f, "[DISCORDANT] Endpoint and change estimates differ beyond chance: g = ", fixed = TRUE)
  expect_match(f, "md = ", fixed = TRUE)
  expect_match(f, "times what a baseline difference between the groups gives by chance (1.66)", fixed = TRUE)
})

test_that("1a: the rounding of the printed baseline means is taken off the gap of E14", {
  # 800 per group, SD 4: the SE of the baseline difference is 0.2. Baseline means printed as integers (50 and 51 for
  # 50.45 and 50.52): the endpoint and the change of the pre/post means differ by 1, which the rounding explains
  sd4 <- 4 / sqrt(800)
  d <- .v3_t1(800, 50, 55.47, 4, 4, 51, 53.53, 4, 4, 5.02, 3.01, 4, 4, round(5.02 / sd4, 2), round(3.01 / sd4, 2))
  expect_false(grepl("Endpoint and change estimates differ", .v3_flags(d, "g"), fixed = TRUE))
  # a baseline difference beyond the rounding (50 and 53): named, with the gap beyond the rounding
  e <- d; e$mean_nexp <- 55.61; e$mean_pre_nexp <- 53
  f <- .v3_flags(e, "g")
  expect_match(f, "[DISCORDANT] Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_match(f, "beyond the rounding of the printed values), ", fixed = TRUE)
})

test_that("5: E5 takes the rounding of the printed values off the gap it reads against chance", {
  # 800 per group, SD 4, baseline means printed 50 and 51: the endpoint md is -0.5 and the change of the pre/post means
  # 0.5, the two g on either side of 0 (0.125). Their gap, 1, is the rounding of the two baseline means: no direction
  # disagreement, and no E14
  d <- data.frame(n_exp = 800, n_nexp = 800, mean_pre_exp = 50, mean_exp = 53.4, mean_pre_sd_exp = 4, mean_sd_exp = 4,
                  mean_pre_nexp = 51, mean_nexp = 53.9, mean_pre_sd_nexp = 4, mean_sd_nexp = 4)
  f <- .v3_flags(d, "g")
  expect_false(grepl("Direction disagreement", f, fixed = TRUE))
  expect_false(grepl("Endpoint and change estimates differ", f, fixed = TRUE))
})

test_that("1b: the message of E14 on an endpoint against a change ends on the non-randomised study and the ANCOVA", {
  d <- .v3_t1(50, 56.44, 70.84, 8.05, 6.47, 49.68, 51.82, 8.5, 6.87, 14.4, 2.14, 8.31, 8.21, 12.25, 1.84)
  toks <- .v3_tokens(.v3_flags(d, "g"))
  e14 <- toks[grepl("Endpoint and change estimates differ", toks, fixed = TRUE)]
  expect_length(e14, 1L)
  expect_true(endsWith(e14, paste0("check the baseline means and which one the review pools. In a non-randomised ",
                                   "study the baseline difference can be real. An estimate adjusted for the baseline ",
                                   "(ANCOVA), when the study reports one, is preferred to both.")))
})

test_that("V72 (eS): an SD of a pre/post row that is the other SDs divided by the square root of n", {
  # 25 per group, the other SDs 8.4, 8.5, 8.6: an SD of 1.70 is 8.5 / sqrt(25)
  d <- data.frame(n_exp = 25, n_nexp = 25, mean_pre_exp = 50.12, mean_exp = 55.31, mean_pre_sd_exp = 1.70,
                  mean_sd_exp = 8.4, mean_pre_nexp = 50.47, mean_nexp = 52.08, mean_pre_sd_nexp = 8.5,
                  mean_sd_nexp = 8.6)
  f <- .v3_flags(d, "g")
  expect_match(f, paste0("[UNUSUAL] 'mean_pre_sd_exp' = 1.7 is about the other SDs of this row (median 8.5) divided ",
                         "by the square root of its group size (25): possibly a standard error entered as a standard ",
                         "deviation, or a baseline SD narrowed by an inclusion criterion on this score"), fixed = TRUE)
  # an endpoint SD: the same sentence without the inclusion criterion
  e <- d; e$mean_pre_sd_exp <- 8.4; e$mean_sd_exp <- 1.70
  f2 <- .v3_flags(e, "g")
  expect_match(f2, paste0("[UNUSUAL] 'mean_sd_exp' = 1.7 is about the other SDs of this row (median 8.5) divided by ",
                          "the square root of its group size (25): possibly a standard error entered as a standard ",
                          "deviation"), fixed = TRUE)
  expect_false(grepl("inclusion criterion", f2, fixed = TRUE))
  # condition a of the answer: an SD printed 2 can be 2.5, so 8.5 / 2.5 = 3.4 is not far enough below the others
  # (the first gate needs a ratio above 2 exp(3.09 / sqrt(24)) = 3.76); read as 2 it was (4.25)
  g <- d; g$mean_pre_sd_exp <- 2
  expect_false(grepl("divided by the square root of its group size", .v3_flags(g, "g"), fixed = TRUE))
  # data kept: the row still has its estimate from the means
  s <- suppressMessages(suppressWarnings(summary(convert_df(d, measure = "g", verbose = FALSE))))
  expect_true(is.finite(s$es_crude[1]))
})

test_that("calibration: E14 on correct rows of 5 per group stays at its nominal level", {
  # T1 and T2, 5 per group, r 0.5, SD after 1.5 times the SD before, the exposed group's SDs 1.5 times the other's:
  # read on the d E14 named 4 and 7 of these 150 correct rows, read on the mean difference 1 and 1 (the threshold of
  # 2.58 below 40 participants names 1% by construction)
  r1 <- .v3_rows(R = 150, n = 5, r = 0.5, k = 1.5, h = 1.5, delta = 0.5, seed = 2046)
  r2 <- .v3_rows(R = 150, n = 5, r = 0.5, k = 1.5, h = 1.5, delta = 0.5, seed = 2047, profile = "T2")
  for (rr in list(r1, r2)) {
    toks <- unlist(lapply(.v3_flags(rr, "g"), .v3_tokens))
    expect_lte(sum(grepl("Endpoint and change estimates differ", toks, fixed = TRUE)), 2L)
  }
})

test_that("calibration (guard pin, passes on the tree of 2.0.2): V72 names no correct row", {
  for (cl in list(c(10, 0.5, 0.7, 1.5), c(25, 0.95, 1.5, 1.5), c(50, 0.3, 0.7, 1))) {
    rr <- .v3_rows(R = 150, n = cl[1], r = cl[2], k = cl[3], h = cl[4], delta = 0.5, seed = 2050 + cl[1])
    toks <- unlist(lapply(.v3_flags(rr, "g"), .v3_tokens))
    expect_equal(sum(grepl("divided by the square root of its group size", toks, fixed = TRUE)), 0L)
  }
})
