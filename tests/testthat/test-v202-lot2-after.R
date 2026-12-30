# Lot 2 of 2.0.2 (branch dev/2.0.2, 2026-11-30): the checks after the computation. Findings aD-01, aD-02, aG-01, aG-02
# and aA-01 of the verification of 2026-11-28 (audit/2026-11-16-audit-large/verif7/RAPPORT.md). Every block fails on the
# tree of v2.0.1 (audit/2026-11-30-v202/pre_tree).
skip_on_cran()

# (after 2.0.3 an endpoint against a change is an alert from 3.89 standard errors, 3.29 in small studies: these blocks
# test which routes E14 reads and what its message says, at the thresholds they were written for)
.l2_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.l2_f <- function(d, m = "d", ...) {
  utils::capture.output(s <- suppressMessages(suppressWarnings(
    summary(convert_df(d, measure = m, verbose = FALSE, flag_options = .l2_gap, ...), flags = TRUE))))
  paste(c(s$flags_crude, s$flags_adjusted, s$flags), collapse = "; ")
}

test_that("aD-01: one correlation printed gives the printed value back", {
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the endpoint
  # enters as its Cohen's d, (57.67 - 52.76) / 10.02 = 0.49)
  a <- data.frame(n_exp = 120, n_nexp = 120, mean_pre_sd_exp = 6.845, cohen_d = 0.49,
                  mean_sd_exp = 8.02, mean_pre_sd_nexp = 12.707,
                  mean_sd_nexp = 11.675, mean_change_exp = 2.2, mean_change_sd_exp = 4.044, mean_change_nexp = 2.76,
                  mean_change_sd_nexp = 6.444, r_pre_post_exp = 0.86362, r_pre_post_nexp = 0.86362)
  f <- .l2_f(a, "d", pre_post_to_smd = "morris_dz")
  m <- regmatches(f, regexpr("of the row [(][^)]*[)]: [0-9.]+", f))
  expect_length(m, 1L)
  r <- as.numeric(sub(".*of the row [(]([0-9.]+)[)].*", "\\1", m))
  v <- as.numeric(sub(".*[)]: ([0-9.]+)$", "\\1", m))
  expect_equal(signif((2.2 / 4.044 - 2.76 / 6.444) * sqrt(2 * (1 - r)), 4), v)
  expect_equal(v, 0.06043)
})

test_that("aD-02: a correlation above the band read on a paired t names the paired t, not an absent SD", {
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the changes 6
  # and 0.5 are entered and the endpoint enters as its Cohen's d, 5.5 / 10.61 = 0.52)
  h <- data.frame(n_exp = 120, n_nexp = 120, mean_pre_sd_exp = 9.8, mean_sd_exp = 11, mean_pre_sd_nexp = 9.9,
                  mean_sd_nexp = 10.2, cohen_d = 0.52, mean_change_exp = 6, mean_change_nexp = 0.5, paired_t_exp = 51,
                  paired_t_nexp = 0.9)
  f <- .l2_f(h, "d", pre_post_to_smd = "morris_dz")
  expect_match(f, "0.999 (exposed group, from the paired t), is above", fixed = TRUE)
  expect_match(f, "A measure that hardly varies over time gives such a correlation: check the paired t", fixed = TRUE)
  expect_false(grepl("check the SD of the change", f, fixed = TRUE))
  # read on an SD of the change, the advice on an SE entered as its SD stays
  s <- h[, setdiff(names(h), c("paired_t_exp", "paired_t_nexp"))]
  s$mean_change_exp <- 6; s$mean_change_sd_exp <- 1.29; s$mean_change_nexp <- 0.5; s$mean_change_sd_nexp <- 6
  f2 <- .l2_f(s, "d", pre_post_to_smd = "morris_dz")
  expect_match(f2, "and so does the SE of the change entered as its SD: check the SD of the change", fixed = TRUE)
})

test_that("aG-01: the r note of an E14 pair reads a verdict that changes inside the interval of r", {
  s939 <- data.frame(study_id = "s939", n_exp = 30, n_nexp = 30, mean_pre_exp = 29.2, mean_pre_sd_exp = 5.3, mean_exp = 38.2,
                     mean_sd_exp = 5.5, mean_pre_nexp = 29.5, mean_pre_sd_nexp = 5.5, mean_nexp = 29.2, mean_sd_nexp = 5.1,
                     mean_change_exp = 9, mean_change_sd_exp = 1.8, mean_change_nexp = -0.2, mean_change_sd_nexp = 2.1)
  # (re-pinned by eB3 of 2.0.3: E14 reads the md of the pair, 9 against 9.2, a gap of 0.2 within the rounding of the
  # baseline means 29.2 and 29.5: s939, a correct row, is no longer named)
  e <- grep("Endpoint and change estimates differ", strsplit(.l2_f(s939), "; ", fixed = TRUE)[[1]], value = TRUE)
  expect_length(e, 0L)
  # the change of sign is read where the endpoint gives no md: a Cohen's d of 3.27 beside changes 8 and 0 (SD of the
  # change 2) under the default standardizer, the d_rm of the changes 4 sqrt(2 (1 - r)): 5.2 times at the default 0.8,
  # -5.2 at 0.5 and 19.1 at 0.99, reported at both ends but of the other sign at 0.5: the note
  z <- (3.27 - 4 * sqrt(2 * (1 - c(0.5, 0.8, 0.99)))) / sqrt(2 / 100)
  expect_true(all(abs(z) > 3.29)); expect_lt(z[1], 0); expect_gt(z[2], 0)
  sg <- data.frame(study_id = "sg", n_exp = 100, n_nexp = 100, cohen_d = 3.27, mean_change_exp = 8, mean_change_sd_exp = 2,
                   mean_change_nexp = 0, mean_change_sd_nexp = 2)
  eg <- grep("Endpoint and change estimates differ", strsplit(.l2_f(sg), "; ", fixed = TRUE)[[1]], value = TRUE)
  expect_length(eg, 1L)
  expect_match(eg, "r-sensitive", fixed = TRUE)
})

test_that("aG-02: F2's ceiling on two groups reads each group's own baseline SD under pool_sd = FALSE", {
  cc <- data.frame(study_id = "c", n_exp = 3, n_nexp = 3, mean_pre_exp = 49.86, mean_pre_sd_exp = 9.87, mean_exp = 51.37,
                   mean_sd_exp = 6.93, mean_pre_nexp = 49.10, mean_pre_sd_nexp = 2.25, mean_nexp = 50.11, mean_sd_nexp = 9.28)
  f <- .l2_f(cc, "d", es_selected = "hierarchy", hierarchy = "means_sd_pre_post > means_sd")
  expect_false(grepl("Implausibly large SE", f, fixed = TRUE))
  # the ceiling read with each group's own term: 2.5 sqrt(L (1/3 + 1/3) + d^2 / 12), L (1/3 + 1/3) = 3.927
  expect_gt(2.5 * sqrt(3.927 + 0.2959^2 / 12), 2.439)
})

test_that("aA-01: the note on a converted value reads the rounding of the value and its interval through the conversion", {
  s1 <- data.frame(study_id = "s1", n_exp = 86, n_nexp = 72, n_cases_exp = 30, n_controls_exp = 56, n_cases_nexp = 25,
                   n_controls_nexp = 47, user_es_crude = 1.01, user_ci_lo_crude = 0.52, user_ci_up_crude = 1.94,
                   user_es_original_measure_crude = "or")
  for (m in c("g", "d", "r", "z")) expect_false(grepl("Entered value converted", .l2_f(s1, m), fixed = TRUE), info = m)
  # an md printed to one decimal with its interval, equal variances, under or: no note
  md1 <- data.frame(study_id = "m", n_exp = 44, n_nexp = 44, mean_exp = 5.60, mean_sd_exp = 0.54, mean_nexp = 5.05,
                    mean_sd_nexp = 0.56, user_es_crude = 0.5, user_ci_lo_crude = 0.3, user_ci_up_crude = 0.8,
                    user_es_original_measure_crude = "md")
  for (m in c("g", "or")) expect_false(grepl("Entered value converted", .l2_f(md1, m), fixed = TRUE), info = m)
})

test_that("yF-02: a rank test that is not significant leaves the ends of the row instead of silencing E5", {
  # the means of the two groups exchanged in extraction, medians and quartiles correct, a correct z of 1.20
  card <- data.frame(study_id = "card", n_exp = 25, n_nexp = 25, mean_exp = 19.8, mean_sd_exp = 6.0, mean_nexp = 20.7,
                     mean_sd_nexp = 6.0, med_exp = 20.6, q1_exp = 16.6, q3_exp = 24.7, med_nexp = 19.7, q1_nexp = 15.7,
                     q3_nexp = 23.8)
  for (m in c("d", "or")) {
    expect_match(.l2_f(card, m), "Direction disagreement", fixed = TRUE, info = paste(m, "without z"))
    f <- .l2_f(transform(card, mann_whitney_z = 1.20), m)
    expect_match(f, "Direction disagreement", fixed = TRUE, info = paste(m, "with z"))
    expect_match(f, "min: means_sd, max: med_quarts", fixed = TRUE, info = m)
  }
})

test_that("yG-01: the direction of a rank test is read against the medians in the direction the row gives them", {
  b1 <- data.frame(study_id = "b1", n_exp = 30, n_nexp = 30, q1_exp = 6, med_exp = 10, q3_exp = 14, q1_nexp = 11,
                   med_nexp = 15, q3_nexp = 19, reverse_med = TRUE, mann_whitney_u = 300)
  for (m in c("d", "g", "r", "z", "or")) {
    expect_false(grepl("Direction of 'mann_whitney_u'", .l2_f(b1, m), fixed = TRUE), info = m)
    # the same row without reverse_med: the forgotten flag is still named
    expect_match(.l2_f(transform(b1, reverse_med = FALSE), m), "Direction of 'mann_whitney_u'", fixed = TRUE, info = m)
  }
  # the means are not read at all (yG-05, below), reversed or not
  b4 <- data.frame(study_id = "b4", n_exp = 30, n_nexp = 30, mean_exp = 10, mean_nexp = 15, reverse_means = TRUE,
                   mann_whitney_u = 300)
  expect_false(grepl("Direction of 'mann_whitney_u'", .l2_f(b4, "d"), fixed = TRUE))
  expect_false(grepl("Direction of 'mann_whitney_u'", .l2_f(transform(b4, reverse_means = FALSE), "d"), fixed = TRUE))
})

test_that("yG-05: the direction of a rank test is read against the medians only, and the message names a difference of shape", {
  # a lognormal group against a normal one, the z of the ranks significant at 1% while the mean of the skewed group is
  # the higher one: correct data, read neither by the means nor by the mean changes beside the z of the changes
  mm <- data.frame(study_id = "m", n_exp = 200, n_nexp = 200, mann_whitney_z = 3.1, mean_exp = 1.55, mean_nexp = 1.6)
  expect_false(grepl("Direction of", .l2_f(mm, "d"), fixed = TRUE))
  zc <- data.frame(study_id = "c", n_exp = 200, n_nexp = 200, mann_whitney_z_change = 3.1, mean_change_exp = -3,
                   mean_change_nexp = 1)
  expect_false(grepl("Direction of", .l2_f(zc, "d"), fixed = TRUE))
  md <- data.frame(study_id = "d", n_exp = 30, n_nexp = 30, mann_whitney_u = 300, med_exp = 12, med_nexp = 15)
  expect_match(.l2_f(md, "d"), "check it, unless the two groups differ in shape, as skewed or zero-inflated scores can",
               fixed = TRUE)
})

test_that("yA-01: the t of the changes is compared with the mean changes at one pooled SD of the change", {
  # the card of the fiche: correct, the t computed by hand with the pooled SD
  card <- data.frame(study_id = "card", n_exp = 20, n_nexp = 20, mean_change_exp = 9.5, mean_change_sd_exp = 16,
                     mean_change_nexp = 0.5, mean_change_sd_nexp = 8, student_t_change = 2.25)
  for (pp in c("bonett", "morris_dz")) {
    f <- .l2_f(card, "d", pre_post_to_smd = pp)
    expect_false(grepl("CI overlap|dispersion|min-max|Direction disagreement", f), info = pp)
  }
  # the SD of the change of the exposed group entered as its SE (16 / sqrt(20)): still seen, on the pooled version
  bad <- transform(card, mean_change_sd_exp = 3.58)
  f <- .l2_f(bad, "d")
  expect_match(f, "Low CI overlap between min/max estimates: 30.14% (threshold: 85%) - min: student_t_change, max: mean_change_sd with one SD pooled over the two groups", fixed = TRUE)
  # the two routes read the same correlation: no r note on that pair
  expect_false(grepl("one SD pooled over the two groups (r-sensitive", f, fixed = TRUE))
  # the paired t of each group has no pooled version: the pair is not compared
  pt <- data.frame(study_id = "card2", n_exp = 20, n_nexp = 20, paired_t_exp = 2.66, paired_t_nexp = 0.28,
                   mean_change_exp = 9.5, mean_change_nexp = 0.5, student_t_change = 2.25)
  expect_false(grepl("CI overlap", .l2_f(pt, "d"), fixed = TRUE))
  # the pooled version by hand: d = 9 / 12.6491 x sqrt(2 (1 - 0.8)) under cooper, as the t of the changes gives
  pooled <- es_from_mean_change_sd(9.5, 3.58, 0.5, 8, n_exp = 20, n_nexp = 20, pool_sd = TRUE)
  expect_equal(pooled$d, (9 / sqrt((19 * 3.58^2 + 19 * 8^2) / 38)) * sqrt(2 * (1 - 0.8)), tolerance = 1e-6)
  # E5 reads the t against the pooled version: a reverse flag set on the mean changes and not on the t is named
  rv <- data.frame(study_id = "rv", n_exp = 40, n_nexp = 40, mean_change_exp = -6, mean_change_nexp = -2,
                   mean_change_sd_exp = 6, mean_change_sd_nexp = 6, student_t_change = -2.98,
                   reverse_mean_change = TRUE, reverse_student_t_change = FALSE,
                   r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  for (m in c("g", "md")) {
    expect_match(.l2_f(rv, m), "Direction disagreement: min ES = -[^;]* - check group labeling - min: student_t_change, max: mean_change_sd with one SD pooled over the two groups", info = m)
  }
  # correct, unequal SDs: the g of each group standardized by its own SD has the other sign, and no direction is named
  us <- data.frame(study_id = "us", n_exp = 40, n_nexp = 40, mean_change_exp = 5, mean_change_nexp = 3,
                   mean_change_sd_exp = 10, mean_change_sd_nexp = 4, student_t_change = 1.17,
                   r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  f <- .l2_f(us, "g")
  expect_match(f, "Standardizations disagree in sign", fixed = TRUE)
  expect_false(grepl("Direction disagreement", f, fixed = TRUE))
})

test_that("yF-01: the t or F of the changes at an imputed correlation is not compared with the pre/post means", {
  f1 <- data.frame(study_id = "f1", n_exp = 30, n_nexp = 30, mean_pre_exp = 19.4, mean_pre_sd_exp = 9.8, mean_exp = 25.2,
                   mean_sd_exp = 10.1, mean_pre_nexp = 20.0, mean_pre_sd_nexp = 10.3, mean_nexp = 20.7, mean_sd_nexp = 9.7,
                   anova_f_change = 4.89)
  for (pp in c("bonett", "cooper", "morris_dz")) {
    expect_false(grepl("CI overlap", .l2_f(f1, "d", pre_post_to_smd = pp), fixed = TRUE), info = pp)
  }
  # the baseline SD of the exposed group entered as its SE moves the d of the pre/post means and not their md: E14 reads
  # the md (re-pinned by eB3 of 2.0.3) and says nothing, and the check of the SDs of a row names it (eS of 2.0.3)
  bl <- transform(f1, mean_pre_sd_exp = 1.79)
  fb <- .l2_f(bl, "d")
  expect_match(fb, "[UNUSUAL] 'mean_pre_sd_exp' = 1.79 is about the other SDs of this row", fixed = TRUE)
  expect_false(grepl("differ beyond chance", fb, fixed = TRUE))
  # the ends of the row are read without the F: with the exposed scores 10 points lower at both times (a baseline
  # difference of 10.6), E14 reads the endpoint against the pre/post means as on the row without the F
  im <- transform(f1, mean_pre_exp = 9.4, mean_exp = 15.2)
  e14 <- function(f) grep("Endpoint and change estimates differ", strsplit(f, "; ", fixed = TRUE)[[1]], value = TRUE)
  ei <- e14(.l2_f(im, "d"))
  expect_length(ei, 1L)
  expect_match(ei, "d = -0.5554 (means_sd) and 0.5239 (means_sd_pre_post), md = -5.5 and 5.1", fixed = TRUE)
  expect_identical(ei, e14(.l2_f(im[, setdiff(names(im), "anova_f_change")], "d")))
  # the sign does not depend on the correlation: a t entered with the wrong sign is still opposed to the pre/post means
  ft <- transform(f1[, setdiff(names(f1), "anova_f_change")], student_t_change = -2.21)
  expect_match(.l2_f(ft, "d"), "Direction disagreement: min ES = -0.361, max ES = 0.524 - check group labeling - min: student_t_change, max: means_sd_pre_post", fixed = TRUE)
  # with the mean changes pooled beside the t, the t is in no pair (re-pinned by eR of 2.0.3: at an imputed correlation
  # the mean changes and the pre/post means read it in different ways, so they are not compared either)
  mc <- transform(ft, student_t_change = 2.21, mean_change_exp = 5.8, mean_change_sd_exp = 8.9, mean_change_nexp = 0.7,
                  mean_change_sd_nexp = 8.96)
  f <- .l2_f(mc, "d", pool_sd = TRUE)
  expect_false(grepl("min: mean_change_sd, max: means_sd_pre_post", f, fixed = TRUE))
  expect_false(grepl("student_t_change", f, fixed = TRUE))
})

test_that("yF-03: E5 reads an endpoint and a change estimate beyond chance only, as E14 does", {
  f3 <- data.frame(study_id = "f3", n_exp = 10, n_nexp = 10, mean_exp = 24.4, mean_sd_exp = 10.1, mean_nexp = 23.0,
                   mean_sd_nexp = 9.9, student_t_change = -0.40)
  for (m in c("d", "or")) expect_false(grepl("Direction disagreement", .l2_f(f3, m), fixed = TRUE), info = m)
  expect_false(grepl("Direction disagreement", .l2_f(f3, "d", pre_post_to_smd = "morris_dz"), fixed = TRUE))
  # beyond chance (a t of another outcome): E14 and the hint of E5 stay
  f <- .l2_f(transform(f3, student_t_change = -6), "d")
  expect_match(f, "Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_match(f, "Direction disagreement: min ES = -1.697, max ES = 0.14 - check group labeling", fixed = TRUE)
  # under morris_dz, with no correlation known, the change route is read as it stands: exchanged endpoint means are seen
  e <- data.frame(study_id = "e", n_exp = 50, n_nexp = 50, mean_exp = 26, mean_sd_exp = 10, mean_nexp = 20, mean_sd_nexp = 10,
                  student_t_change = 3.4)
  expect_false(grepl("Direction disagreement", .l2_f(e, "d", pre_post_to_smd = "morris_dz"), fixed = TRUE))
  expect_match(.l2_f(transform(e, mean_exp = 20, mean_nexp = 26), "d", pre_post_to_smd = "morris_dz"),
               "Direction disagreement: min ES = -0.6, max ES = 0.68 - check group labeling", fixed = TRUE)
  # at 100 participants the pair is opposed beyond 2.58 chance SEs, at any size (decided by the maintainer on 2026-12-01):
  # an endpoint d of -0.25 against a change d of 0.278 is 2.64 SEs apart, against 0.253 2.51 SEs apart
  e2 <- data.frame(study_id = "e2", n_exp = 50, n_nexp = 50, mean_exp = 20, mean_sd_exp = 10, mean_nexp = 22.5,
                   mean_sd_nexp = 10, student_t_change = 2.2)
  expect_match(.l2_f(e2, "d"), "Direction disagreement: min ES = -0.25, max ES = 0.278 - check group labeling", fixed = TRUE)
  expect_false(grepl("Direction disagreement", .l2_f(transform(e2, student_t_change = 2.0), "d"), fixed = TRUE))
})

test_that("Q-R1-1: under r and z two estimates converted from an SMD are read at the minimum difference of the SMDs", {
  # endpoint means (d 0.20) and a t (d 0.28), 1500 per group: 0.08 apart on d, below the 0.1 of the SMDs, so nothing
  # under g, and no longer anything under r and z (0.05 apart on r, below 0.627 x 0.1)
  n <- 1500
  c2 <- data.frame(study_id = "s2", n_exp = n, n_nexp = n, mean_exp = 52, mean_nexp = 50, mean_sd_exp = 10,
                   mean_sd_nexp = 10, student_t = round(0.28 / sqrt(2 / n), 2))
  for (m in c("g", "r", "z")) expect_false(grepl("CI overlap", .l2_f(c2, m), fixed = TRUE), info = m)
  # with a correlation the study reports, the minimum difference stays the correlation's own (0.03)
  c3 <- data.frame(study_id = "s3", n_exp = n, n_nexp = n, mean_exp = 52, mean_nexp = 50, mean_sd_exp = 10,
                   mean_sd_nexp = 10, pearson_r = 0.16, n_sample = 2 * n)
  for (m in c("r", "z")) expect_match(.l2_f(c3, m), "Low CI overlap between min/max estimates: 38.38% (threshold: 85%) - min: means_sd, max: pearson_r", fixed = TRUE)
  # the maintainer's card: a study r of 0.31 at n = 1200 beside the review's 0.37 [0.32, 0.42], 0.06 apart
  c1 <- data.frame(study_id = "s1", pearson_r = 0.31, n_sample = 1200, user_es_crude = 0.37, user_ci_lo_crude = 0.32,
                   user_ci_up_crude = 0.42, user_es_original_measure_crude = "r")
  expect_match(.l2_f(c1, "r"), "Low CI overlap between min/max estimates: 24.85% (threshold: 85%) - min: pearson_r, max: user_input_crude", fixed = TRUE)
  # a value entered as a correlation beside the endpoint means (r 0.125): 0.045 apart, read at 0.03, typed 'r' or with a
  # blank label (the measure analysed)
  c4 <- data.frame(study_id = "s4", n_exp = n, n_nexp = n, mean_exp = 52, mean_nexp = 50, mean_sd_exp = 10,
                   mean_sd_nexp = 10, user_es_crude = 0.17, user_ci_lo_crude = 0.14, user_ci_up_crude = 0.20,
                   user_es_original_measure_crude = "r")
  expect_match(.l2_f(c4, "r"), "Low CI overlap between min/max estimates: 24.08% (threshold: 85%) - min: means_sd, max: user_input_crude", fixed = TRUE)
  expect_match(.l2_f(transform(c4, user_es_original_measure_crude = NA), "z"), "Low CI overlap between min/max estimates: 25.42%", fixed = TRUE)
})

test_that("aH-03: the r note of an E14 pair reads the correlation up to 0.99", {
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair, 0 against 5.5, which reads no
  # correlation, so the row p1 has no note under either standardizer)
  p1 <- data.frame(study_id = "p1", n_exp = 100, n_nexp = 100, mean_pre_exp = 50, mean_pre_sd_exp = 10, mean_exp = 55.5,
                   mean_sd_exp = 11, mean_pre_nexp = 55.5, mean_pre_sd_nexp = 10, mean_nexp = 55.5, mean_sd_nexp = 11)
  for (pp in c("cooper", "morris_dz")) {
    f <- .l2_f(p1, "d", pre_post_to_smd = pp)
    expect_match(f, "md = 0 and 5.5, a difference of 5.5 (4.95 beyond the rounding of the printed values), 3.5 times",
                 fixed = TRUE, info = pp)
    expect_false(grepl("r-sensitive", f, fixed = TRUE), info = pp)
  }
  # the rule is read where the endpoint gives no md: a Cohen's d of 0 beside changes 5.5 and 0 with an SD of the change
  # of 3.5, under cooper at the default 0.8. z by hand at r 0.5, 0.8, 0.95, 0.99: the verdict moves at 0.99 only (the
  # default 0.8 + 0.3, clamped at 0.99)
  z <- 5.5 / 3.5 * sqrt(2 * (1 - c(0.5, 0.8, 0.95, 0.99))) / sqrt(2 / 100)
  expect_equal(z, c(11.11, 7.028, 3.514, 1.571), tolerance = 1e-3)
  c1 <- data.frame(study_id = "c1", n_exp = 100, n_nexp = 100, cohen_d = 0, mean_change_exp = 5.5, mean_change_sd_exp = 3.5,
                   mean_change_nexp = 0, mean_change_sd_nexp = 3.5)
  expect_match(.l2_f(c1, "d", pre_post_to_smd = "cooper"), "differ beyond chance[^;]*r-sensitive")
})

test_that("aH-04: the band of a represented value reads the group sizes its twin read", {
  # a correct md of Welch's interval at 5 / 3 entered with SEs, n_nexp blank beside n_sample 8: means_se completes 3
  p4 <- data.frame(study_id = "p4", n_exp = 5, n_nexp = NA, n_sample = 8, mean_exp = 64.8, mean_nexp = 58.3,
                   mean_se_exp = 7.5 / sqrt(5), mean_se_nexp = 10 / sqrt(3), user_es_crude = 6.5, user_ci_lo_crude = -13.4,
                   user_ci_up_crude = 26.3, user_es_original_measure_crude = "md")
  for (m in c("g", "d")) expect_false(grepl("CI overlap", .l2_f(p4, m), fixed = TRUE), info = m)
})

test_that("aH-05: E10 reads the SDs of each endpoint route in the kind that route reads", {
  # the SE route reads the SDs 20 and 5 (Welch SE 6.3465, pooled 2.5699, ratio 2.470), not the SDs 10 and 10
  p3 <- function(mdse) data.frame(study_id = "p3", n_exp = 10, n_nexp = NA, n_sample = 100, mean_exp = 50, mean_nexp = 40,
                                  mean_sd_exp = 10, mean_sd_nexp = 10, mean_se_exp = 20 / sqrt(10),
                                  mean_se_nexp = 5 / sqrt(90), md = 10.4, md_se = mdse)
  expect_false(grepl("Precision disagreement", .l2_f(p3(2.6), "md"), fixed = TRUE))
  expect_match(.l2_f(p3(1.0), "md"), "ratio 2.6 once the difference between a Welch and a pooled-SD standard error is set aside", fixed = TRUE)
})

test_that("aH-06: four forms of messages that no block read", {
  # (1) the plural of the split warning
  e <- data.frame(study_id = "S", ps = "exp", n_exp = c(25, 25, 30, 28), n_nexp = NA, n_sample = 120,
                  mean_exp = c(12, 14, 13, 11), mean_sd_exp = c(3, 4, 5, 4), mean_nexp = 10, mean_sd_nexp = 3.5,
                  discard = c(NA, NA, "yes", "yes"))
  w <- character(0)
  withCallingHandlers(pool_arms(e, "study_id", "ps", method = "split"),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("The rows marked in 'discard' are left out of the split.", w, fixed = TRUE)))
  # (2) the note of bA-02 names the measure as summary() shows it: or, not logor
  a15 <- data.frame(study_id = "a15", n_exp = 17, n_nexp = 147, mean_exp = 59.1, mean_nexp = 50, mean_sd_exp = 7.4,
                    mean_sd_nexp = 10.2, user_es_crude = 9.1, user_ci_lo_crude = 5.2, user_ci_up_crude = 13,
                    user_es_original_measure_crude = "md")
  expect_match(.l2_f(a15, "or"), "Entered value converted to or = 8.373, where means_sd gives 5.246", fixed = TRUE)
  # (3) the I-N note names the non-exposed group of 2 that the SE route completed from n_sample
  p8 <- data.frame(study_id = "p8", n_exp = 30, n_sample = 32, mean_change_exp = 5, mean_change_se_exp = 1.5,
                   mean_change_nexp = 1, mean_change_se_nexp = 2)
  iv <- attr(suppressWarnings(suppressMessages(convert_df(p8, measure = "g", verbose = FALSE))), "input_validation")
  expect_true(any(grepl("with 'n_sample' = 32 and 'n_exp' = 30 (a non-exposed group of 2)", unlist(iv), fixed = TRUE)))
  # (4) two groups whose statistics of the change no correlation gives, of two kinds, each named by its own
  # (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no correlation, so the endpoint
  # enters as its Cohen's d, 5.5 / 12.15 = 0.45)
  p7 <- data.frame(study_id = "p7", n_exp = 120, n_nexp = 120, mean_pre_sd_exp = 9.8, mean_sd_exp = 12.1,
                   mean_pre_sd_nexp = 9.9, mean_sd_nexp = 12.2, cohen_d = 0.45,
                   mean_change_exp = 6, mean_change_sd_exp = 0.63, mean_change_nexp = 0.5, mean_change_se_nexp = 0.05)
  expect_match(.l2_f(p7, "d", pre_post_to_smd = "morris_dz"),
               "nor the standard error of the change of the non-exposed group (an SD of the change of 0.548", fixed = TRUE)
})
