# Sixth fix round of the broad audit of 59f8bb0 (verification of 2026-11-26, findings c), corrector Q1: the checks
# after the computation and E14. One block per finding (or per group of one cause); every block fails on
# verif5/tree_fix5 (the tree before the round) and passes on the working tree, except the guard pins named as such
# (question 6: cH-03 to cH-08), which pass on both and fail on their mutation. Expected values are computed by hand in
# the comments.
skip_on_cran()

.q1_q <- function(e) suppressWarnings(suppressMessages(e))
# (these blocks pin how the gap is read, at the thresholds of 2.0.3: the defaults rose after it, test-flags-gap-thresholds.R)
.q1_gap <- list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58)
.q1_o <- function(df, measure, ...) .q1_q(convert_df(df, measure = measure, verbose = FALSE, ...))
.q1_s <- function(df, measure, ..., fo = .q1_gap) .q1_q(summary(.q1_o(df, measure, ...), flags = TRUE, flag_options = fo))
.q1_f <- function(df, measure, scope = "crude", ...) {
  s <- .q1_s(df, measure, ...)
  f <- s[[paste0("flags_", scope)]]
  if (is.null(f)) f <- s$flags
  f[is.na(f)] <- ""
  as.character(f)
}
.q1_msgs <- function(f) trimws(strsplit(f, "; ", fixed = TRUE)[[1]])
# messages of the checks between methods that name a route
.q1_names <- function(f, route) {
  m <- .q1_msgs(f)
  any(grepl("[DISCORDANT]", m, fixed = TRUE) & grepl(route, m, fixed = TRUE))
}
.q1_end <- function(n_exp, n_nexp, mean_exp, mean_nexp, sd_exp, sd_nexp, pre_exp, pre_nexp, pre_sd_exp, pre_sd_nexp,
                    md, lo, up, id) {
  data.frame(study_id = id, n_exp = n_exp, n_nexp = n_nexp, mean_exp = mean_exp, mean_nexp = mean_nexp,
             mean_sd_exp = sd_exp, mean_sd_nexp = sd_nexp, mean_pre_exp = pre_exp, mean_pre_nexp = pre_nexp,
             mean_pre_sd_exp = pre_sd_exp, mean_pre_sd_nexp = pre_sd_nexp, user_es_crude = md, user_ci_lo_crude = lo,
             user_ci_up_crude = up, user_es_original_measure_crude = "md")
}

test_that("cA-03: a value is represented by the route that gives it back only when that route gives back its precision", {
  # 70 / 129, endpoints 52.8 (9.4) / 50.2 (9.0): the md 2.6 of means_sd, printed by the review with an interval built
  # with the SDs, [-23.1, 28.3]. Its SE (28.3 + 23.1) / 3.92 = 13.1 against the Welch SE of means_sd
  # sqrt(9.4^2 / 70 + 9^2 / 129) = 1.375: 9.5 times, so means_sd does not represent it, and the value (g 0.029, the SD
  # its interval implies 88.3 for a pooled 9.14) is compared with means_sd (g 0.283)
  a <- .q1_end(70, 129, 52.8, 50.2, 9.4, 9, 48.9, 50.4, 9.8, 10.6, 2.6, -23.1, 28.3, "s006")
  expect_gt(((28.3 + 23.1) / (2 * qnorm(0.975))) / sqrt(9.4^2 / 70 + 9^2 / 129), 1.25)
  expect_match(.q1_f(a, "g"), "[DISCORDANT] Low CI overlap between two endpoint estimates: 39.43% (threshold: 85%) - user_input_crude and means_sd",
               fixed = TRUE)
  # 45 / 119, the SE of the exposed group entered as its SD (1.39): the md 7.8 [4.7, 10.9] of the review, SE 1.582,
  # against the Welch SE of means_sd sqrt(1.39^2 / 45 + 8.9^2 / 119) = 0.842: 1.88 times
  b <- .q1_end(45, 119, 57.8, 50, 1.39, 8.9, 48.9, 50.7, 9.1, 10.4, 7.8, 4.7, 10.9, "s004")
  expect_gt(((10.9 - 4.7) / (2 * qnorm(0.975))) / sqrt(1.39^2 / 45 + 8.9^2 / 119), 1.25)
  expect_match(.q1_f(b, "g"), "Low CI overlap between two endpoint estimates", fixed = TRUE)
  # the row of dA-03 (RevMan's interval of means_sd: SE (11.2 - 4) / 3.92 = 1.837 against sqrt(9.8^2 / 106 + 49 / 21)
  # = 1.800, a ratio of 1.02): still represented, still silent
  s019 <- .q1_end(106, 21, 58.9, 51.3, 9.8, 7, 48.1, 51, 9, 8, 7.6, 4.0, 11.2, "s019")
  r <- ((11.2 - 4) / (2 * qnorm(0.975))) / sqrt(9.8^2 / 106 + 49 / 21)
  expect_true(r > 0.8 && r < 1.25)
  for (m in c("g", "d", "r", "z")) {
    expect_false(.q1_names(.q1_f(s019, m), "user_input_crude"), info = m)
  }
})

test_that("cA-04: E14 does not pair a value its twin represents", {
  # 19 / 89: the md 17.7 [13.3, 22.1] of means_sd with RevMan's interval (SE 2.245 against the Welch SE
  # sqrt(8.6^2 / 19 + 10.3^2 / 89) = 2.236). The twin's pair: g 1.752 of means_sd against 1.032 of the pre/post means,
  # (1.752 - 1.032) / sqrt(1 / 19 + 1 / 89) = 2.85 times the chance, under 3.29: no message, as without the value
  d <- .q1_end(19, 89, 67.1, 49.4, 8.6, 10.3, 54.2, 49.7, 12.3, 10.7, 17.7, 13.3, 22.1, "s300")
  sp <- sqrt((18 * 8.6^2 + 88 * 10.3^2) / 106)
  J <- exp(lgamma(106 / 2) - log(sqrt(106 / 2)) - lgamma(105 / 2))
  expect_lt((J * 17.7 / sp - 1.032) / sqrt(1 / 19 + 1 / 89), 3.29)
  expect_false(grepl("Endpoint and change estimates differ", .q1_f(d, "g"), fixed = TRUE))
})

test_that("cA-08: the minimum and the maximum of a row are read without a value a route represents", {
  # 17 / 147: the md 9.1 [5.2, 13.0] of means_sd (SE 1.990 against the Welch SE 1.982), its g 1.166 (the SD 7.767 its
  # interval implies) the maximum of the row, means_sd (0.910) the minimum. Read without the value, the ends are
  # means_sd and the pre/post means: no message names the value, as on the row without it
  d <- .q1_end(17, 147, 59.1, 50, 7.4, 10.2, 50.7, 51.5, 9, 10.5, 9.1, 5.2, 13, "s052")
  f <- .q1_f(d, "g")
  expect_false(grepl("user_input_crude", f, fixed = TRUE))
  expect_false(grepl("Low CI overlap", f, fixed = TRUE))
  # the row s300 with a baseline of 62.5 in the exposed group: the value (g 1.978) the maximum, the pre/post means the
  # minimum. Its end passes to means_sd (g 1.752), the row is of two plans, and E14 reads means_sd against the pre/post
  # route on their md (re-pinned by eB3 of 2.0.3: the baseline 58.5 of the sixth round gives 2.9 times there): 17.7
  # against 4.9, a gap of 12.8 = 62.5 - 49.7, less the rounding of the two printed baseline means (0.1), over the SE of
  # the baseline difference sqrt(12.3^2 / 19 + 10.7^2 / 89) = 3.04: 4.2 times, as on the row without the value
  se_b <- sqrt(12.3^2 / 19 + 10.7^2 / 89)
  expect_equal(round((12.8 - 0.1) / se_b, 1), 4.2)
  e <- .q1_end(19, 89, 67.1, 49.4, 8.6, 10.3, 62.5, 49.7, 12.3, 10.7, 17.7, 13.3, 22.1, "s300")
  fe14 <- .q1_f(e, "g")
  expect_match(fe14, "[DISCORDANT] Endpoint and change estimates differ beyond chance: g = 0.3859 (means_sd_pre_post) and 1.752 (means_sd), md = 4.9 and 17.7, a difference of 12.8 (12.7 beyond the rounding of the printed values), 4.2 times",
               fixed = TRUE)
  expect_false(grepl("user_input_crude", fe14, fixed = TRUE))
  # a row of one plan (no pre/post means): endpoint means d 0.5, a Student t of another outcome d 1.3, the d 0.50
  # [0.22, 0.78] of the means typed 'd'. Read without the value, the dispersion of {0.5, 1.3} is 0.4, under 0.5
  # (with it, {0.5, 0.5, 1.3} gave 0.8); the two routes still disagree
  e <- data.frame(study_id = "t", n_exp = 100, n_nexp = 100, mean_exp = 55, mean_sd_exp = 10, mean_nexp = 50,
                  mean_sd_nexp = 10, student_t = 1.3 / sqrt(2 / 100), user_es_crude = 0.5, user_ci_lo_crude = 0.22,
                  user_ci_up_crude = 0.78, user_es_original_measure_crude = "d")
  fe <- .q1_f(e, "d")
  expect_false(grepl("High dispersion", fe, fixed = TRUE))
  expect_match(fe, "[DISCORDANT] Zero CI overlap between min and max estimates - min: means_sd, max: student_t", fixed = TRUE)
})

test_that("cA-09: the r note is not put on the minimum and the maximum when neither reads the correlation", {
  # 100 / 100, endpoint means d 0.5, a Student t d 0.8, pre/post means (change 6 against 0, baseline SD 10: 0.6) at the
  # default r: the two ends are endpoint routes, [0.22, 0.78] and [0.51, 1.09] overlap 31%, and neither reads r
  d <- data.frame(study_id = "t9", n_exp = 100, n_nexp = 100, mean_exp = 55, mean_sd_exp = 10, mean_nexp = 50,
                  mean_sd_nexp = 10, student_t = 0.8 / sqrt(2 / 100), mean_pre_exp = 49, mean_pre_sd_exp = 10,
                  mean_pre_nexp = 50, mean_pre_sd_nexp = 10)
  f <- .q1_f(d, "d")
  # (re-pinned by eA2 of 2.0.3: the row holds routes of two plans, read in two plans, so the message names the plan)
  expect_match(f, "[DISCORDANT] Low CI overlap between two endpoint estimates: 31.27% (threshold: 85%) - means_sd and student_t",
               fixed = TRUE)
  expect_false(grepl("r-sensitive", f, fixed = TRUE))
  # an end that reads r keeps the note: two change routes at the default r, mean changes 6 and 0 (SD 10: d_rm
  # 0.6 sqrt(0.4) = 0.379) and the paired t of another outcome (12 and 0: 1.2 sqrt(0.4) = 0.759)
  e <- data.frame(study_id = "c9", n_exp = 100, n_nexp = 100, mean_change_exp = 6, mean_change_sd_exp = 10,
                  mean_change_nexp = 0, mean_change_sd_nexp = 10, paired_t_exp = 12, paired_t_nexp = 0)
  fe <- .q1_f(e, "d")
  m <- grep("CI overlap", .q1_msgs(fe), value = TRUE)
  expect_true(length(m) >= 1L)
  expect_true(all(grepl("r-sensitive", m, fixed = TRUE)))
})

test_that("cA-02: on a row split by data type with one plan, the plan decides the vote", {
  # 294 / 55: a 2x2 of the endpoint, endpoint means (g 0.6203 [0.3277, 0.9130], pooled SD, exact J, t on N - 2) and a
  # g of another outcome 1.42 [1.11, 1.73] typed 'g': disjoint from the one plan of the row
  d <- data.frame(study_id = "s001", n_exp = 294, n_nexp = 55, n_cases_exp = 138, n_controls_exp = 156, n_cases_nexp = 15,
                  n_controls_nexp = 40, mean_exp = 54.64, mean_nexp = 48.44, mean_sd_exp = 9.99, mean_sd_nexp = 9.88,
                  user_es_crude = 1.42, user_ci_lo_crude = 1.11, user_ci_up_crude = 1.73, user_es_original_measure_crude = "g")
  sp <- sqrt((293 * 9.99^2 + 54 * 9.88^2) / 347)
  J <- exp(lgamma(347 / 2) - log(sqrt(347 / 2)) - lgamma(346 / 2))
  g <- J * (54.64 - 48.44) / sp
  expect_lt(g + qt(0.975, 347) * sqrt(1 / 294 + 1 / 55 + g^2 / (2 * 349)), 1.11)
  for (m in c("g", "or")) {
    expect_match(.q1_f(d, m), "[DISCORDANT] Zero CI overlap between the entered value and an endpoint estimate", fixed = TRUE)
    expect_match(.q1_f(d, m), "user_input_crude", fixed = TRUE)
  }
})

test_that("cD-01: the correlations printed beside a value set by two of them give the value back", {
  # 200 per group, SDs 10 / 10.01 in each group, changes 20.75 (SD 8.03) and 20.71 (SD 6.46): own r
  # (100 + 10.01^2 - 8.03^2) / (2 x 10 x 10.01) = 0.677918 and (100 + 10.01^2 - 6.46^2) / 200.2 = 0.791551. The scaled
  # value 20.75 / 8.03 sqrt(2 (1 - r_e)) - 20.71 / 6.46 sqrt(2 (1 - r_n)) = 0.003999 must come back from the printed r
  # to half a unit of its fourth digit (0.6779 and 0.7916 gave 0.004301). Re-pinned by eB3 of 2.0.3: beside endpoint
  # means E14 reads the md of the pair and no correlation, so the endpoint enters as its Cohen's d, 8.04 / 10.01 = 0.8032
  d <- data.frame(n_exp = 200, n_nexp = 200, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 10.00, mean_sd_exp = 10.01,
                  mean_pre_sd_nexp = 10.00, mean_sd_nexp = 10.01, cohen_d = 0.8032,
                  mean_change_exp = 20.75, mean_change_sd_exp = 8.03, mean_change_nexp = 20.71, mean_change_sd_nexp = 6.46)
  re <- (100 + 10.01^2 - 8.03^2) / (2 * 10 * 10.01); rn <- (100 + 10.01^2 - 6.46^2) / (2 * 10 * 10.01)
  v <- 20.75 / 8.03 * sqrt(2 * (1 - re)) - 20.71 / 6.46 * sqrt(2 * (1 - rn))
  f <- .q1_f(d, "d")
  m <- regmatches(f, regexpr("pre-post correlation of the row \\(([0-9.]+) and ([0-9.]+) in the two groups\\): ([-0-9.]+)", f))
  expect_length(m, 1L)
  xs <- as.numeric(regmatches(m, gregexpr("[0-9]+\\.[0-9]+", m))[[1]])
  expect_equal(xs[3], signif(v, 4))
  v2 <- 20.75 / 8.03 * sqrt(2 * (1 - xs[1])) - 20.71 / 6.46 * sqrt(2 * (1 - xs[2]))
  expect_lte(abs(v2 - v), 0.5 * 10^(floor(log10(abs(v))) - 3))
  # the control group above E12's band, left as it stands (d_z 1.04 / 0.5 = 2.08): the value
  # 20.75 / 8.03 sqrt(2 (1 - r_e)) - 2.08 = -0.006038 must come back from the printed r_e
  e <- transform(d, mean_change_nexp = 1.04, mean_change_sd_nexp = 0.5, mean_pre_sd_nexp = 10.01, mean_sd_nexp = 10.02)
  ve <- 20.75 / 8.03 * sqrt(2 * (1 - re)) - 1.04 / 0.5
  fe <- .q1_f(e, "d")
  me <- regmatches(fe, regexpr("correlation of the exposed group \\(([0-9.]+)\\), the non-exposed group as it stands: ([-0-9.]+)", fe))
  expect_length(me, 1L)
  x1 <- as.numeric(sub(".*\\(([0-9.]+)\\).*", "\\1", me))
  expect_lte(abs(20.75 / 8.03 * sqrt(2 * (1 - x1)) - 1.04 / 0.5 - ve), 0.5 * 10^(floor(log10(abs(ve))) - 3))
  # the rule of one correlation is unchanged (dD-01): an entered 0.80 is printed 0.80
  expect_identical(.r_scale_txt(c(0.8, 0.994), 0.3), c("0.80", "0.994"))
  # an absolute tolerance on the correlation: 0.678 is 8e-5 from 0.677918, 0.68 is 0.0021 from it
  expect_identical(.r_scale_txt(0.677918139, 0.004, tol_abs = 1e-4), "0.678")
})

test_that("cD-03: a within-group d of the raw-score type is read on the SD of the scores, not as it stands", {
  # the paired d -1.5 and -0.02 of the raw-score type are on the SD of the scores already: under d_rm the route gives
  # -1.5 - (-0.02) = -1.48 whatever r, which E14 compares with the endpoint d (60 - 50) / sqrt((10.2^2 + 10.1^2) / 2)
  # = 0.9852, entered as a Cohen's d (re-pinned by eB3 of 2.0.3: beside the endpoint means E14 read the md of the mean
  # changes, 0.5 against 10, and not the within-group d; the exposed mean change -0.3 has the sign of its paired d since
  # lot 3 of 2.0.3, which gives no estimate from a paired d whose sign contradicts the change of its group)
  d <- data.frame(n_exp = 100, n_nexp = 100, pre_post_to_smd = "morris_dz", cohen_d = 0.9852, mean_sd_exp = 10.2,
                  mean_sd_nexp = 10.1, paired_d_exp = -1.5, paired_d_nexp = -0.02,
                  paired_d_type = "raw_score", mean_pre_sd_exp = 10.11, mean_change_exp = -0.3, mean_change_sd_exp = 0.5,
                  mean_pre_sd_nexp = 10.05, mean_change_nexp = -0.2, mean_change_sd_nexp = 6.3)
  expect_equal(round(10 / sqrt((10.2^2 + 10.1^2) / 2), 4), 0.9852)
  f <- .q1_f(d, "d")
  expect_match(f, "the change estimate read on the SD of the scores, on which the study reports its within-group d (raw-score type): -1.48 and 0.9852",
               fixed = TRUE)
  expect_false(grepl("as it stands", f, fixed = TRUE))
})

test_that("cD-04: a group whose change statistic no correlation gives is named with its SD of the change", {
  # SDs 9.8 / 12.1 in the exposed group, its SD of the change 0.63 (6.9 / sqrt(120), the SE): no r from -1 to 1 gives
  # it, (9.8^2 + 12.1^2 - 0.63^2) / (2 x 9.8 x 12.1) = 1.0206. Re-pinned by eB3 of 2.0.3: beside the endpoint means 56
  # and 50.5 E14 reads the md of the pair, 5.5 against 5.5, and the row with its means is silent (a cost the maintainer
  # is asked about); the endpoint enters as its Cohen's d, 5.5 / 11.19 = 0.49
  dm <- data.frame(n_exp = 120, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 9.8, mean_sd_exp = 12.1,
                   mean_pre_sd_nexp = 9.9, mean_sd_nexp = 10.2, mean_exp = 56, mean_nexp = 50.5, mean_change_exp = 6,
                   mean_change_sd_exp = 0.63, mean_change_nexp = 0.5, mean_change_sd_nexp = 6.1)
  expect_false(grepl("differ beyond chance", .q1_f(dm, "d"), fixed = TRUE))
  d <- transform(dm[, setdiff(names(dm), c("mean_exp", "mean_nexp"))], cohen_d = 0.49)
  expect_gt((9.8^2 + 12.1^2 - 0.63^2) / (2 * 9.8 * 12.1), 1)
  f <- .q1_f(d, "d")
  expect_match(f, "[UNUSUAL] Endpoint and change estimates differ beyond chance", fixed = TRUE)
  expect_match(f, " - no pre-post correlation gives the SD of the change of the exposed group (0.63, below |9.8 - 12.1| = 2.3), so that group is compared as it stands. The SE of the change entered as its SD gives such a value: check the SD of the change",
               fixed = TRUE)
  expect_false(grepl("check the baseline means", f, fixed = TRUE))
})

test_that("cD-05: no r note on a pair whose pre/post route is brought to the SD of the scores", {
  # the d_rm of the pre/post route hardly moves with r: 0.4320 at r 0.8 / 0.79, 0.4325 at 0.5, 0.4296 at 0.95
  drm <- function(r, rn) 2.44 * sqrt(2 * (1 - r)) / sqrt(7.08^2 + 7.4^2 - 2 * r * 7.08 * 7.4) -
    (-0.73) * sqrt(2 * (1 - rn)) / sqrt(7.65^2 + 7.6^2 - 2 * rn * 7.65 * 7.6)
  expect_lt(abs(drm(0.95, 0.95) - drm(0.8, 0.79)), 0.005)
  d <- data.frame(n_exp = 30, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_exp = 55.46, mean_pre_sd_exp = 7.08,
                  mean_exp = 57.9, mean_sd_exp = 7.4, mean_pre_nexp = 49.21, mean_pre_sd_nexp = 7.65, mean_nexp = 48.48,
                  mean_sd_nexp = 7.6, mean_change_exp = 2.44, mean_change_sd_exp = 5.42, mean_change_nexp = -0.73,
                  mean_change_sd_nexp = 4.93, r_pre_post_nexp = 0.79)
  f <- .q1_f(d, "d")
  m <- grep("Endpoint and change estimates differ", .q1_msgs(f), value = TRUE)
  expect_length(m, 1L)
  # (re-pinned by eB3 of 2.0.3: E14 reads the md of the pair, 3.17 against 9.42, a gap of 6.25 = the baseline difference
  # 55.46 - 49.21, which reads no correlation)
  expect_match(m, "d = 0.6794 (means_sd_pre_post) and 1.246 (means_sd), md = 3.17 and 9.42, a difference of 6.25 (6.24 beyond the rounding of the printed values), 4.2 times",
               fixed = TRUE)
  expect_false(grepl("r-sensitive", m, fixed = TRUE))
})

test_that("cF-01: the two standardizations are read on a row entered with SEs alone or CIs alone", {
  # 30 per group, changes 10 and 1, change SDs 2 and 8 (as SDs, an SD and an SE, two SEs, two CIs on t(29)): cooper
  # at r 0.8, each arm by its own SD 10 / 2 sqrt(0.4) - 1 / 8 sqrt(0.4) = 3.0832, one SD pooled 9 / sqrt(34) sqrt(0.4)
  # = 0.9762
  q <- qt(0.975, 29)
  d <- data.frame(study_id = c("SD", "SD+SE", "SE", "CI"), n_exp = 30, n_nexp = 30, mean_change_exp = 10,
                  mean_change_nexp = 1, mean_change_sd_exp = c(2, 2, NA, NA), mean_change_sd_nexp = c(8, NA, NA, NA),
                  mean_change_se_exp = c(NA, NA, 2 / sqrt(30), NA), mean_change_se_nexp = c(NA, 8 / sqrt(30), 8 / sqrt(30), NA),
                  mean_change_ci_lo_exp = c(NA, NA, NA, 10 - q * 2 / sqrt(30)), mean_change_ci_up_exp = c(NA, NA, NA, 10 + q * 2 / sqrt(30)),
                  mean_change_ci_lo_nexp = c(NA, NA, NA, 1 - q * 8 / sqrt(30)), mean_change_ci_up_nexp = c(NA, NA, NA, 1 + q * 8 / sqrt(30)))
  expect_equal(signif(10 / 2 * sqrt(0.4) - 1 / 8 * sqrt(0.4), 3), 3.08)
  expect_equal(signif(9 / sqrt(34) * sqrt(0.4), 3), 0.976)
  f <- .q1_f(d, "d")
  rt <- c("mean_change_sd", "mean_change_se", "mean_change_se", "mean_change_ci")
  for (k in 1:4) {
    expect_match(f[k], sprintf("[INFO] Standardizations disagree: d = 3.08 with each arm standardized by its own SD (pool_sd = FALSE, from %s), 0.976 with one SD pooled across arms",
                               rt[k]), fixed = TRUE, info = d$study_id[k])
  }
  # the pre/post family with SEs alone: arms 30 / 30, changes 6 and 0, SDs 6 / 6 and 2 / 2 as SEs: each arm by its
  # baseline SD 6 / 6 - 0 / 2 = 1.00, one SD pooled sqrt((29 x 36 + 29 x 4) / 58) = 4.472: 6 / 4.472 = 1.34
  e <- data.frame(study_id = "q", n_exp = 30, n_nexp = 30, mean_pre_exp = 20, mean_pre_se_exp = 6 / sqrt(30), mean_exp = 26,
                  mean_se_exp = 6 / sqrt(30), mean_pre_nexp = 20, mean_pre_se_nexp = 2 / sqrt(30), mean_nexp = 20,
                  mean_se_nexp = 2 / sqrt(30))
  expect_match(.q1_f(e, "d"), "d = 1.00 with each arm standardized by its own SD (pool_sd = FALSE, from means_se_pre_post), 1.34 with one SD pooled",
               fixed = TRUE)
})

test_that("cF-01, I-I1: a row of mixed dispersions completed from n_sample is read with the sizes its route read", {
  # the card of cF-02 on mean changes: the SD of the change 2 in 30, the SE 8 / sqrt(30) in the group n_sample - 30 =
  # 30 the SE route completes. Read with those sizes the two standardizations are those of the row with two SDs (3.08
  # and 0.976), and under md the mean difference 9 is 9 / (8 / sqrt(0.4)) ... of the SD of the scores
  d <- data.frame(study_id = "s", n_exp = 30, n_sample = 60, mean_change_exp = 10, mean_change_nexp = 1,
                  mean_change_sd_exp = 2, mean_change_se_nexp = 8 / sqrt(30))
  expect_match(.q1_f(d, "d"), "d = 3.08 with each arm standardized by its own SD (pool_sd = FALSE, from mean_change_se), 0.976 with one SD pooled",
               fixed = TRUE)
  # under md (the card of dF-02 completed from n_sample): changes 30 and 0, the SD 8 and the SE 8 / sqrt(30); the SD of
  # the scores at r 0.8 is 8 / sqrt(0.4) = 12.649, 30 / 12.649 = 2.37 SDs, under 3 (the SD its SE implies, 8, gave 3.75)
  e <- data.frame(study_id = "s", n_exp = 30, n_sample = 60, mean_change_exp = 30, mean_change_nexp = 0,
                  mean_change_sd_exp = 8, mean_change_se_nexp = 8 / sqrt(30))
  s <- .q1_s(e, "md")
  expect_identical(as.character(s$info_used_crude), "mean_change_se")
  expect_false(grepl("Large mean difference", s$flags_crude, fixed = TRUE))
})

test_that("cA-01: E2 does not oppose two median routes under the log odds ratio either", {
  # the row of dH-04: the quartile and range means of 500 / 500 give two intervals that do not overlap; under or the
  # log odds ratio of the two routes is pi / sqrt(3) times their d, divided by two rebuilt SDs
  d <- data.frame(study_id = "m2", n_exp = 500, n_nexp = 500, q1_exp = 10, med_exp = 12, q3_exp = 20, min_exp = 5,
                  max_exp = 40, q1_nexp = 10, med_nexp = 15, q3_nexp = 17, min_nexp = 5, max_nexp = 40)
  expect_false(grepl("Zero CI overlap", .q1_f(d, "or"), fixed = TRUE))
  expect_match(.q1_f(d, "md"), "Zero CI overlap between min and max estimates - min: med_min_max, max: med_quarts", fixed = TRUE)
})

test_that("cA-05: under or two continuous estimates are read at the minimum difference of their d", {
  # row 22 of the grid of verif4 A/20 (seed 2001): the change g of the review 0.68 [0.54, 0.82] against the pre/post
  # route, 0.034 apart on the g, 0.061 on the log odds ratio: under 0.1 x pi / sqrt(3) = 0.181, as under g
  d <- data.frame(n_exp = 274L, n_nexp = 254L, n_cases_exp = 145L, n_controls_exp = 129L, n_cases_nexp = 82L,
                  n_controls_nexp = 172L, mean_exp = 55.78, mean_nexp = 49.76, mean_sd_exp = 10.2, mean_sd_nexp = 10.02,
                  mean_pre_exp = 49.32, mean_pre_nexp = 50.22, mean_pre_sd_exp = 10.77, mean_pre_sd_nexp = 9.65,
                  r_pre_post_exp = 0.73, r_pre_post_nexp = 0.65, user_es_crude = 0.68, user_ci_lo_crude = 0.54,
                  user_ci_up_crude = 0.82, user_es_original_measure_crude = "g", study_id = "s022")
  for (m in c("or", "g")) {
    expect_false(grepl("entered value", .q1_f(d, m), fixed = TRUE), info = m)
  }
  # a binary pair keeps 0.05 on the log odds ratio (guard): 600 / 2000 against 500 / 2000 (log OR 0.2513, SE 0.0710)
  # and an OR of another analysis exp(0.3513) typed 'or' with the same SE: 0.1 apart, overlap 47%
  se <- sqrt(1 / 600 + 1 / 1400 + 1 / 500 + 1 / 1500)
  b <- data.frame(study_id = "b", n_exp = 2000, n_nexp = 2000, n_cases_exp = 600, n_controls_exp = 1400, n_cases_nexp = 500,
                  n_controls_nexp = 1500, user_es_crude = round(exp(0.3513), 4),
                  user_ci_lo_crude = round(exp(0.3513 - 1.96 * se), 4), user_ci_up_crude = round(exp(0.3513 + 1.96 * se), 4),
                  user_es_original_measure_crude = "or")
  expect_match(.q1_f(b, "or"), "Low CI overlap", fixed = TRUE)
  # the same with the OR of the other analysis entered in the OR columns: two binary routes, still at 0.05
  b2 <- data.frame(study_id = "b2", n_exp = 2000, n_nexp = 2000, n_cases_exp = 600, n_controls_exp = 1400, n_cases_nexp = 500,
                   n_controls_nexp = 1500, or = round(exp(0.3513), 4), or_ci_lo = round(exp(0.3513 - 1.96 * se), 4),
                   or_ci_up = round(exp(0.3513 + 1.96 * se), 4))
  expect_match(.q1_f(b2, "or"), "Low CI overlap", fixed = TRUE)
})

test_that("cA-06: under md E10 opposes two median routes of one row only beyond a ratio of 3", {
  # 1000 per group, quartiles 12 / 16 / 22 and 10 / 14 / 20, minima 5 and 4: the md SE of the range route is 2.6 times
  # that of the quartiles at maxima 130 / 128, 3.02 times at 150 / 148
  mk <- function(mx) data.frame(study_id = "m6", n_exp = 1000, n_nexp = 1000, min_exp = 5, q1_exp = 12, med_exp = 16,
                                q3_exp = 22, max_exp = mx, min_nexp = 4, q1_nexp = 10, med_nexp = 14, q3_nexp = 20,
                                max_nexp = mx - 2)
  ratio <- function(mx) {
    a <- .q1_q(es_from_med_quarts(q1_exp = 12, med_exp = 16, q3_exp = 22, q1_nexp = 10, med_nexp = 14, q3_nexp = 20,
                                  n_exp = 1000, n_nexp = 1000))$md_se
    b <- .q1_q(es_from_med_min_max(min_exp = 5, med_exp = 16, max_exp = mx, min_nexp = 4, med_nexp = 14,
                                   max_nexp = mx - 2, n_exp = 1000, n_nexp = 1000))$md_se
    b / a
  }
  expect_true(ratio(130) > 2 && ratio(130) < 3)
  expect_gt(ratio(150), 3)
  expect_false(grepl("Precision disagreement", .q1_f(mk(130), "md"), fixed = TRUE))
  expect_match(.q1_f(mk(150), "md"), "[DISCORDANT] Precision disagreement between estimates: SE = 1.001 (med_min_max) vs 0.332 (med_quarts), ratio 3.0 (threshold: 3)",
               fixed = TRUE)
})

test_that("cD-02: under morris_dz a change that is not the difference of its pre/post means is named", {
  # 120 / 120, the exposed group 50 -> 58 with a change entered as 16 (another outcome): 16 against 8, beyond 5% and the
  # rounding. Re-pinned by eB3 of 2.0.3: E14 reads the md of the pair, 14.2 against 5.9, a gap the baseline means
  # (50 and 50.3) do not give, so the pair is named too (it stayed uncompared under the rescaling, which read no
  # correlation for that group)
  d <- data.frame(n_exp = 120, n_nexp = 120, pre_post_to_smd = "morris_dz", mean_pre_exp = 50, mean_pre_sd_exp = 10.2,
                  mean_exp = 58, mean_sd_exp = 10.6, mean_pre_nexp = 50.3, mean_pre_sd_nexp = 10.1, mean_nexp = 52.1,
                  mean_sd_nexp = 10.4, mean_change_exp = 16, mean_change_sd_exp = 6.4, mean_change_nexp = 1.8,
                  mean_change_sd_nexp = 6.5)
  for (m in c("d", "g")) {
    f <- .q1_f(d, m)
    expect_match(f, "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8 (exposed group)", fixed = TRUE, info = m)
    expect_match(f, "md = 5.9 and 14.2, a difference of 8.3 (7.2 beyond the rounding of the printed values), 5.5 times",
                 fixed = TRUE, info = m)
  }
  # the control group's change from another time point (3.6 for 52.1 - 50.3 = 1.8): a gap of 1.8 under twice the SE of
  # its baseline mean, 2 x 10.1 / sqrt(120) = 1.844, is [UNUSUAL] since bD-05 (re-pinned in the seventh round)
  expect_lt(1.8, 2 * 10.1 / sqrt(120))
  expect_match(.q1_f(transform(d, mean_change_exp = 8, mean_change_nexp = 3.6), "d"),
               "[INFO] Mean change differs from the pre/post means: 3.6 against 1.8 (non-exposed group)", fixed = TRUE)
  # the correct row (8 = 58 - 50, 1.8 = 52.1 - 50.3): nothing
  expect_false(grepl("Mean change differs", .q1_f(transform(d, mean_change_exp = 8), "d"), fixed = TRUE))
  # within 5%: 8.3 against 8
  expect_false(grepl("Mean change differs", .q1_f(transform(d, mean_change_exp = 8.3), "d"), fixed = TRUE))
  # the within-group text under mdw is the same rule
  expect_identical(.change_off_means_msg(16, 8), "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8")
  expect_true(.change_off_means(16, 8, 0.05, 1))
  expect_false(.change_off_means(8.3, 8, 0.05, 1))
})

test_that("cH-02: E5 does not oppose two median routes of one row", {
  # five-number summaries of 20 / 20: med_quarts -0.302 and med_min_max 0.116 under g, the same medians read by two
  # estimators of the mean
  d <- data.frame(study_id = "c01_022", n_exp = 20, n_nexp = 20, min_exp = 5.6, q1_exp = 11.4, med_exp = 16.4,
                  q3_exp = 24.6, max_exp = 53, min_nexp = 9.4, q1_nexp = 15.5, med_nexp = 17.3, q3_nexp = 28.8,
                  max_nexp = 36.7)
  for (m in c("g", "d", "md")) {
    expect_false(grepl("Direction disagreement", .q1_f(d, m), fixed = TRUE), info = m)
  }
})

test_that("cH-03 (guard): dD-04 on the exposed group out of E12's band", {
  # the block of dD-04 with the groups exchanged: the control change 20.08 (SD 5.9) brought back with its own r
  # (10.35^2 + 10.97^2 - 5.9^2) / (2 x 10.35 x 10.97) = 0.8484: 20.08 / 5.9 sqrt(2 (1 - 0.8484)) = 1.874; the exposed
  # group as it stands, -0.03 / 0.75 = -0.04: -1.914; endpoint (49.62 - 59.74) / sqrt((10.89^2 + 10.97^2) / 2) = -0.9259,
  # entered as its Cohen's d -0.93 (re-pinned by eB3 of 2.0.3: beside endpoint means E14 reads the md of the pair and no
  # correlation); |-1.914 + 0.93| / sqrt(2 / 300) = 12.1 times
  d <- data.frame(n_exp = 300, n_nexp = 300, pre_post_to_smd = "morris_dz", mean_pre_sd_exp = 10.92, mean_pre_sd_nexp = 10.35,
                  cohen_d = -0.93, mean_sd_exp = 10.89, mean_sd_nexp = 10.97,
                  mean_change_exp = -0.03, mean_change_sd_exp = 0.75, mean_change_nexp = 20.08, mean_change_sd_nexp = 5.9)
  expect_equal(round((10.35^2 + 10.97^2 - 5.9^2) / (2 * 10.35 * 10.97), 4), 0.8484)
  f <- .q1_f(d, "d")
  expect_match(f, "with the pre-post correlation of the non-exposed group (0.8484), the exposed group as it stands: -1.914 and -0.93, a difference of 0.984, 12.1 times",
               fixed = TRUE)
  expect_match(f, "own data, 0.99764 (exposed group), is above", fixed = TRUE)
})

test_that("cH-04 (guard): the vote reads a value of no known plan on a row split by data type", {
  # a 2x2 of the endpoint, endpoint means (g 0.057 [-0.12, 0.23]), pre/post means (change g 0.107 [-0.07, 0.29]) and
  # a g of another outcome 0.40 [0.38, 0.42], disjoint from both
  d <- data.frame(study_id = "s4", n_exp = 280, n_nexp = 227, n_cases_exp = 150, n_cases_nexp = 63,
                  mean_exp = 51.57, mean_sd_exp = 10.19, mean_nexp = 50.98, mean_sd_nexp = 10.42,
                  mean_pre_exp = 49.76, mean_pre_sd_exp = 10.42, mean_pre_nexp = 50.26, mean_pre_sd_nexp = 9.90,
                  r_pre_post_exp = 0.49, r_pre_post_nexp = 0.48, user_es_crude = 0.40, user_ci_lo_crude = 0.38,
                  user_ci_up_crude = 0.42, user_es_original_measure_crude = "g")
  for (m in c("or", "g")) {
    expect_match(.q1_f(d, m), "[DISCORDANT] Zero CI overlap between the entered value and a change estimate - means_sd_pre_post and user_input_crude",
                 fixed = TRUE, info = m)
  }
})

test_that("cH-05 (guard): a represented value is out of the dispersion of its plan", {
  # endpoint means d 0.5, a Student t of another outcome d 1.3, the d of the means 0.50 [0.22, 0.78] typed 'd', pre/post
  # means (change d 0.2, the minimum): the dispersion of the endpoint plan on {0.5, 1.3} is 0.4, under 0.5
  e <- .q1_q(es_from_means_sd(mean_exp = 55, mean_sd_exp = 10, mean_nexp = 50, mean_sd_nexp = 10, n_exp = 100, n_nexp = 100))
  d <- data.frame(study_id = "t2", n_exp = 100, n_nexp = 100, mean_exp = 55, mean_sd_exp = 10, mean_nexp = 50,
                  mean_sd_nexp = 10, student_t = 1.3 / sqrt(2 / 100), mean_pre_exp = 53, mean_pre_sd_exp = 10,
                  mean_pre_nexp = 50, mean_pre_sd_nexp = 10, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5,
                  user_es_crude = round(e$d, 2), user_ci_lo_crude = round(e$d_ci_lo, 2), user_ci_up_crude = round(e$d_ci_up, 2),
                  user_es_original_measure_crude = "d")
  f <- .q1_f(d, "d")
  expect_false(grepl("High dispersion", f, fixed = TRUE))
  expect_match(f, "Zero CI overlap between two endpoint estimates - means_sd and student_t", fixed = TRUE)
  # on a row split by data type under or: a 2x2 of the endpoint (OR about 8), endpoint means (g 0.057), a Student t of
  # another outcome (g 1.0) and the g of the means typed 'g'
  e1 <- .q1_q(es_from_means_sd(mean_exp = 51.57, mean_sd_exp = 10.19, mean_nexp = 50.98, mean_sd_nexp = 10.42, n_exp = 280, n_nexp = 227))
  s <- data.frame(study_id = "t3", n_exp = 280, n_nexp = 227, n_cases_exp = 220, n_cases_nexp = 70,
                  mean_exp = 51.57, mean_sd_exp = 10.19, mean_nexp = 50.98, mean_sd_nexp = 10.42,
                  student_t = 1.0 / sqrt(1 / 280 + 1 / 227), user_es_crude = round(e1$g, 2),
                  user_ci_lo_crude = round(e1$g_ci_lo, 2), user_ci_up_crude = round(e1$g_ci_up, 2),
                  user_es_original_measure_crude = "g")
  expect_false(grepl("High dispersion", .q1_f(s, "or"), fixed = TRUE))
})

test_that("cH-06 (guard): a value the Spearman route gives back takes the exemption of two summaries", {
  # Pearson r 0.30 and Spearman rho 0.45 of 200 (r 2 sin(pi / 6 x 0.45) = 0.4669), the review printing the converted
  # r 0.47 [0.34, 0.58]: not opposed to the Pearson r
  sp <- .q1_q(es_from_spearman_rho(spearman_r = 0.45, n_sample = 200))
  expect_equal(round(sp$r, 4), round(2 * sin(pi / 6 * 0.45), 4))
  d <- data.frame(study_id = "sp", n_sample = 200, pearson_r = 0.30, spearman_r = 0.45, user_es_crude = round(sp$r, 2),
                  user_ci_lo_crude = round(sp$r_ci_lo, 2), user_ci_up_crude = round(sp$r_ci_up, 2),
                  user_es_original_measure_crude = "r")
  expect_false(grepl("Low CI overlap", .q1_f(d, "r"), fixed = TRUE))
  # the same point printed with the interval of another method, [0.30, 0.64] (SE 0.087 against 0.060, 1.4 times):
  # the Spearman route gives the point back and not the precision, so the value stays at the end of the row, and the
  # exemption still reads it as the Spearman route (its point): not opposed to the Pearson r [0.17, 0.42] either
  e <- transform(d, user_ci_lo_crude = 0.30, user_ci_up_crude = 0.64)
  expect_gt((0.64 - 0.30) / (round(sp$r_ci_up, 2) - round(sp$r_ci_lo, 2)), 1.25)
  expect_false(grepl("Low CI overlap", .q1_f(e, "r"), fixed = TRUE))
})

test_that("cH-08 (guard): the record of mixed dispersions and its readers on the pre/post and CI families", {
  # (a) pre/post means, the SE of the exposed baseline, r 0.5 entered, morris_dz: d_z 5 / sqrt(25 + 25 - 25) = 1 against
  # the endpoint d 10 / 5 = 2. Re-pinned by eB3 of 2.0.3: E14 reads the md of the pair, 5 against 10, a gap of 5 = the
  # baseline difference, less the rounding of the printed baseline means (1), over the SE of that difference with the
  # exposed baseline SD read from its SE through the record, sqrt(25 / 40 + 25 / 40) = 1.12: 3.6 times
  a <- data.frame(study_id = "pp", n_exp = 40, n_nexp = 40, pre_post_to_smd = "morris_dz", mean_pre_exp = 55,
                  mean_pre_se_exp = 5 / sqrt(40), mean_exp = 60, mean_sd_exp = 5, mean_pre_nexp = 50, mean_pre_sd_nexp = 5,
                  mean_nexp = 50, mean_sd_nexp = 5, r_pre_post_exp = 0.5, r_pre_post_nexp = 0.5)
  expect_match(.q1_f(a, "d"), "d = 1 (means_se_pre_post) and 2 (means_sd), md = 5 and 10, a difference of 5 (4 beyond the rounding of the printed values), 3.6 times what a baseline difference between the groups gives by chance (1.12)",
               fixed = TRUE)
  # (b) each arm by its baseline SD 6 / 6 - 0 / 2 = 1.00, one SD pooled sqrt((29 x 36 + 29 x 4) / 58) = 4.472, 6 / 4.472
  # = 1.34
  b <- data.frame(study_id = "q", n_exp = 30, n_nexp = 30, mean_pre_exp = 20, mean_pre_se_exp = 6 / sqrt(30), mean_exp = 26,
                  mean_sd_exp = 6, mean_pre_nexp = 20, mean_pre_sd_nexp = 2, mean_nexp = 20, mean_sd_nexp = 2)
  expect_match(.q1_f(b, "d"), "from means_se_pre_post), 1.34 with one SD pooled", fixed = TRUE)
  # (c) endpoint means 40 / 10, SD 14 in 20, the CI of the mean of 80 controls (SD 6): pooled SD
  # sqrt((19 x 196 + 79 x 36) / 98) = 8.187, 30 / 8.187 = 3.66 SDs
  hw <- qt(0.975, 79) * 6 / sqrt(80)
  cc <- data.frame(study_id = "s", n_exp = 20, n_nexp = 80, mean_exp = 40, mean_nexp = 10, mean_sd_exp = 14,
                   mean_ci_lo_nexp = 10 - hw, mean_ci_up_nexp = 10 + hw)
  expect_match(.q1_f(cc, "md"), "is 3.66 standard deviations", fixed = TRUE)
  # the record: an endpoint row, a two-group pre/post row and a single-group pre/post row given by a CI
  ci <- function(m, s, n) c(m - qt(0.975, n - 1) * s / sqrt(n), m + qt(0.975, n - 1) * s / sqrt(n))
  pp <- data.frame(study_id = "p", n_exp = 30, n_nexp = 30, mean_pre_exp = 20, mean_pre_sd_exp = 6, mean_exp = 26,
                   mean_ci_lo_exp = ci(26, 6, 30)[1], mean_ci_up_exp = ci(26, 6, 30)[2], mean_pre_nexp = 20,
                   mean_pre_sd_nexp = 2, mean_nexp = 20, mean_sd_nexp = 2)
  expect_true(isTRUE(attr(.q1_o(cc, "md"), "mixed_dispersion")$rows$means_ci))
  expect_true(isTRUE(attr(.q1_o(pp, "d"), "mixed_dispersion")$rows$means_ci_pre_post))
  sg <- data.frame(study_id = "g", n_exp = 30, mean_pre_exp = 20, mean_pre_sd_exp = 6, mean_exp = 26,
                   mean_ci_lo_exp = ci(26, 6, 30)[1], mean_ci_up_exp = ci(26, 6, 30)[2])
  expect_true(isTRUE(attr(.q1_o(sg, "dw"), "mixed_dispersion")$rows$means_ci_pre_post_single_group))
})
