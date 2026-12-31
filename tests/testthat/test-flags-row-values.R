## Checks of the values of one row against each other, and the correct rows they must leave
## alone: an SE in both places, the size of the participants randomised, the SD of a change,
## an end-point mean entered as a change, an SMD that the means do not give, the inverse ratio.
## All the numbers are invented.

.rv_flags <- function(d, measure = "g", ..., opts = list()) {
  if (is.null(d$study_id)) d$study_id <- paste0("S", seq_len(nrow(d)))
  x <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, flag_options = opts, ...)))
  suppressWarnings(suppressMessages(summary(x, flags = TRUE)))$flags_crude
}
.rv_split <- function(f) strsplit(f, "; (?=\\[)", perl = TRUE)[[1]]
.rv_alert <- function(f) grepl("[INVALID]", f, fixed = TRUE) | grepl("[DISCORDANT]", f, fixed = TRUE) | grepl("[UNUSUAL]", f, fixed = TRUE)
.rv_means <- function(n1, n2, m1, m2, s1, s2, ...) {
  data.frame(n_exp = n1, n_nexp = n2, mean_exp = m1, mean_nexp = m2, mean_sd_exp = s1, mean_sd_nexp = s2, ...)
}
.rv_user <- function(es, lo, up, type) {
  data.frame(user_es_crude = es, user_ci_lo_crude = lo, user_ci_up_crude = up, user_es_original_measure_crude = type)
}

test_that("an SD and an SE that are the same number are flagged, however close the means", {
  d <- .rv_means(38, 41, 33.6, 34.1, 1.9, 2.2, mean_se_exp = 1.9, mean_se_nexp = 2.2)
  f <- .rv_flags(d)
  expect_match(f, "[DISCORDANT] SD and SE that are the same number: 'mean_sd_exp' = 1.9 and 'mean_se_exp' = 1.9", fixed = TRUE)
  expect_match(f, "If it is the SE, the SD is 11.7 and 14.1", fixed = TRUE)
  # rounded apart, through the interval of the mean, in one group only, at baseline and for the changes
  expect_match(.rv_flags(transform(d, mean_se_exp = 1.91, mean_se_nexp = 2.18)), "SD and SE that are the same number", fixed = TRUE)
  ci <- .rv_means(38, 41, 33.6, 34.1, 1.9, 2.2, mean_ci_lo_exp = 29.9, mean_ci_up_exp = 37.3, mean_ci_lo_nexp = 29.8, mean_ci_up_nexp = 38.4)
  expect_match(.rv_flags(ci), "'mean_sd_exp' = 1.9 and the SE of its interval", fixed = TRUE)
  expect_match(.rv_flags(transform(d, mean_sd_nexp = 14.1)), "the same number: 'mean_sd_exp' = 1.9 and 'mean_se_exp' = 1.9. An SE", fixed = TRUE)
  ch <- setNames(d, sub("^mean_", "mean_change_", names(d)))
  expect_match(.rv_flags(ch), "'mean_change_sd_exp' = 1.9 and 'mean_change_se_exp' = 1.9", fixed = TRUE)
  # the SEs of these SDs say nothing
  expect_identical(.rv_flags(transform(d, mean_se_exp = 0.31, mean_se_nexp = 0.34)), "")
})

test_that("SDs and SEs of fewer participants than the row are flagged in both groups only", {
  d <- .rv_means(64, 61, 2.31, 2.24, 0.42, 0.45, mean_se_exp = 0.0857, mean_se_nexp = 0.0939)
  f <- .rv_flags(d)
  expect_match(f, "[DISCORDANT] SDs and SEs of smaller groups: 'mean_sd_exp' = 0.42 and 'mean_se_exp' = 0.0857 give 24 participants (n_exp = 64)", fixed = TRUE)
  expect_match(f, "give 23 (n_nexp = 61)", fixed = TRUE)
  # one SE common to the two groups, as a model gives, is smaller in one group and larger in the other
  expect_no_match(.rv_flags(.rv_means(20, 50, 2.31, 2.24, 0.42, 0.45, mean_se_exp = 0.075, mean_se_nexp = 0.075)), "smaller groups")
  # the rounding of an SE of one digit is left to the row
  expect_no_match(.rv_flags(transform(d, mean_se_exp = 0.05, mean_se_nexp = 0.06)), "smaller groups")
  expect_no_match(.rv_flags(d, opts = list(sd_se_n_ratio = 0)), "smaller groups")
})

test_that("percentages of fewer participants than the row are flagged, not a cut percentage", {
  d <- data.frame(n_exp = 82, n_nexp = 80, n_cases_exp = 27, n_cases_nexp = 19, prop_cases_exp = 0.435, prop_cases_nexp = 0.317)
  f <- .rv_flags(d, "or")
  expect_match(f, "[DISCORDANT] Proportions of smaller groups: 'prop_cases_exp' = 0.435 with 27 events gives 62 participants (n_exp = 82)", fixed = TRUE)
  expect_match(f, "'prop_cases_nexp' = 0.317 with 19 events gives 60 participants", fixed = TRUE)
  # 27 / 82 = 0.3293 and 19 / 80 = 0.2375, cut to three and to two decimals
  expect_false(.rv_alert(.rv_flags(transform(d, prop_cases_exp = 0.329, prop_cases_nexp = 0.237), "or")))
  expect_false(.rv_alert(.rv_flags(transform(d, prop_cases_exp = 0.32, prop_cases_nexp = 0.23), "or")))
})

test_that("the SD of a change is read against the only other SD of the row", {
  d <- data.frame(n_exp = 19, n_nexp = 18, mean_exp = 0.94, mean_nexp = 0.88, mean_sd_exp = 0.16, mean_sd_nexp = 0.15,
                  mean_change_exp = 0.12, mean_change_nexp = 0.06, mean_change_sd_exp = 0.70, mean_change_sd_nexp = 0.64)
  f <- .rv_flags(d)
  expect_match(f, "[UNUSUAL] SD of the change too large: 0.7 (from 'mean_change_sd_exp') against 0.16 (from 'mean_sd_exp'), 4.4 times", fixed = TRUE)
  expect_match(f, "close to the root of the group size", fixed = TRUE)
  # an ordinary SD of the change, and one group alone
  expect_no_match(.rv_flags(transform(d, mean_change_sd_exp = 0.19, mean_change_sd_nexp = 0.17)), "SD of the change too large")
  expect_no_match(.rv_flags(transform(d, mean_change_sd_nexp = 0.17)), "SD of the change too large")
  expect_no_match(.rv_flags(d, opts = list(change_sd_ratio_max = Inf)), "SD of the change too large")
})

test_that("end-point means entered as mean changes are flagged without the baseline", {
  d <- data.frame(n_exp = 27, n_nexp = 29, mean_exp = 14.2, mean_nexp = 15.9, mean_sd_exp = 4.4, mean_sd_nexp = 4.9,
                  mean_change_exp = 14.2, mean_change_nexp = 15.9, mean_change_sd_exp = 4.4, mean_change_sd_nexp = 4.9)
  expect_match(.rv_flags(d), paste0("[UNUSUAL] Same means at the end point and for the change: 'mean_change_exp' = 'mean_exp' = 14.2, ",
                                    "'mean_change_nexp' = 'mean_nexp' = 15.9, with the same SDs"), fixed = TRUE)
  expect_no_match(.rv_flags(transform(d, mean_change_nexp = -2.1)), "Same means")
})

test_that("an entered SMD that its means do not give is flagged for a small gap too", {
  d <- cbind(.rv_means(68, 71, 7.32, 7.25, 3.1, 3.2), .rv_user(-0.19, -0.52, 0.14, "g"))
  f <- .rv_flags(d)
  expect_match(f, "[DISCORDANT] Entered SMD that the means do not give: 'user_es_crude' = -0.19 while the means and SDs of the row give 0.022", fixed = TRUE)
  # said once: not again by the overlap of the two intervals
  expect_no_match(f, "Low CI overlap")
  expect_match(.rv_flags(cbind(.rv_means(68, 71, 7.32, 7.25, 3.1, 3.2), cohen_d = -0.19)), "'cohen_d' = -0.19 while", fixed = TRUE)
  expect_match(.rv_flags(cbind(.rv_means(68, 71, 7.32, 7.25, 3.1, 3.2), hedges_g = 0.27)), "'hedges_g' = 0.27 while", fixed = TRUE)
  expect_no_match(.rv_flags(d, opts = list(entered_smd_gap = Inf)), "Entered SMD")
})

test_that("an entered SMD is given the rounding, the choice of the SD, Hedges' correction and its direction", {
  m <- function(s1 = 3.1, s2 = 3.2, ...) .rv_means(68, 71, 8.4, 7.2, s1, s2, ...)
  expect_identical(.rv_flags(cbind(m(), .rv_user(0.38, 0.04, 0.72, "d"))), "")
  # 1.2 / 2.2 with the SD of the exposed group, 1.2 / 3.9 with that of the other group
  expect_no_match(.rv_flags(cbind(m(2.2, 3.9), cohen_d = 0.55)), "Entered SMD")
  expect_no_match(.rv_flags(cbind(m(2.2, 3.9), cohen_d = 0.31)), "Entered SMD")
  expect_no_match(.rv_flags(cbind(m(), cohen_d = 0.38, reverse_d = TRUE, reverse_means = TRUE)), "Entered SMD")
  # the sign alone
  expect_match(.rv_flags(cbind(m(), cohen_d = -0.38)), "The sign is the opposite one", fixed = TRUE)
  # another measure is not an SMD
  expect_no_match(.rv_flags(cbind(m(), .rv_user(1.2, 0.15, 2.25, "md")), "md"), "Entered SMD")
})

test_that("an SMD of the changes, or the value of another analysis of the row, is noted", {
  d <- data.frame(n_exp = 41, n_nexp = 39, mean_pre_exp = 26, mean_pre_nexp = 22, mean_pre_sd_exp = 7.5, mean_pre_sd_nexp = 7.1,
                  mean_exp = 21.2, mean_nexp = 21.6, mean_sd_exp = 7.8, mean_sd_nexp = 7.3, mean_change_exp = -4.8,
                  mean_change_nexp = -0.4, mean_change_sd_exp = 5.9, mean_change_sd_nexp = 6.1, cohen_d = -0.73)
  f <- .rv_flags(d)
  expect_match(f, "[INFO] Entered SMD of another analysis: 'cohen_d' = -0.73 is what the changes of the row give", fixed = TRUE)
  expect_false(any(grepl("^\\[DISCORDANT\\].*cohen_d", .rv_split(f))))
  # the same value with the other sign stays an alert
  expect_match(.rv_flags(transform(d, cohen_d = 0.73)), "[DISCORDANT] Entered SMD that the means do not give: 'cohen_d' = 0.73", fixed = TRUE)
  expect_match(.rv_flags(transform(d, cohen_d = 0.73)), "It is what the changes of the row give with the other sign", fixed = TRUE)
  e <- cbind(.rv_means(68, 71, 8.4, 7.2, 3.1, 3.2), cohen_d_change = 0.71, .rv_user(0.71, 0.37, 1.05, "d"))
  expect_match(.rv_flags(e), "[INFO] Entered SMD of another analysis: 'user_es_crude' = 0.71 is the value of 'cohen_d_change'", fixed = TRUE)
})

test_that("an entered mean difference is read against the difference of the means in the same way", {
  m <- .rv_means(68, 71, 7.32, 7.05, 3.1, 3.2)
  f <- .rv_flags(cbind(m, md = 0.72, md_se = 0.54))
  expect_match(f, "[DISCORDANT] Entered mean difference that the means do not give: 'md' = 0.72 while the means of the row give 0.27 (0.14 SD away)", fixed = TRUE)
  expect_match(f, "one of them is adjusted (its columns are then those of 'ancova_md')", fixed = TRUE)
  f <- .rv_flags(cbind(m, .rv_user(-0.27, -1.32, 0.78, "md")), "md")
  expect_match(f, "'user_es_crude' = -0.27 while the means of the row give 0.27", fixed = TRUE)
  expect_match(f, "The sign is the opposite one", fixed = TRUE)
  # its rounding, its direction, and the limit
  expect_identical(.rv_flags(cbind(m, md = 0.3, md_se = 0.54)), "")
  expect_identical(.rv_flags(cbind(m, md = -0.27, md_se = 0.54, reverse_md = TRUE)), "")
  expect_no_match(.rv_flags(cbind(m, md = 0.72, md_se = 0.54), opts = list(entered_smd_gap = Inf)), "Entered mean difference")
  # the difference of the changes, and the adjusted one of the row
  ch <- cbind(m, mean_pre_exp = 9.4, mean_pre_nexp = 8.1, mean_pre_sd_exp = 3.2, mean_pre_sd_nexp = 3.1, md = -1.03, md_se = 0.41)
  expect_match(.rv_flags(ch), "[INFO] Entered mean difference of another analysis: 'md' = -1.03 is what the changes of the row give", fixed = TRUE)
  expect_match(.rv_flags(cbind(m, md = 0.72, md_se = 0.54, ancova_md = 0.72, ancova_md_se = 0.54)), "is the value of 'ancova_md'", fixed = TRUE)
})

test_that("a pool whose entered SMDs do not follow the means has another convention", {
  d <- .rv_means(c(40, 52, 61, 47), c(42, 50, 58, 49), c(8.4, 9.1, 7.7, 8.9), c(7.2, 7.4, 6.9, 7.1), c(3.1, 2.9, 3.3, 3.0),
                 c(3.2, 3.1, 3.0, 2.8), cohen_d = c(0.90, 0.98, 0.61, 0.62))
  f <- .rv_flags(d)
  expect_true(all(grepl("[INFO] Entered SMDs of another convention", f[1:3], fixed = TRUE)))
  expect_false(any(grepl("Entered SMD that the means", f, fixed = TRUE)))
  # one row alone among rows that follow their means stays an alert
  d$cohen_d[2:4] <- c(0.57, 0.25, 0.62)
  f <- .rv_flags(d)
  expect_identical(grepl("Entered SMD that the means do not give", f, fixed = TRUE), c(TRUE, FALSE, FALSE, FALSE))
})

test_that("the exact inverse of the ratio of the row is noted, another ratio is discordant", {
  # 24 / 61 against 39 / 47: 0.47, printed as 2.11 for the other group
  d <- data.frame(n_cases_exp = 24, n_controls_exp = 61, n_cases_nexp = 39, n_controls_nexp = 47, or = 2.11, or_ci_lo = 1.12, or_ci_up = 3.97)
  f <- .rv_flags(d, "or")
  expect_match(f, "[INFO] Ratio that is the inverse of that of the row", fixed = TRUE)
  expect_match(f, "'reverse_or' = TRUE", fixed = TRUE)
  expect_false(.rv_alert(f))
  expect_identical(.rv_flags(cbind(d, reverse_or = TRUE), "or"), "")
  expect_true(.rv_alert(.rv_flags(transform(d, or = 1.52, or_ci_lo = 0.81, or_ci_up = 2.86), "or")))
})

test_that("an SD ten times that of the other group and an off-centre interval may be anomalies of the report", {
  f <- .rv_flags(.rv_means(28, 31, 47, 45.5, 73, 7.4))
  expect_match(f, "or the report prints it so: that is an anomaly of the study, to note and not to correct", fixed = TRUE)
  f <- .rv_flags(cbind(data.frame(n_exp = 33, n_nexp = 35), .rv_user(0.41, 0.07, 0.89, "g")))
  expect_match(f, "it is with the other sign of the lower bound", fixed = TRUE)
  expect_match(f, "or the report prints it so", fixed = TRUE)
  # the SE of each group gives both SDs back: they are those of the report
  f <- .rv_flags(.rv_means(28, 31, 47, 45.5, 73, 7.4, mean_se_exp = 13.8, mean_se_nexp = 1.33))
  expect_match(f, "[INFO] Extreme SD ratio between arms", fixed = TRUE)
  expect_false(.rv_alert(f))
})

test_that("a ratio more precise than its participants allow is flagged, a possible one is not", {
  hr <- function(...) cbind(data.frame(...), .rv_user(0.57, 0.26, 1.25, "hr"))
  expect_match(.rv_flags(hr(n_exp = 6, n_nexp = 7), "hr"), "[UNUSUAL] SE below", fixed = TRUE)
  expect_match(.rv_flags(hr(n_sample = 13), "hr"), "[UNUSUAL] SE below the minimum possible for a two-group comparison", fixed = TRUE)
  expect_identical(.rv_flags(hr(n_exp = 40, n_nexp = 41), "hr"), "")
  or <- function(lo, up, ...) cbind(data.frame(...), .rv_user(0.57, lo, up, "or"))
  expect_match(.rv_flags(or(0.26, 1.25, n_exp = 8, n_nexp = 9), "or"), "[UNUSUAL] SE below the minimum", fixed = TRUE)
  # the interval of 4 / 8 against 5 / 9 and wider ones are possible
  expect_false(.rv_alert(.rv_flags(or(0.08, 4.06, n_exp = 8, n_nexp = 9), "or")))
  rr <- function(lo, up) cbind(data.frame(n_exp = 8, n_nexp = 9), .rv_user(0.57, lo, up, "rr"))
  expect_match(.rv_flags(rr(0.47, 0.69), "rr"), "(a risk ratio of 0.57, ", fixed = TRUE)
  # 3 / 8 against 6 / 9 gives 0.56 [0.21, 1.53]
  expect_false(.rv_alert(.rv_flags(rr(0.21, 1.53), "rr")))
})

test_that("a very small crossover trial is not flagged for its SE, a larger trial still is", {
  g <- function(...) cbind(data.frame(...), .rv_user(-0.64, -1.46, 0.18, "g"))
  expect_false(.rv_alert(.rv_flags(g(n_sample = 7))))
  expect_false(.rv_alert(.rv_flags(g(n_exp = 7, n_nexp = 7))))
  # far below what a crossover trial of this size gives
  expect_true(.rv_alert(.rv_flags(cbind(data.frame(n_sample = 7), .rv_user(-0.64, -0.94, -0.34, "g")))))
  expect_true(.rv_alert(.rv_flags(cbind(data.frame(n_exp = 30, n_nexp = 30), .rv_user(-0.64, -0.90, -0.38, "g")))))
})

test_that("correct rows of ordinary studies get no alert", {
  # few exposed participants in a cohort
  expect_identical(.rv_flags(data.frame(n_exp = 190, n_nexp = 3100, n_cases_exp = 17, n_cases_nexp = 160), "or"), "")
  expect_match(.rv_flags(data.frame(n_exp = 100, n_nexp = 3100, n_cases_exp = 11, n_cases_nexp = 160), "or"), "[INFO] Extreme group size imbalance", fixed = TRUE)
  # a marker whose SD follows its mean
  expect_identical(.rv_flags(.rv_means(27, 26, 96, 13, 71, 9.4)), "")
  # groups that differ at baseline: the end point and the change disagree
  d <- data.frame(n_exp = 44, n_nexp = 42, mean_pre_exp = 31, mean_pre_nexp = 26, mean_pre_sd_exp = 9.6, mean_pre_sd_nexp = 9.1,
                  mean_exp = 25.4, mean_nexp = 25.9, mean_sd_exp = 9.9, mean_sd_nexp = 9.3, mean_change_exp = -5.6,
                  mean_change_nexp = -0.1, mean_change_sd_exp = 7.2, mean_change_sd_nexp = 6.8)
  expect_false(.rv_alert(.rv_flags(d)))
  # an interval on one common variance, with unequal groups and SDs: sp = 7.44, SE = 2.18
  d <- cbind(.rv_means(13, 94, 26, 22, 16, 5.6), md = 4, md_ci_lo = -0.33, md_ci_up = 8.33)
  expect_false(.rv_alert(.rv_flags(d, "md")))
})

test_that("no function of the package is defined twice", {
  dir <- test_path("..", "..", "R")
  skip_if_not(dir.exists(dir))
  code <- unlist(lapply(list.files(dir, "[.]R$", full.names = TRUE), readLines, warn = FALSE))
  def <- sub("^([.A-Za-z][.A-Za-z0-9_]*) <- function.*$", "\\1", grep("^[.A-Za-z][.A-Za-z0-9_]* <- function", code, value = TRUE))
  expect_identical(def[duplicated(def)], character(0))
})
