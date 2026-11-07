## Precision disagreement between two routes of one row. The CI-overlap checks leave a
## disagreement that is only in the standard errors to the checks of the standard error,
## and none of those compares the SEs of two routes of the same row. On a raw mean
## difference an SE taken for an SD leaves the estimate where it was and changes its
## precision by sqrt(n). Two different routes whose SEs differ by a ratio of 2 or more
## (se_route_ratio_max) are reported. The rows are those of published meta-analyses.

.pr_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.pr_user <- function(measure, es, lo, up) {
  data.frame(user_es_original_measure_crude = measure, user_es_crude = es,
             user_ci_lo_crude = lo, user_ci_up_crude = up)
}
.pr_msg <- "Precision disagreement between estimates"
.pr_tail <- paste0(
  " - one interval is far too narrow or too wide for the other: an SE entered as an SD, a ",
  "CI read as a range, a wrong sample size, an interval that does not belong to this ",
  "estimate, or an interval adjusted for a design the summary data do not show (clustering)")

test_that("a mean difference whose published interval is four times too narrow", {
  # Gomes 2017: the SEs of a GEE model taken for SDs. The two estimates agree (-2.8 and
  # -2.77), so nothing compared them
  gomes <- cbind(data.frame(study_id = "Gomes 2017", n_exp = 15, n_nexp = 15, mean_exp = 162.98,
                            mean_se_exp = 10.24, mean_nexp = 165.75, mean_se_nexp = 12.47),
                 .pr_user("md", -2.8, -10.93, 5.33))
  s <- .pr_summary(gomes, "md")
  expect_equal(as.numeric(s$max_es_value_crude), -2.77, tolerance = 1e-10)
  # (the min / max columns are rounded to `digits`)
  expect_equal(as.numeric(s$max_es_se_crude), sqrt(10.24^2 + 12.47^2), tolerance = 1e-4)
  expect_identical(s$flags_crude, paste0(
    "[DISCORDANT] Precision disagreement between estimates: SE = 4.148 (user_input_crude) ",
    "vs 16.136 (means_se), ratio 3.9 (threshold: 2)", .pr_tail))
  # Huang 2012: Welch against the published interval, a ratio of 1.3
  huang <- cbind(data.frame(study_id = "Huang 2012", n_exp = 33, n_nexp = 29, mean_exp = 4.9,
                            mean_sd_exp = 4.3, mean_nexp = 8.5, mean_sd_nexp = 4.6),
                 .pr_user("md", -3.6, -5.3, -1.9))
  sh <- .pr_summary(huang, "md")
  expect_equal(as.numeric(sh$max_es_se_crude) / as.numeric(sh$min_es_se_crude), 1.31, tolerance = 1e-2)
  expect_false(grepl(.pr_msg, sh$flags_crude))
  # the threshold is an option. Re-pinned on 2026-11-07 (audit of that day, mE-02): the ratio
  # printed is the one compared, the Welch SE of the means (1.1358) divided by its ratio to
  # the pooled-SD SE of the same arms (1.1308): 1.1308 / 0.867 = 1.30, and the message says so
  expect_match(.pr_summary(huang, "md", flag_options = list(se_route_ratio_max = 1.3))$flags_crude,
               paste0("ratio 1.3 once the difference between a Welch and a pooled-SD standard ",
                      "error is set aside (threshold: 1.3)"), fixed = TRUE)
  expect_false(grepl(.pr_msg, .pr_summary(gomes, "md",
                                          flag_options = list(se_route_ratio_max = 4))$flags_crude))
})

test_that("a ratio, a proportion and a correlation", {
  # Secolo 2025: the risk ratio computed with the total as the non-events
  secolo <- cbind(data.frame(study_id = "Secolo 2025", n_cases_exp = 22, n_controls_exp = 0,
                             n_cases_nexp = 22, n_controls_nexp = 0),
                  .pr_user("rr", 1.0, 0.66, 1.52))
  # the table has no non-event: the message says what its standard error rests on
  expect_match(.pr_summary(secolo, "rr")$flags_crude, paste0(
    "[DISCORDANT] Precision disagreement between estimates: SE = 0.213 (user_input_crude) ",
    "vs 0.044 (2x2) on the log scale, ratio 4.8 (threshold: 3)", .pr_tail,
    ". The 2x2 table has an empty cell: its standard error is that of the continuity ",
    "correction, 0.5 in every cell here"), fixed = TRUE)
  # Bassetti 2020: a survival computed on 14 patients, not 63
  bassetti <- cbind(data.frame(study_id = "Bassetti 2020", prop = 0.5, n_sample = 64),
                    .pr_user("prop", 0.5, 0.24, 0.76))
  expect_identical(.pr_summary(bassetti, "prop")$flags_crude, paste0(
    "[DISCORDANT] Precision disagreement between estimates: SE = 0.133 (user_input_crude) ",
    "vs 0.062 (prop_single_group), ratio 2.1 (threshold: 2)", .pr_tail))
  # Rabel 2007: an interval that does not fit n = 602
  rabel <- cbind(data.frame(study_id = "Rabel 2007", pearson_r = 0.305, n_sample = 602),
                 .pr_user("r", 0.3, 0.1, 0.49))
  expect_identical(.pr_summary(rabel, "r")$flags_crude, paste0(
    "[DISCORDANT] Precision disagreement between estimates: SE = 0.101 (user_input_crude) ",
    "vs 0.037 (pearson_r), ratio 2.7 (threshold: 2)", .pr_tail))
  # an ordinary table, the risk ratio and its interval entered from its own counts
  usual <- cbind(data.frame(study_id = "usual", n_cases_exp = 30, n_controls_exp = 100,
                            n_cases_nexp = 30, n_controls_nexp = 100),
                 .pr_user("rr", 1.00, 0.64, 1.56))
  su <- .pr_summary(usual, "rr")
  expect_equal(as.numeric(su$max_es_se_crude) / as.numeric(su$min_es_se_crude), 1, tolerance = 1e-2)
  expect_identical(su$flags_crude, "")
})

test_that("variance conventions are not a precision disagreement", {
  # Welch against the pooled SD on unequal variances and sizes (ratio 1.4 at most here)
  d <- data.frame(study_id = c("a", "b"), n_exp = c(20, 60), n_nexp = c(80, 15),
                  mean_exp = 10, mean_sd_exp = c(6, 2), mean_nexp = 8, mean_sd_nexp = c(2, 6),
                  md = 2, md_sd = c(3.2, 3.2))
  s <- .pr_summary(d, "md")
  expect_true(all(as.numeric(s$n_estimations_crude) >= 2))
  expect_false(any(grepl(.pr_msg, s$flags_crude)))
  # a risk difference from a table and from the odds ratio of the same table
  t2 <- data.frame(study_id = "rd", n_cases_exp = 12, n_controls_exp = 88, n_cases_nexp = 25,
                   n_controls_nexp = 75, or = (12 * 75) / (88 * 25),
                   or_ci_lo = exp(log((12 * 75) / (88 * 25)) - 1.96 * sqrt(1/12 + 1/88 + 1/25 + 1/75)),
                   or_ci_up = exp(log((12 * 75) / (88 * 25)) + 1.96 * sqrt(1/12 + 1/88 + 1/25 + 1/75)),
                   baseline_risk = 0.25)
  expect_false(grepl(.pr_msg, .pr_summary(t2, "rd")$flags_crude))
  expect_false(grepl(.pr_msg, .pr_summary(t2, "or")$flags_crude))
  # an odds ratio entered alone with its cases and controls: its SE is an average over
  # the tables those margins allow, twice the exact one at n = 8000. Not evidence against
  # a correct interval entered beside it; with the two arm sizes the SE is the table's
  big <- data.frame(study_id = "or alone", or = 1333 * 3200 / (2667 * 800), n_cases = 2133,
                    n_controls = 5867, user_es_original_measure_crude = "or", user_es_crude = 2.00,
                    user_ci_lo_crude = 1.81, user_ci_up_crude = 2.21)
  sb <- .pr_summary(big, "or")
  se2 <- as.numeric(c(sb$min_es_se_crude, sb$max_es_se_crude))
  expect_setequal(c(sb$min_info_crude, sb$max_info_crude), c("or", "user_input_crude"))
  expect_gt(max(se2) / min(se2), 2)
  expect_false(grepl(.pr_msg, sb$flags_crude))
  big$n_exp <- 4000; big$n_nexp <- 4000
  sk <- .pr_summary(big, "or")
  se4 <- as.numeric(c(sk$min_es_se_crude, sk$max_es_se_crude))
  expect_equal(max(se4) / min(se4), 1, tolerance = 0.02)
})

test_that("not read where one route is built on an imputed pre-post correlation, nor for sem or nnt", {
  # a between-group SMD: endpoint means beside pre/post means, the published g and its
  # interval twice too narrow for the pre/post route at the default correlation
  pp <- cbind(data.frame(study_id = "pre/post", n_exp = 30, n_nexp = 30, mean_pre_exp = 20,
                         mean_pre_sd_exp = 5, mean_exp = 15, mean_sd_exp = 5, mean_pre_nexp = 20,
                         mean_pre_sd_nexp = 5, mean_nexp = 19, mean_sd_nexp = 5),
              .pr_user("g", -0.82, -0.95, -0.69))
  s <- .pr_summary(pp, "g")
  mm <- c(s$min_info_crude, s$max_info_crude)
  expect_true("means_sd_pre_post" %in% mm)
  ratio <- max(as.numeric(c(s$min_es_se_crude, s$max_es_se_crude))) /
    min(as.numeric(c(s$min_es_se_crude, s$max_es_se_crude)))
  expect_gt(ratio, 2)
  expect_false(grepl(.pr_msg, s$flags_crude))
  # with the correlation supplied, the comparison is legitimate
  pp$r_pre_post_exp <- 0.8; pp$r_pre_post_nexp <- 0.8
  expect_match(.pr_summary(pp, "g")$flags_crude, .pr_msg, fixed = TRUE)
  # a mean change and its SE do not involve the correlation for a raw mean difference
  ch <- cbind(data.frame(study_id = "change", n_exp = 25, mean_change_exp = -4,
                         mean_change_se_exp = 2.4),
              .pr_user("mdw", -4, -5.0, -3.0))
  sc <- .pr_summary(ch, "mdw")
  expect_match(sc$flags_crude, "SE = 2.400 (mean_change_se_single_group) vs 0.510 (user_input_crude), ratio 4.7",
               fixed = TRUE)
  # a p-value printed as a bound (p < 0.001, entered 0.001) gives an SE that is an upper
  # bound: 124 / qt gives 36.6 where the pre/post SDs give 4.1 at the supplied correlation
  pv <- data.frame(study_id = "Sathya Srini 2011", n_exp = 100, mean_pre_exp = 177,
                   mean_pre_sd_exp = 18, mean_exp = 301, mean_sd_exp = 43, r_pre_post_exp = 0.3,
                   mean_change_exp = 124, mean_change_pval_exp = 0.001)
  sp <- .pr_summary(pv, "mdw")
  expect_true("mean_change_pval_single_group" %in% c(sp$min_info_crude, sp$max_info_crude))
  expect_gt(max(as.numeric(c(sp$min_es_se_crude, sp$max_es_se_crude))) /
              min(as.numeric(c(sp$min_es_se_crude, sp$max_es_se_crude))), 8)
  expect_false(grepl(.pr_msg, sp$flags_crude))
  # the other way round is evidence: a p-value that implies more precision than the
  # interval entered beside it
  pv2 <- cbind(data.frame(study_id = "p", n_exp = 60, n_nexp = 60, md = -4, md_pval = 1e-6),
               .pr_user("md", -4, -9.5, 1.5))
  sp2 <- .pr_summary(pv2, "md")
  expect_match(sp2$flags_crude, "SE = 2.806 (user_input_crude) vs 0.775 (md_pval), ratio 3.6", fixed = TRUE)
  # the SEM: its routes are routinely different estimands
  sem <- data.frame(study_id = "sem", sem = 2, sem_ci_lo = 1.95, sem_ci_up = 2.05, n_sample = 40,
                    scale_sd = 5.2, icc = 0.85, n_measurements = 2, icc_type = "consistency")
  ss <- .pr_summary(sem, "sem")
  expect_identical(as.numeric(ss$n_estimations_crude), 2)
  expect_false(grepl(.pr_msg, ss$flags_crude))
  # the ICC: the one computed SE is the closed form, too small for an agreement ICC (the
  # default type), so a correct interval entered beside it is not evidence
  icc <- cbind(data.frame(study_id = "icc", icc = 0.80, n_sample = 200, n_measurements = 2),
               .pr_user("icc", 0.80, 0.55, 0.95))
  si <- .pr_summary(icc, "icc", icc_to_es = "raw")
  expect_identical(as.numeric(si$n_estimations_crude), 2)
  expect_gt(max(as.numeric(c(si$min_es_se_crude, si$max_es_se_crude))) /
              min(as.numeric(c(si$min_es_se_crude, si$max_es_se_crude))), 2)
  expect_false(grepl(.pr_msg, si$flags_crude))
  # the NNT: its SE is RD_SE / RD^2, so two close risk differences have distant SEs
  nnt <- cbind(data.frame(study_id = "nnt", n_cases_exp = 8, n_controls_exp = 92, n_cases_nexp = 14,
                          n_controls_nexp = 86),
               .pr_user("nnt", 9, 5, 45))
  expect_false(grepl(.pr_msg, .pr_summary(nnt, "nnt")$flags_crude))
})

test_that("an object built before these options existed is summarised with their defaults", {
  gomes <- cbind(data.frame(study_id = "Gomes 2017", n_exp = 15, n_nexp = 15, mean_exp = 162.98,
                            mean_se_exp = 10.24, mean_nexp = 165.75, mean_se_nexp = 12.47),
                 .pr_user("md", -2.8, -10.93, 5.33))
  obj <- suppressMessages(convert_df(gomes, measure = "md", verbose = FALSE))
  fo <- attr(obj, "flag_options")
  added <- c("smd_within_max", "overlap_min_diff_smd", "overlap_min_diff_r",
             "overlap_min_diff_logor", "overlap_min_diff_prop", "overlap_min_diff_rel",
             "se_route_ratio_max", "r_implied_range", "r_implied_tolerance",
             "se_route_ratio_max_empty_cell", "r_implied_share", "r_implied_rel_tolerance",
             "r_row_range")
  expect_true(all(added %in% names(fo)))
  # the object as an earlier version stored it
  attr(obj, "flag_options") <- fo[setdiff(names(fo), added)]
  attr(obj, "r_defaulted_exp") <- NULL
  s <- suppressWarnings(suppressMessages(summary(obj)))
  expect_match(s$flags_crude, "ratio 3.9 (threshold: 2)", fixed = TRUE)
  # and an option given to summary() still overrides the default
  s4 <- suppressWarnings(suppressMessages(summary(obj, flag_options = list(se_route_ratio_max = 4))))
  expect_false(grepl(.pr_msg, s4$flags_crude))
})

test_that("a standard error that would print as 0.000 keeps two significant digits", {
  f <- metaConvert:::.flag_internal_consistency(
    n_estimations = 2, dispersion = 0, overlap = 1, diff_mm = 0,
    opts = metaConvert:::.default_flag_options(), measure = "prop",
    min_info = "user_input_crude", max_info = "prop_single_group",
    min_es = 0.5, max_es = 0.5, min_se = 0.00012, max_se = 0.00041)
  expect_match(f[[1]], "SE = 0.00012 (user_input_crude) vs 0.00041 (prop_single_group), ratio 3.4",
               fixed = TRUE)
})

test_that("a 2x2 table with an empty cell and a published interval five times wider stays reported", {
  # Secolo 2025 and Gupta 2015: 22 / 0 against 22 / 0 and 24 / 0 against 24 / 0, a risk
  # ratio of 1 whose published interval is five times wider than the one of the continuity
  # correction
  d <- cbind(data.frame(study_id = c("Secolo 2025", "Gupta 2015"),
                        n_cases_exp = c(22, 24), n_controls_exp = 0,
                        n_cases_nexp = c(22, 24), n_controls_nexp = 0),
             .pr_user("rr", c(1, 1), c(0.66, 0.67), c(1.52, 1.49)))
  f <- strsplit(.pr_summary(d, "rr")$flags_crude, "; ", fixed = TRUE)
  expect_true(any(grepl("SE = 0.213 (user_input_crude) vs 0.044 (2x2) on the log scale, ratio 4.8 (threshold: 3)",
                        f[[1]], fixed = TRUE)))
  expect_true(any(grepl("SE = 0.204 (user_input_crude) vs 0.040 (2x2) on the log scale, ratio 5.0 (threshold: 3)",
                        f[[2]], fixed = TRUE)))
  for (i in 1:2) {
    expect_true(any(grepl("The 2x2 table has an empty cell: its standard error is that of the continuity correction",
                          f[[i]], fixed = TRUE)))
  }
  # 3 is the threshold of a table with an empty cell whatever the general one, and an
  # option of its own
  s3 <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "rr", verbose = FALSE),
                                                  flag_options = list(se_route_ratio_max = 4.9))))
  expect_true(all(grepl(.pr_msg, s3$flags_crude, fixed = TRUE)))
  s6 <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "rr", verbose = FALSE),
                                                  flag_options = list(se_route_ratio_max_empty_cell = 6))))
  expect_false(any(grepl(.pr_msg, s6$flags_crude, fixed = TRUE)))
})

test_that("a proportion with no event, or with events only, is not compared", {
  # its standard error is that of the continuity correction or of the interval method and
  # of nothing else: an arcsine interval is 2.8 times narrower than the corrected one at
  # 0 of 30, whatever the data
  up0 <- sin(1.96 / (2 * sqrt(30)))^2
  p <- cbind(data.frame(study_id = c("0 of 30", "30 of 30", "3 of 30"),
                        n_cases = c(0, 30, 3), n_sample = 30),
             .pr_user("prop", c(0, 1, 0.1), c(0, 1 - up0, 0.065), c(up0, 1, 0.135)))
  s <- suppressWarnings(suppressMessages(summary(convert_df(p, measure = "prop", verbose = FALSE),
                                                 digits = 10)))
  ratio <- pmax(as.numeric(s$min_es_se_crude), as.numeric(s$max_es_se_crude)) /
    pmin(as.numeric(s$min_es_se_crude), as.numeric(s$max_es_se_crude))
  expect_true(all(ratio[1:2] > 2.7))
  expect_false(any(grepl(.pr_msg, s$flags_crude[1:2], fixed = TRUE)))
  # an ordinary proportion whose interval is three times too narrow is still reported
  expect_true(grepl(.pr_msg, s$flags_crude[3], fixed = TRUE))
  # the proportion alone says it as well as the counts
  only_p <- cbind(data.frame(study_id = "0 of 30", prop = 0, n_sample = 30),
                  .pr_user("prop", 0, 0, up0))
  expect_false(grepl(.pr_msg, .pr_summary(only_p, "prop")$flags_crude, fixed = TRUE))
})
