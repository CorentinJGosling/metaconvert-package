## Identical results reported by two different studies (audit of 47 published
## meta-analyses, 2026-10-09). [UNUSUAL] for an identical 2x2 table (total >= 30, at
## least two distinct non-zero counts) or for an identical entered effect size and CI
## whose sample sizes differ by at least identical_es_n_ratio (1.5): one interval cannot
## belong to two precisions. [INFO] when the effect size and CI are identical with close
## or unknown sample sizes. Rows sharing a study_id are left to the duplicate check.

.ir_issues <- function(d, measure = "d", ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE,
                                                    ...))), "input_validation")
}

test_that("one interval at two precisions is [UNUSUAL] on both rows", {
  d <- data.frame(study_id = c("Di 2020", "Guo 2020"), user_es_crude = 6.2,
                  user_ci_lo_crude = 1.29, user_ci_up_crude = 29.73, n_sample = c(42, 162),
                  user_es_original_measure_crude = "or")
  iv <- .ir_issues(d, "or")
  expect_identical(iv[1], paste0(
    "[UNUSUAL] Identical effect size and CI in 'user_es_crude' shared with 'Guo 2020' (row 2): ",
    "or = 6.2 [1.29, 29.73], despite different sample sizes (42 vs 162). Independent studies ",
    "cannot share an interval at different precision - verify this row was not copied from ",
    "another study, or that both reports do not describe the same sample"))
  expect_match(iv[2], "shared with 'Di 2020' (row 1): or = 6.2 [1.29, 29.73], despite different sample sizes (162 vs 42)",
               fixed = TRUE)
  # in the summary, in the crude flags only
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "or", verbose = FALSE),
                                                 flags = TRUE)))
  expect_true(all(grepl("[UNUSUAL] Identical effect size and CI", s$flags_crude, fixed = TRUE)))
  expect_false(any(grepl("Identical effect size", s$flags_adjusted)))
  # the ratio is an option: 3.86 is no longer enough at 5
  iv5 <- .ir_issues(d, "or", flag_options = list(identical_es_n_ratio = 5))
  expect_true(all(startsWith(iv5, "[INFO] Identical effect size and CI")))
})

test_that("an identical 2x2 table is [UNUSUAL], a different one never", {
  d <- data.frame(study_id = c("Xue 2021", "Xu 2021", "Jeon 2022", "Kobayashi 2018"),
                  n_cases_exp = c(14, 14, 49, 19), n_controls_exp = c(4, 4, 22, 11),
                  n_cases_nexp = c(3, 3, 2, 2), n_controls_nexp = c(14, 14, 11, 11))
  iv <- .ir_issues(d, "or")
  # re-pinned 2026-11-02 (audit FX4a, Q10): "unlikely to report" rather than "cannot report"
  expect_identical(iv[1], paste0(
    "[UNUSUAL] Identical 2x2 table shared with 'Xu 2021' (row 2): n_cases_exp = 14, ",
    "n_controls_exp = 4, n_cases_nexp = 3, n_controls_nexp = 14. Independent studies are ",
    "unlikely to report the same four counts by chance - verify this row was not copied ",
    "from another study, or that both reports do not describe the same sample"))
  expect_match(iv[2], "Identical 2x2 table shared with 'Xue 2021' (row 1)", fixed = TRUE)
  expect_false(any(grepl("Identical", iv[3:4])))
  # entered as cases and arm sizes, the same table is recognised
  d2 <- data.frame(study_id = c("A", "B"), n_cases_exp = 14, n_exp = 18, n_cases_nexp = 3,
                   n_nexp = 17)
  expect_true(all(grepl("Identical 2x2 table", .ir_issues(d2, "or"), fixed = TRUE)))
  # a small table, or one with a single distinct non-zero count, can repeat by chance
  small <- data.frame(study_id = c("A", "B"), n_cases_exp = 5, n_controls_exp = 4,
                      n_cases_nexp = 3, n_controls_nexp = 6)
  flat <- data.frame(study_id = c("A", "B"), n_cases_exp = 10, n_controls_exp = 10,
                     n_cases_nexp = 10, n_controls_nexp = 10)
  expect_false(any(grepl("Identical 2x2", .ir_issues(small, "or"))))
  expect_false(any(grepl("Identical 2x2", .ir_issues(flat, "or"))))
})

test_that("identical intervals at close or unknown sample sizes are [INFO] at most", {
  d <- data.frame(
    study_id = c("Xue 2021", "Xu 2021", "Jeon 2022", "Kobayashi 2018"),
    user_es_crude = c(0.778, 0.778, 0.85, 0.85), user_ci_lo_crude = c(0.535, 0.535, 0.55, 0.55),
    user_ci_up_crude = c(0.914, 0.914, 0.98, 0.98), n_cases = c(14, 14, 11, 11),
    n_sample = c(18, 18, 13, 13), user_es_original_measure_crude = "prop")
  # (Jeon and Kobayashi share their specificity, 11/13, not their 2x2 tables, 49/22/2/11
  # and 19/11/2/11: the block above shows that different tables raise nothing)
  iv <- .ir_issues(d, "prop")
  expect_false(any(grepl("[UNUSUAL] Identical", iv, fixed = TRUE)))
  expect_match(iv[1], paste0("[INFO] Identical effect size and CI in 'user_es_crude' shared with ",
                             "'Xu 2021' (row 2): prop = 0.778 [0.535, 0.914], with similar ",
                             "sample sizes (18 vs 18)"), fixed = TRUE)
  expect_match(iv[3], "shared with 'Kobayashi 2018' (row 4): prop = 0.85 [0.55, 0.98], with similar sample sizes (13 vs 13)",
               fixed = TRUE)

  r <- data.frame(study_id = c("Lamers 2018", "Verhoeven 2020", "Liu 2020", "Yong He 2022"),
                  user_es_crude = c(0.01, 0.01, -0.39, -0.39),
                  user_ci_lo_crude = c(-0.06, -0.06, -0.47, -0.47),
                  user_ci_up_crude = c(0.08, 0.08, -0.31, -0.31),
                  user_es_original_measure_crude = c("r", "r", "d", "d"),
                  n_sample = c(782, 903, NA, NA))
  iv <- .ir_issues(r)
  expect_match(iv[1], "[INFO] Identical effect size and CI in 'user_es_crude' shared with 'Verhoeven 2020' (row 2): r = 0.01 [-0.06, 0.08], with similar sample sizes (782 vs 903)",
               fixed = TRUE)
  expect_match(iv[3], "[INFO] Identical effect size and CI in 'user_es_crude' shared with 'Yong He 2022' (row 4): d = -0.39 [-0.47, -0.31], with no sample size to compare",
               fixed = TRUE)
  expect_false(any(grepl("[UNUSUAL]", iv, fixed = TRUE)))
})

test_that("rows of one study, other measures and other scopes are not compared", {
  same <- data.frame(study_id = c("Same", "Same"), user_es_crude = 0.5, user_ci_lo_crude = 0.1,
                     user_ci_up_crude = 0.9, n_sample = c(50, 200),
                     user_es_original_measure_crude = "d")
  expect_false(any(grepl("Identical effect size", .ir_issues(same))))
  meas <- data.frame(study_id = c("A", "B"), user_es_crude = 0.5, user_ci_lo_crude = 0.1,
                     user_ci_up_crude = 0.9, n_sample = c(50, 200),
                     user_es_original_measure_crude = c("d", "g"))
  expect_false(any(grepl("Identical effect size", .ir_issues(meas))))
  scope <- data.frame(study_id = c("A", "B"), user_es_crude = c(0.5, NA), user_ci_lo_crude = c(0.1, NA),
                      user_ci_up_crude = c(0.9, NA), user_es_adj = c(NA, 0.5),
                      user_ci_lo_adj = c(NA, 0.1), user_ci_up_adj = c(NA, 0.9),
                      user_es_original_measure_crude = "d", user_es_original_measure_adj = "d",
                      n_sample = c(50, 200))
  expect_false(any(grepl("Identical effect size", .ir_issues(scope))))
  # an adjusted copy is named in the adjusted flags
  adj <- data.frame(study_id = c("A", "B"), user_es_adj = 0.5, user_ci_lo_adj = 0.1,
                    user_ci_up_adj = 0.9, n_sample = c(50, 200),
                    user_es_original_measure_adj = "d")
  s <- suppressWarnings(suppressMessages(summary(convert_df(adj, measure = "d", verbose = FALSE),
                                                 flags = TRUE)))
  expect_true(all(grepl("[UNUSUAL] Identical effect size and CI in 'user_es_adj'",
                        s$flags_adjusted, fixed = TRUE)))
  expect_false(any(grepl("Identical effect size", s$flags_crude)))
  # the cross-row switch turns it off, like the other cross-study checks
  d <- data.frame(study_id = c("Di 2020", "Guo 2020"), user_es_crude = 6.2,
                  user_ci_lo_crude = 1.29, user_ci_up_crude = 29.73, n_sample = c(42, 162),
                  user_es_original_measure_crude = "or")
  expect_false(any(grepl("Identical", .ir_issues(d, "or",
                                                 flag_options = list(enable_cross_row = FALSE)))))
})

test_that("identical_es_n_ratio is an input-data option", {
  expect_equal(metaConvert:::.default_flag_options()$identical_es_n_ratio, 1.5)
  obj <- suppressMessages(convert_df(data.frame(study_id = "A", user_es_crude = 0.5,
                                                user_se_crude = 0.1,
                                                user_es_original_measure_crude = "d"),
                                     measure = "d", verbose = FALSE))
  expect_warning(suppressMessages(summary(obj, flag_options = list(identical_es_n_ratio = 2))),
                 "cannot reach the input-data checks")
})
