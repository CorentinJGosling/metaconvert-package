# The maintainer's answers of 2026-11-13 to four questions the corrections of the audit of the diff
# 079b3b0..0e78fae left open (audit/2026-11-07b-diff-audit/fix/F2/questions.md Q-F2-1, fix/F3/questions.md 1-3).
# Every block fails on tree_0e78fae (fix/run_test_tree.R pre) and passes on the corrected tree.

.sq_dec <- function(res) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(suppressWarnings(summary(res)))))
  out
}
.iv_dec <- function(res, i = 1) paste(attr(res, "input_validation")[[i]], collapse = " | ")

test_that("Q-F2-1: margins beside cells that show a negative count or an empty group are set to missing, and said so", {
  # cells -2 / 30 and 10 / 40 beside entered margins 8 / 70: the margin 8 is the sum taken on the
  # wrong cell, and the OR route completed the exposed arm (78 - 50) and computed J at N = 78
  d <- data.frame(study_id = c("negcell", "void", "valid"), or = 2, logor_se = 0.3,
                  n_cases_exp = c(-2, 0, 5), n_controls_exp = c(30, 0, 30),
                  n_cases_nexp = c(10, NA, 10), n_controls_nexp = c(40, NA, 40),
                  n_cases = c(8, 8, 15), n_controls = c(70, 22, 70))
  res <- suppressWarnings(convert_df(d, measure = "g", verbose = FALSE))
  s <- .sq_dec(res)
  expect_true(is.na(s$es_crude[1]))
  expect_true(is.na(s$es_crude[2]))
  for (i in 1:2) expect_match(.iv_dec(res, i), "[INVALID] 'n_cases' and 'n_controls' set to missing", fixed = TRUE)
  expect_match(.iv_dec(res, 1), "a negative count ('n_cases_exp' = -2)", fixed = TRUE)
  expect_match(.iv_dec(res, 2), "a group of two zero cells ('n_cases_exp' = 0 and 'n_controls_exp' = 0)", fixed = TRUE)
  # a valid table keeps its margins and its g: d = log(2) sqrt(3) / pi, g = d J(85 - 2)
  expect_false(grepl("set to missing", .iv_dec(res, 3), fixed = TRUE))
  J83 <- exp(lgamma(83 / 2) - log(sqrt(83 / 2)) - lgamma(82 / 2))
  expect_equal(s$es_crude[3], log(2) * sqrt(3) / pi * J83, tolerance = 1e-8)
  # under correct_inputs = FALSE nothing is set to missing
  res_f <- suppressWarnings(convert_df(d[1, ], measure = "g", correct_inputs = FALSE, verbose = FALSE))
  expect_false(grepl("'n_cases' and 'n_controls' set to missing", .iv_dec(res_f), fixed = TRUE))
})

test_that("QC, question 1 of F3: where the margins and the two arms agree, only n_sample is set to missing and the arm is kept", {
  # arms 60 / 40, n_sample 55 entered, margins 50 / 50 = 100 = 60 + 40: the means route reads the arms
  d <- data.frame(study_id = "a", mean_exp = 10, mean_sd_exp = 2, mean_nexp = 9, mean_sd_nexp = 2.5,
                  n_exp = 60, n_nexp = 40, n_sample = 55, n_cases = 50, n_controls = 50)
  res <- suppressWarnings(convert_df(d, measure = "md", verbose = FALSE))
  s <- .sq_dec(res)
  # Welch mean difference of the two arms, by hand
  expect_equal(s$es_crude, 1, tolerance = 1e-12)
  expect_equal(s$se_crude, sqrt(2^2 / 60 + 2.5^2 / 40), tolerance = 1e-10)
  iv <- .iv_dec(res)
  # re-pinned on 2026-11-16 (audit of the diff 0e78fae..0222fd2, QJ24 / jB-01): the 'n_sample'
  # entered is set aside and the total of the arms used in its place, not only set to missing
  expect_match(iv, "[INVALID] Inconsistent input: 'n_sample' = 55, but 'n_cases' + 'n_controls' = 100", fixed = TRUE)
  expect_match(iv, "the 'n_sample' entered is set aside and the total of the arms is used", fixed = TRUE)
  # margins that do not add up to the arms: both members still go, the margins with them (mB-04)
  d2 <- d; d2$n_cases <- 30; d2$n_controls <- 50
  iv2 <- .iv_dec(suppressWarnings(convert_df(d2, measure = "md", verbose = FALSE)))
  expect_match(iv2, "'n_exp' > 'n_sample', both set to missing, as are 'n_cases' and 'n_controls'", fixed = TRUE)
})

test_that("Question 2 of F3: V30 reads a repeated mean like a repeated SD, by its significant digits", {
  # both arms tie their SD (3 and 4, integers); the exposed arm also repeats its integer mean (6 -> 6)
  d <- data.frame(study_id = c("int_mean", "mean_3sig"),
                  mean_pre_exp = c(6, 12.5), mean_exp = c(6, 12.5), mean_pre_sd_exp = 3, mean_sd_exp = 3,
                  mean_pre_nexp = 7, mean_nexp = 5, mean_pre_sd_nexp = 4, mean_sd_nexp = 4,
                  n_exp = 30, n_nexp = 30)
  res <- suppressWarnings(convert_df(d, measure = "d", verbose = FALSE))
  expect_match(.iv_dec(res, 1), "[INFO] Baseline SD repeated in the endpoint slot", fixed = TRUE)
  expect_false(grepl("[UNUSUAL] Baseline SD copied", .iv_dec(res, 1), fixed = TRUE))
  # re-pinned on 2026-11-16 (QJ12 of the audit of the diff 0e78fae..0222fd2, jB-06): a repeated mean
  # strengthens the tie only when it is printed finely against the SD of its arm (SD / printing
  # unit >= 100); 12.5 repeated beside an SD of 3 is 30 units of 0.1, so the tie stays a note
  expect_match(.iv_dec(res, 2), "[INFO] Baseline SD repeated in the endpoint slot", fixed = TRUE)
  expect_false(grepl("[UNUSUAL] Baseline SD copied", .iv_dec(res, 2), fixed = TRUE))
})

test_that("Question 3 of F3: V29's plausibility band reads the rounding of min, max and SD", {
  # n = 5, scores 0 / 1, SD 0.55 printed 1: ratio 1.00 against a floor of 0.5 xi(5) = 1.18, but the
  # rounding allows up to (1 + 1) / (1 - 0.5) = 4, inside the band
  d <- data.frame(study_id = c("rounded", "variance_as_sd"), mean_exp = c(0.6, 20), min_exp = 0,
                  max_exp = c(1, 40), mean_sd_exp = c(1, 17), n_exp = c(5, 200),
                  mean_nexp = c(0.4, 20), mean_sd_nexp = c(0.5, 8), n_nexp = c(5, 200))
  res <- suppressWarnings(convert_df(d, measure = "md", verbose = FALSE))
  expect_false(grepl("Range/SD ratio implausible", .iv_dec(res, 1), fixed = TRUE))
  # n = 200: floor min(0.5 xi(200), 3) = 2.73; 40 / 17 = 2.35, and at most 41 / 16.5 = 2.48 with
  # the rounding: still below the band
  xi200 <- 2 * qnorm((200 - 0.375) / (200 + 0.25))
  expect_lt(41 / 16.5, min(0.5 * xi200, 3))
  expect_match(.iv_dec(res, 2), "[UNUSUAL] Range/SD ratio implausible for 'exp'", fixed = TRUE)
})
