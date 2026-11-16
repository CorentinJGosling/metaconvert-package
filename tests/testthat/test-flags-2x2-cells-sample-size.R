## A group size a few units away from the sum of its two cells. Two cells that do not add
## up to their group size were invalid whatever the difference, the three values were set
## to missing and the row lost its 2x2 estimate. On a row that reports the four cells the
## table is whole without the group size, and a difference of a few participants is usually
## those without the outcome, or the randomised size printed beside the analysed counts.
## Up to 2 participants or 2% of the group the row is kept and flagged for verification.

.cs_summary <- function(d, measure = "rr", ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE, digits = 6)))
}
.cs_flags <- function(s) strsplit(s$flags_crude, "; ", fixed = TRUE)[[1]]
# Jakob 2012, bradycardia: 35 / 212 against 13 / 237, groups printed as 249 and 251, and a
# published risk ratio of 2.39 [1.55, 3.68] that the cells give as 2.72
.cs_brady <- data.frame(study_id = "Jakob 2012", n_cases_exp = 35, n_controls_exp = 212,
                        n_cases_nexp = 13, n_controls_nexp = 237, n_exp = 249, n_nexp = 251,
                        user_es_original_measure_crude = "rr", user_es_crude = 2.39,
                        user_ci_lo_crude = 1.55, user_ci_up_crude = 3.68)

test_that("the table is kept, read from its cells, and compared with the published ratio", {
  s <- .cs_summary(.cs_brady)
  f <- .cs_flags(s)
  expect_identical(f[1:2], c(
    paste0("[UNUSUAL] Sample size and 2x2 cells differ by 2: 'n_cases_exp' + 'n_controls_exp' = ",
           "247 against 'n_exp' = 249 (within 2 participants or 2% of the arm). The 2x2 table is ",
           "read from its cells - verify which of the two the analysis used"),
    paste0("[UNUSUAL] Sample size and 2x2 cells differ by 1: 'n_cases_nexp' + 'n_controls_nexp' = ",
           "250 against 'n_nexp' = 251 (within 2 participants or 2% of the arm). The 2x2 table is ",
           "read from its cells - verify which of the two the analysis used")))
  expect_false(any(startsWith(f, "[INVALID]")))
  # the route of the four cells: (35 / 247) / (13 / 250)
  expect_true(grepl("2x2", s$info_measure_crude, fixed = TRUE))
  expect_identical(s$max_info_crude, "2x2")
  expect_equal(as.numeric(s$max_es_value_crude), (35 / 247) / (13 / 250), tolerance = 1e-6)
  expect_equal(as.numeric(s$max_es_value_crude), 2.725, tolerance = 1e-4)
  # and the published ratio is now compared with it
  expect_true(any(grepl("Low CI overlap between min/max estimates: 70.66% .* min: user_input_crude, max: 2x2", f)))
  # the overall total follows from the two groups: it is the same difference, not a third one
  expect_identical(sum(grepl("differ by", f)), 2L)
  # the values are kept as entered
  v <- metaConvert:::.validate_input_data(
    metaConvert:::.check_data(.cs_brady, split_adjusted = TRUE, main_es = TRUE, format = "wide"),
    verbose = FALSE)
  expect_equal(v$data$n_exp, 249)
  expect_equal(v$data$n_cases_exp, 35)
  expect_equal(v$data$n_controls_exp, 212)
})

test_that("beyond 2 participants and 2%, or without the four cells, nothing has changed", {
  # 15 away in a group of 262: more than 2% (5.2), invalid as before
  far <- .cs_brady; far$n_exp <- 262
  s <- .cs_summary(far)
  f <- .cs_flags(s)
  # re-pinned 2026-11-02 (audit FX4a, Q4): V7 says what it sets to missing; re-pinned 2026-11-16
  # (audit of the diff 0e78fae..0222fd2, jC-01): the margins .check_data() derived from the cells
  # set to missing, and the total it derived from the two group sizes, go with them, and the
  # message names them (with three cells only the case margin was derived)
  .v7 <- function(sum, total, controls = TRUE) sprintf(paste0("[INVALID] 2x2 inconsistency: n_cases_exp + ",
    "n_controls_exp != n_exp (sum=%d, total=%d), all three set to missing, as are n_cases (derived from ",
    "n_cases_exp + n_cases_nexp)", if (controls) ", n_controls (derived from n_controls_exp + n_controls_nexp)" else "",
    " and n_sample (derived from n_exp + n_nexp)"), sum, total)
  expect_true(.v7(247, 262) %in% f)
  expect_false(grepl("2x2", s$info_measure_crude, fixed = TRUE))
  # 2% of a large group: 9 away in a group of 500 is kept, 11 is not
  big <- data.frame(study_id = "big", n_cases_exp = 91, n_controls_exp = 400, n_exp = 500,
                    n_cases_nexp = 60, n_controls_nexp = 440, n_nexp = 500)
  expect_true(any(grepl("differ by 9: 'n_cases_exp'", .cs_flags(.cs_summary(big)))))
  big$n_cases_exp <- 89
  expect_true(.v7(489, 500) %in% .cs_flags(.cs_summary(big)))
  # 2 participants in a small group, where 2% is less than one: kept
  small <- data.frame(study_id = "small", n_cases_exp = 6, n_controls_exp = 12, n_exp = 20,
                      n_cases_nexp = 3, n_controls_nexp = 17, n_nexp = 20)
  f <- .cs_flags(.cs_summary(small))
  expect_true(any(grepl("differ by 2: 'n_cases_exp'", f)))
  small$n_exp <- 21
  expect_true(.v7(18, 21) %in% .cs_flags(.cs_summary(small)))
  # three cells: nothing says the table is whole without the group size
  three <- .cs_brady; three$n_controls_nexp <- NA
  expect_true(.v7(247, 249, controls = FALSE) %in% .cs_flags(.cs_summary(three)))
  # a consistent table says nothing
  ok <- .cs_brady; ok$n_exp <- 247; ok$n_nexp <- 250
  expect_false(any(grepl("differ by|2x2 inconsistency", .cs_flags(.cs_summary(ok)))))
  # correct_inputs = FALSE keeps everything, and reports the large difference as before
  expect_true(any(grepl("2x2 inconsistency: n_cases_exp \\+ n_controls_exp != n_exp \\(sum=247, total=262\\)",
                        .cs_flags(.cs_summary(far, correct_inputs = FALSE)))))
})
