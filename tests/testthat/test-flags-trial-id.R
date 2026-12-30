## The optional column 'trial_id': two reports of one trial print the same numbers for a good
## reason, so the checks that look for a row copied from another study (V23, V65) do not compare
## them. Invented numbers.

.ti_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.ti_means <- data.frame(study_id = c("Report1", "Report2", "Other"), n_exp = c(31, 31, 40), n_nexp = c(29, 29, 42),
                        mean_exp = c(12.37, 12.37, 11.05), mean_sd_exp = c(4.31, 4.31, 4.62),
                        mean_nexp = c(14.52, 14.52, 13.44), mean_sd_nexp = c(4.77, 4.77, 5.08))

test_that("identical means in two reports are an alert, unless they share a trial_id", {
  f <- .ti_fl(.ti_means)
  expect_match(f[1:2], "[UNUSUAL] Identical endpoint summary statistics", fixed = TRUE)
  expect_match(f[1], "(rows that share a 'trial_id' are not compared)", fixed = TRUE)
  expect_false(any(grepl("Identical", .ti_fl(cbind(.ti_means, trial_id = c("T1", "T1", "T2"))))))
  # numbers, blanks and spaces
  expect_false(any(grepl("Identical", .ti_fl(cbind(.ti_means, trial_id = c(1, 1, NA))))))
  expect_false(any(grepl("Identical", .ti_fl(cbind(.ti_means, trial_id = c("T1", " T1 ", ""))))))
  # two trials, or a trial_id left blank, are compared as before
  expect_match(.ti_fl(cbind(.ti_means, trial_id = c("T1", "T2", "T3")))[1:2], "Identical endpoint", fixed = TRUE)
  expect_match(.ti_fl(cbind(.ti_means, trial_id = NA))[1:2], "Identical endpoint", fixed = TRUE)
  expect_match(.ti_fl(cbind(.ti_means, trial_id = c("T1", NA, NA)))[1:2], "Identical endpoint", fixed = TRUE)
})

test_that("a third study with the numbers of two reports of one trial is still named", {
  d <- .ti_means; d[3, -1] <- d[1, -1]
  f <- .ti_fl(cbind(d, trial_id = c("T1", "T1", "T2")))
  expect_match(f[1], "shared with Other (row 3)", fixed = TRUE)
  expect_match(f[3], "shared with 2 other studies|shared with Report1")
})

test_that("an identical effect and interval in two reports of one trial is not an alert", {
  d <- data.frame(study_id = c("Report1", "Report2", "Other"), n_exp = c(31, 31, 40), n_nexp = c(29, 29, 42),
                  user_es_original_measure_crude = "g", user_es_crude = c(0.417, 0.417, 0.213),
                  user_ci_lo_crude = c(-0.095, -0.095, -0.221), user_ci_up_crude = c(0.929, 0.929, 0.647))
  expect_match(.ti_fl(d)[1:2], "Identical effect size and CI", fixed = TRUE)
  expect_false(any(grepl("Identical effect size", .ti_fl(cbind(d, trial_id = c("T1", "T1", "T2"))))))
})
