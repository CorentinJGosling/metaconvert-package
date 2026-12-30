## Two reports of one trial share several sets of numbers, a row copied by mistake shares one. The first
## are named once for the pair of studies, without any column to fill in; the second keep their alerts on
## both rows. Invented numbers.

.tw_iv <- function(d, measure = "g", ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...))), "input_validation")
}

.tw <- data.frame(study_id = c("Report1", "Report2", "Other"), outcome = "a", n_exp = c(31, 31, 40), n_nexp = c(29, 29, 42),
                  mean_exp = c(12.37, 12.37, 11.05), mean_sd_exp = c(4.31, 4.31, 4.62),
                  mean_nexp = c(14.52, 14.52, 13.44), mean_sd_nexp = c(4.77, 4.77, 5.08))
.tw2 <- rbind(.tw, transform(.tw, outcome = "b", mean_exp = mean_exp + 7.11, mean_nexp = mean_nexp + 6.23))

test_that("one shared set of numbers is a copied row, flagged on both rows", {
  iv <- .tw_iv(.tw)
  expect_match(iv[1:2], "[UNUSUAL] Identical endpoint summary statistics shared with", fixed = TRUE)
  expect_identical(iv[3], "")
  # the whole row copied, baseline included, is still one row
  d <- cbind(.tw, mean_pre_exp = c(20.13, 20.13, 19.2), mean_pre_sd_exp = c(4.11, 4.11, 4.4),
             mean_pre_nexp = c(19.87, 19.87, 20.1), mean_pre_sd_nexp = c(4.23, 4.23, 4.7))
  expect_match(.tw_iv(d)[1:2], "[UNUSUAL] Identical baseline summary statistics shared with", fixed = TRUE)
})

test_that("several shared sets are two reports of one trial, named once", {
  iv <- .tw_iv(.tw2)
  expect_identical(iv[2], paste0(
    "[UNUSUAL] Identical numbers in studies 'Report1' and 'Report2': 2 different sets of endpoint statistics, such as ",
    "rows 1 and 2. They are probably two reports of one trial, to count once in a meta-analysis. Their other identical ",
    "rows are not flagged"))
  expect_true(all(iv[-2] == ""))
  s <- suppressWarnings(suppressMessages(summary(convert_df(.tw2, measure = "g", verbose = FALSE))))
  expect_match(s$flags_crude[2], "Identical numbers in studies", fixed = TRUE)
  expect_false(any(grepl("Identical numbers", s$flags_adjusted)))
  # never in the same pool: a note
  d <- .tw2; d$outcome <- c("a", "b", "a", "c", "d", "a")
  iv <- .tw_iv(d, flag_options = list(flag_group = "outcome"))
  expect_match(iv[2], "[INFO] Identical numbers in studies 'Report1' and 'Report2'", fixed = TRUE)
  expect_false(any(grepl("UNUSUAL", iv)))
})

test_that("a third study that shares one set with two reports of one trial is flagged", {
  d <- .tw2; d[3, 3:8] <- d[1, 3:8]
  iv <- .tw_iv(d)
  expect_match(iv[1], "shared with Other (row 3)", fixed = TRUE)
  expect_match(iv[3], "[UNUSUAL] Identical endpoint summary statistics shared with 2 other studies|shared with Report1 \\(row 1\\)")
  expect_match(iv[2], "Identical numbers in studies", fixed = TRUE)
})

test_that("the 2x2 tables and the entered effects count too, except those that repeat by chance", {
  t2 <- data.frame(study_id = c("R1", "R2", "R1", "R2"), n_cases_exp = c(12, 12, 17, 17), n_exp = 40,
                   n_cases_nexp = c(21, 21, 9, 9), n_nexp = 38)
  iv <- .tw_iv(t2, "or")
  expect_match(iv[2], "Identical numbers in studies 'R1' and 'R2': 2 different sets of 2x2 counts", fixed = TRUE)
  expect_false(any(grepl("Identical 2x2", iv)))
  # rare events in equal groups
  t0 <- t2; t0$n_cases_exp <- c(1, 1, 3, 3); t0$n_cases_nexp <- c(0, 0, 1, 1); t0$n_exp <- t0$n_nexp <- 40
  iv <- .tw_iv(t0, "or")
  expect_false(any(grepl("Identical numbers", iv)))
  expect_true(all(grepl("[INFO] Identical 2x2 table", iv, fixed = TRUE)))
  u <- data.frame(study_id = c("R1", "R2", "R1", "R2"), n_exp = 31, n_nexp = 29, user_es_original_measure_crude = "g",
                  user_es_crude = c(.417, .417, .213, .213), user_ci_lo_crude = c(-.095, -.095, -.298, -.298),
                  user_ci_up_crude = c(.929, .929, .724, .724))
  expect_match(.tw_iv(u)[2], "2 different sets of effect sizes and CIs", fixed = TRUE)
})
