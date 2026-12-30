## A mean change entered beside pre/post means that is not their difference: a gap of a few
## dropouts or of a least-squares mean is a note, a larger one an alert. Invented numbers.

.cg_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.cg_row <- function(chg) data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_pre_exp = 50.2, mean_exp = 45.1, mean_pre_sd_exp = 10,
  mean_sd_exp = 10.4, mean_pre_nexp = 50.1, mean_nexp = 49.1, mean_pre_sd_nexp = 10, mean_sd_nexp = 9.8, mean_change_exp = chg,
  mean_change_sd_exp = 8, mean_change_nexp = -1, mean_change_sd_nexp = 8)

test_that("the severity of the gap follows its size", {
  expect_match(.cg_fl(.cg_row(-4.6)), "[INFO] Mean change differs from the pre/post means: -4.6 against -5.1 (exposed group)", fixed = TRUE)
  expect_match(.cg_fl(.cg_row(-3)), "[UNUSUAL] Mean change differs from the pre/post means: -3 against -5.1 (exposed group)", fixed = TRUE)
  expect_match(.cg_fl(.cg_row(-13)), "[DISCORDANT] Mean change differs from the pre/post means: -13 against -5.1 (exposed group)", fixed = TRUE)
  expect_false(grepl("Mean change differs", .cg_fl(.cg_row(-5.1))))
})

test_that("a small gap does not hide a sign entered the other way", {
  f <- .cg_fl(.cg_row(4.6))
  expect_match(f, "[UNUSUAL] Sign of 'mean_change_exp' (4.6) disagrees with", fixed = TRUE)
})

test_that("without the baseline SD the message keeps its severity", {
  expect_match(.change_off_means_msg(4.5, 5, se0 = 1.6), "^\\[UNUSUAL\\]")
  expect_match(.change_off_means_msg(4.5, 5, se0 = 1.6, sd0 = 10), "^\\[INFO\\]")
  expect_match(.change_off_means_msg(4.5, 5), "^\\[DISCORDANT\\]")
})
