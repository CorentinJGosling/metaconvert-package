## "Possible change scores as endpoint" (V9) is not given to a row that has its baseline means: they
## say which of its means are end points. Invented numbers.

.ce_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

test_that("the note needs a row without baseline means", {
  d <- data.frame(study_id = c("a", "b"), n_exp = 30, n_nexp = 32, mean_exp = c(-32.4, 14.1), mean_sd_exp = 5.1,
                  mean_nexp = c(-11.3, 16), mean_sd_nexp = 4.9)
  expect_match(.ce_fl(d, flag_options = list(enable_informational = TRUE))[1], "Possible change score as endpoint", fixed = TRUE)
  p <- cbind(d, mean_pre_exp = c(-11.5, 18), mean_pre_nexp = c(-11.2, 18.2), mean_pre_sd_exp = 5, mean_pre_sd_nexp = 5.2)
  expect_false(any(grepl("Possible change score", .ce_fl(p, flag_options = list(enable_informational = TRUE)))))
})
