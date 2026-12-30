## Findings that are facts to read, not signs of an error, are notes ([INFO]) and no longer alerts:
## a percentage that no count gives, an SD of 0 beside a floor score, a group of one, groups of very
## different sizes, a residual SD of an ANCOVA left unread. Invented numbers.

.dn_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.dn_iv <- function(d, measure = "or", ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...))), "input_validation")
}

test_that("one percentage that no count gives is a note, several of one study an alert", {
  one <- data.frame(study_id = c("S1", "S1", "S1", "S1"), prop_cases_exp = c(.36, .4, .52, .2), prop_cases_nexp = c(.4, .56, .24, .6),
                    n_exp = 25, n_nexp = 25)
  one$prop_cases_exp[1] <- .37
  iv <- .dn_iv(one)
  expect_match(iv[1], "[INFO]", fixed = TRUE)
  expect_match(iv[1], "'prop_cases_exp'", fixed = TRUE)
  expect_false(grepl("[UNUSUAL]", iv[1], fixed = TRUE))
  # percentages computed on other participants than the group size of the row
  all <- transform(one, prop_cases_exp = c(.37, .41, .54, .21), prop_cases_nexp = c(.39, .57, .26, .61))
  iv <- .dn_iv(all)
  expect_match(iv, "[UNUSUAL]", fixed = TRUE)
  expect_match(iv[1], "So are [0-9]+ of the [0-9]+ proportions of this study")
})

test_that("an SD of 0 is a note beside a whole or half mean, an error beside another mean", {
  d <- data.frame(study_id = c("a", "b", "c"), n_exp = 20, n_nexp = 20, mean_exp = c(0, 4.37, 5), mean_sd_exp = c(0, 0, 2),
                  mean_nexp = 6, mean_sd_nexp = 2)
  f <- .dn_fl(d)
  expect_match(f[1], "[INFO] Zero SD: 'mean_sd_exp' = 0", fixed = TRUE)
  expect_match(f[1], "possible when every participant has the same score", fixed = TRUE)
  expect_false(grepl("[INVALID]", f[1], fixed = TRUE))
  expect_match(f[2], "[INVALID]", fixed = TRUE)
  # beside an SE, an interval or a quantile that shows a spread, the zero is an error again
  z <- data.frame(study_id = "z", n_exp = 20, n_nexp = 20, mean_exp = 3, mean_sd_exp = 0, mean_nexp = 6, mean_sd_nexp = 2)
  expect_match(.dn_fl(z), "[INFO] Zero SD", fixed = TRUE)
  expect_match(.dn_fl(cbind(z, mean_se_exp = 0.4)), "[INVALID]", fixed = TRUE)
  expect_match(.dn_fl(cbind(z, mean_ci_lo_exp = 2.2, mean_ci_up_exp = 3.8)), "[INVALID]", fixed = TRUE)
  expect_match(.dn_fl(cbind(z, min_exp = 1, max_exp = 7)), "[INVALID]", fixed = TRUE)
  # no estimate in either case
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE))))
  expect_true(all(is.na(s$es_crude[1:2])))
  expect_false(is.na(s$es_crude[3]))
})

test_that("a group of one and groups of very different sizes are notes", {
  d <- data.frame(study_id = c("a", "b", "c"), n_exp = c(1, 400, 30), n_nexp = c(12, 4, 28), mean_exp = c(5.2, 5.7, 4.9),
                  mean_sd_exp = c(NA, 2.1, 2.4), mean_nexp = c(6.4, 6.1, 6.6), mean_sd_nexp = c(2.3, 2.2, 2.6))
  f <- .dn_fl(d)
  expect_match(f[1], "[INFO] n_exp = 1: a group of a single participant", fixed = TRUE)
  expect_match(f[2], "[INFO] Extreme group size imbalance", fixed = TRUE)
  expect_false(grepl("imbalance|single participant", f[3]))
})
