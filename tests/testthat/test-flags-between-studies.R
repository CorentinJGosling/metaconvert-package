## Checks of a row against the other studies of its pool: the sign of the two means, a study in another
## unit, SDs without their decimal point, a very large study of the other direction. All the numbers are
## invented.

.bs_flags <- function(d, measure = "g", opts = list()) {
  if (is.null(d$study_id)) d$study_id <- paste0("S", seq_len(nrow(d)))
  x <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE)))
  suppressWarnings(suppressMessages(summary(x, flags = TRUE, flag_options = opts)))$flags_crude
}
.bs_alert <- function(f) grepl("\\[(INVALID|DISCORDANT|UNUSUAL)\\]", f)
.bs_user <- function(es, se, type, ...) {
  data.frame(user_es_crude = es, user_ci_lo_crude = es - 1.96 * se, user_ci_up_crude = es + 1.96 * se,
             user_es_original_measure_crude = type, ...)
}

test_that("a row of the other sign says so when its two means are negative and the others positive", {
  d <- data.frame(n_exp = c(36, 44, 51, 39, 57, 42, 48), n_nexp = c(38, 43, 49, 41, 55, 40, 47),
                  mean_exp = c(11.2, 12.6, 10.1, 13.4, 11.9, 12.2, -8.3), mean_nexp = c(13.5, 14.4, 12.6, 15.1, 14.3, 14.6, -13.4),
                  mean_sd_exp = c(5.1, 5.6, 4.9, 5.4, 5.2, 5.7, 10.8), mean_sd_nexp = c(5.3, 5.5, 5.0, 5.8, 5.6, 5.4, 11.2))
  f <- .bs_flags(d)
  expect_match(f[7], "[UNUSUAL] Sign opposite to most of the pool", fixed = TRUE)
  expect_match(f[7], "Its two means are negative and those of 6 of the 6 other rows positive", fixed = TRUE)
  expect_false(any(.bs_alert(f[1:6])))
  # negative means with the sign of the others say nothing
  d$mean_exp[7] <- -13.4; d$mean_nexp[7] <- -8.3
  expect_identical(.bs_flags(d)[7], "")
})

test_that("a study opposed to the others with an interval close to the null is no alert", {
  d <- .bs_user(c(0.46, 0.39, 0.57, 0.35, 0.51, 0.44, -0.31), c(0.19, 0.21, 0.20, 0.18, 0.2, 0.19, 0.17), "g", n_exp = 58, n_nexp = 61)
  expect_false(any(.bs_alert(.bs_flags(d))))
})

test_that("a study in another unit is flagged on its rows only", {
  es <- c(-1.8, -3.1, -1.4, -3.6, -2.5, -1.1); se <- c(2.6, 2.9, 2.7, 3.1, 2.8, 2.5)
  d <- .bs_user(c(es, -19, -31, -14), c(se, 23, 24, 22), "md", n_exp = 37, n_nexp = 38, study_id = c(paste0("S", 1:6), rep("S7", 3)))
  f <- .bs_flags(d, "md")
  expect_identical(grepl("[UNUSUAL] Study in another unit", f, fixed = TRUE), rep(c(FALSE, TRUE), c(6, 3)))
  expect_match(f[7], "in the 3 rows of this study, 8.", fixed = TRUE)
  expect_match(f[7], "It may be a percentage, a total instead of a mean, or another scale", fixed = TRUE)
  expect_false(any(.bs_alert(f[1:6])))
  # a standardized difference in a pool of raw ones
  d[7:9, 1:3] <- .bs_user(c(-0.19, -0.31, -0.14), 0.23, "md")[, 1:3]
  f <- .bs_flags(d, "md")
  expect_match(f[8], "It may be a standardized difference, a proportion or another scale", fixed = TRUE)
  # the same finding is said once
  expect_no_match(paste(f[7:9], collapse = ""), "S[ED] outlier")
  expect_false(any(.bs_alert(f[1:6])))
  # an SE far from the others beside an effect of their size is an SE outlier, not another unit
  d[7:9, 1:3] <- .bs_user(c(-1.9, -3.1, -1.4), 23, "md")[, 1:3]
  f <- .bs_flags(d[1:7, ], "md")
  expect_no_match(paste(f, collapse = ""), "another unit")
  expect_match(f[7], "SE outlier", fixed = TRUE)
  # a study three times less precise, and studies that do not agree with each other
  d[7:9, 1:3] <- .bs_user(c(-6, -9, -4), 8.4, "md")[, 1:3]
  expect_no_match(paste(.bs_flags(d, "md"), collapse = ""), "another unit")
  d[7:9, 1:3] <- .bs_user(c(-19, -31, -14), 23, "md")[, 1:3]
  d[1:3, 1:3] <- .bs_user(c(-0.2, -0.3, -0.1), 0.25, "md")[, 1:3]
  expect_no_match(paste(.bs_flags(d, "md"), collapse = ""), "another unit")
  expect_no_match(paste(.bs_flags(d, "md", list(unit_ratio_max = Inf)), collapse = ""), "another unit")
})

test_that("the SDs without their decimal point are flagged, not the correct ones, even when they are the majority", {
  d <- data.frame(n_exp = c(36, 44, 51, 39, 57, 42, 48), n_nexp = c(38, 43, 49, 41, 55, 40, 47),
                  mean_exp = c(1.42, 1.38, 1.47, 1.51, 1.44, 1.40, 1.49), mean_nexp = c(1.30, 1.33, 1.35, 1.37, 1.34, 1.31, 1.36),
                  mean_sd_exp = c(310, 295, 322, 301, .30, .32, .29), mean_sd_nexp = c(305, 312, 298, 317, .31, .30, .33))
  for (m in c("g", "md")) {
    f <- .bs_flags(d, m)
    expect_true(all(grepl("[UNUSUAL] SD without its decimal point: 'mean_sd_exp' = ", f[1:4], fixed = TRUE)))
    expect_false(any(.bs_alert(f[5:7])))
  }
  # it is seen on the row alone, and where every study has it, on end points or on changes
  expect_match(.bs_flags(d[2, ]), "'mean_sd_exp' = 295 and 'mean_sd_nexp' = 312 are whole numbers, while the means have 2 decimals (1.38 and 1.33)",
               fixed = TRUE)
  expect_true(all(grepl("SD without its decimal point", .bs_flags(d[1:4, ]), fixed = TRUE)))
  ch <- data.frame(n_exp = 30:35, n_nexp = 31:36, mean_change_exp = c(-0.42, 0.31, 0.27, -0.12, 0.36, 0.22),
                   mean_change_nexp = c(0.11, -0.08, 0.14, 0.05, -0.17, 0.09), mean_change_sd_exp = c(61, 54, .58, .66, .52, .60),
                   mean_change_sd_nexp = c(57, 63, .55, .59, .61, .56))
  f <- .bs_flags(ch)
  expect_true(all(grepl("[UNUSUAL] SD without its decimal point: 'mean_change_sd_exp' = ", f[1:2], fixed = TRUE)))
  expect_false(any(.bs_alert(f[3:6])))
  # whole SDs beside whole means, or beside means of their size
  expect_no_match(.bs_flags(data.frame(n_exp = 30, n_nexp = 31, mean_exp = 2, mean_nexp = 1, mean_sd_exp = 12, mean_sd_nexp = 11)), "decimal point: ")
  expect_no_match(.bs_flags(data.frame(n_exp = 30, n_nexp = 31, mean_exp = 14.25, mean_nexp = 12.41, mean_sd_exp = 12, mean_sd_nexp = 11)), "decimal point: ")
  expect_no_match(.bs_flags(d[2, ], opts = list(decimal_sd_ratio = Inf)), "decimal point: ")
  # a marker with means a hundred times larger is another scale, not a lost point
  d[1:4, c("mean_exp", "mean_nexp")] <- 1000 * d[1:4, c("mean_exp", "mean_nexp")]
  expect_no_match(paste(.bs_flags(d), collapse = ""), "decimal point: ")
})

test_that("a very large study against several small ones is noted, a study of their size is flagged", {
  o <- log(c(1.7, 2.3, 1.8, 2.2, 1.9, 2.5)); s <- c(.31, .36, .29, .34, .27, .38)
  pool <- function(se, n1, n2) {
    l <- c(o, log(0.78)); s <- c(s, se)
    data.frame(user_es_crude = exp(l), user_ci_lo_crude = exp(l - 1.96 * s), user_ci_up_crude = exp(l + 1.96 * s),
               user_es_original_measure_crude = "or", n_exp = c(130, 95, 140, 110, 160, 90, n1), n_nexp = c(125, 99, 150, 115, 155, 94, n2))
  }
  f <- .bs_flags(pool(0.03, 14000, 170000), "or")
  expect_match(f[7], "[INFO] Direction conflict in pool: this row is significantly negative", fixed = TRUE)
  expect_match(f[7], "With 184000 participants it is by far the largest study of the pool", fixed = TRUE)
  expect_false(any(.bs_alert(f)))
  expect_true(.bs_alert(.bs_flags(pool(0.03, 14000, 170000), "or", list(direction_conflict_large_n = Inf))[7]))
  expect_true(.bs_alert(.bs_flags(pool(0.075, 190, 180), "or")[7]))
})
