## The possible range of the score (metaDETECT bench, 2026-11-03, point 3): optional columns
## score_min_possible and score_max_possible, the lowest and highest score the reported score
## can take (not the observed min_exp / max_exp). Arithmetic checks, so no false alarm on
## correct data: inverted bounds, a value outside the range, an SD larger than any sample of
## n values in the range can have (Bhatia-Davis, times n / (n - 1)), and an item format that
## contradicts the range. The floor-effect check reads the same range, and the item minimum
## it read from scale_min is now item_min (with item_max).

.sr_issues <- function(d, measure = "md", ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE,
                                                    ...))), "input_validation")
}
.sr_bound <- function(m, lo, hi, n) sqrt((hi - m) * (m - lo) * n / (n - 1))

test_that("an SD larger than the range allows is invalid (Hirsch 2016, CGI-I 1-7)", {
  d <- data.frame(study_id = c("Marcus2009", "Owen2009"), n_exp = c(164, 46), n_nexp = c(49, 49),
                  mean_exp = c(2.5, 2.2), mean_sd_exp = c(3.9, 1.1), mean_nexp = c(3.3, 3.6),
                  mean_sd_nexp = c(3.9, 1.1), score_min_possible = 1, score_max_possible = 7)
  iv <- .sr_issues(d)
  # the bound is read at the rounding of the mean that maximises it (2.5 -> 2.55)
  b <- .sr_bound(2.55, 1, 7, 164)
  expect_identical(strsplit(iv[1], "; ", fixed = TRUE)[[1]][1], sprintf(paste0(
    "[INVALID] SD larger than the possible range of the score allows: 'mean_sd_exp' = 3.9 with ",
    "mean 2.5 and n = 164 on [1, 7], whose largest possible SD is %s - check the SD (a variance, ",
    "or the SD of another score), the mean or 'score_min_possible' and 'score_max_possible'"),
    formatC(b, digits = 3, format = "fg", flag = "#")))
  expect_match(iv[1], "'mean_sd_nexp' = 3.9 with mean 3.3 and n = 49 on [1, 7]", fixed = TRUE)
  expect_identical(iv[2], "")
  # without the range, nothing; the values are kept
  d0 <- d[, setdiff(names(d), c("score_min_possible", "score_max_possible"))]
  expect_false(any(grepl("possible range", .sr_issues(d0))))
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "md", verbose = FALSE))))
  expect_equal(s$es_crude[1], 2.5 - 3.3)
})

test_that("the SD bound is exact: the most spread samples a range allows pass", {
  # n values at the two ends of [0, 10], k at 10: the largest SD for that mean
  for (n in c(2, 5, 30, 200)) for (k in unique(c(1, floor(n / 3), floor(n / 2), n - 1))) {
    x <- c(rep(10, k), rep(0, n - k))
    d <- data.frame(study_id = "a", n_exp = n, n_nexp = n, mean_exp = round(mean(x), 2),
                    mean_sd_exp = round(sd(x), 2), mean_nexp = 5, mean_sd_nexp = 1,
                    score_min_possible = 0, score_max_possible = 10)
    expect_false(grepl("SD larger", .sr_issues(d)), info = paste(n, k))
  }
  # a little above it is caught, a little below it is not. A mean printed as the integer 4
  # can be up to 4.5, where the bound is largest (audit 2026-11-06, nD-01: the rounding pad of
  # an integer is 0.5)
  b <- .sr_bound(4.5, 0, 10, 30)
  hi <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_exp = 4, mean_sd_exp = round(b + 0.05, 2),
                   mean_nexp = 5, mean_sd_nexp = 1, score_min_possible = 0, score_max_possible = 10)
  expect_match(.sr_issues(hi), "'mean_sd_exp'", fixed = TRUE)
  lo <- hi; lo$mean_sd_exp <- round(b - 0.01, 2)
  expect_false(grepl("SD larger", .sr_issues(lo)))
  # a mean change is a score in [-(hi - lo), hi - lo]; without the mean, the midpoint
  ch <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_change_exp = 0,
                   mean_change_sd_exp = 10.4, mean_change_nexp = 1, mean_change_sd_nexp = 2,
                   score_min_possible = 0, score_max_possible = 10)
  expect_match(.sr_issues(ch), "'mean_change_sd_exp' = 10.4 with mean 0 and n = 30 on [-10, 10] (a change)",
               fixed = TRUE)
  ns <- data.frame(study_id = "a", n_exp = 30, n_nexp = 30, mean_pre_sd_exp = 5.2,
                   mean_pre_sd_nexp = 1, score_min_possible = 0, score_max_possible = 10)
  expect_match(.sr_issues(ns), "'mean_pre_sd_exp' = 5.2 with no mean and n = 30 on [0, 10]", fixed = TRUE)
  # no arm size, no bound
  nn <- hi; nn$n_exp <- NA
  expect_false(grepl("SD larger", .sr_issues(nn)))
})

test_that("values outside the range and inverted bounds are invalid", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), n_exp = 30, n_nexp = 30,
                  mean_exp = c(20.3, 5, 3, 3), mean_sd_exp = 2, mean_nexp = c(22.1, 4, 3, 3),
                  mean_sd_nexp = 2, mean_change_exp = c(NA, NA, -7, NA),
                  q3_exp = c(NA, NA, NA, 7.4),
                  score_min_possible = c(1, 7, 0, 0), score_max_possible = c(7, 1, 6, 7))
  iv <- .sr_issues(d)
  expect_identical(iv[1], paste0(
    "[INVALID] Value outside the possible range of the score: 'mean_exp' = 20.3, 'mean_nexp' = ",
    "22.1 not within [1, 7] given by 'score_min_possible' and 'score_max_possible' - check that ",
    "the range is that of the score entered (a total or a subscale, not one item)"))
  expect_identical(iv[2], paste0("[INVALID] Possible score range empty or inverted: ",
                                 "'score_min_possible' = 7, 'score_max_possible' = 1, both set to missing"))
  expect_match(iv[3], "'mean_change_exp' = -7 exceeds +/-6, the largest change on [0, 6]", fixed = TRUE)
  # 7.4 is outside [0, 7] beyond the rounding of a 1-decimal value
  expect_match(iv[4], "'q3_exp' = 7.4 not within [0, 7]", fixed = TRUE)
  # on the bound itself: silent
  r <- d[4, ]
  r$q3_exp <- 7.0
  expect_false(grepl("outside the possible range", .sr_issues(r)))
})

test_that("an item format that contradicts the range is unusual", {
  d <- data.frame(study_id = c("sum", "item", "bad", "unknown_k"), n_sample = 200,
                  scale_mean = c(15, 1.5, 15, 15), cronbach_alpha = 0.85,
                  n_items = c(10, 10, 10, NA), item_min = 0, item_max = 3,
                  score_min_possible = c(0, 0, 0, 0), score_max_possible = c(30, 3, 40, 40),
                  scale_metric = c("sum", "item_mean", "sum", "sum"))
  iv <- .sr_issues(d, "alpha")
  expect_false(grepl("disagree", iv[1]))
  expect_false(grepl("disagree", iv[2]))
  expect_match(iv[3], paste0("[UNUSUAL] Possible score range and item format disagree: ",
                             "'score_min_possible' = 0, 'score_max_possible' = 40, while one item ",
                             "ranges over [0, 3] and the sum of the 10 items over [0, 30]"), fixed = TRUE)
  # a sum of an unknown number of items cannot be checked
  expect_false(grepl("disagree", iv[4]))
})

test_that("the floor-effect check reads the score range as it reads the item range", {
  base <- data.frame(study_id = "phq", n_sample = 300, cronbach_alpha = 0.85, n_items = 9,
                     scale_mean = 2.5)
  by_item <- cbind(base, item_min = 0, item_max = 3)
  by_cat <- cbind(base, item_min = 0, n_response_categories = 4)
  by_score <- cbind(base, score_min_possible = 0, score_max_possible = 27)
  f <- function(d) grep("floor", strsplit(.sr_issues(d, "alpha"), "; ", fixed = TRUE)[[1]], value = TRUE,
                        ignore.case = TRUE)
  expect_true(length(f(by_item)) == 1)
  expect_identical(f(by_item), f(by_cat))
  expect_identical(f(by_item), f(by_score))
  # a mean outside the score range is the floor check's own [INVALID]
  out <- by_score; out$scale_mean <- 30
  expect_match(.sr_issues(out, "alpha"), paste0(
    "[INVALID] Scale mean outside its own range: 'scale_mean' = 30 is not within [0, 27] given ",
    "by 'score_min_possible' and 'score_max_possible'"), fixed = TRUE)
})

test_that("a sheet written with scale_min is read as item_min, with a warning", {
  d <- data.frame(study_id = "phq", n_sample = 300, cronbach_alpha = 0.85, n_items = 9,
                  scale_mean = 2.5, scale_min = 0, n_response_categories = 4)
  expect_warning(res <- suppressMessages(convert_df(d, measure = "alpha", verbose = FALSE)),
                 "'scale_min' is read as 'item_min'")
  ref <- d; names(ref)[names(ref) == "scale_min"] <- "item_min"
  expect_identical(attr(res, "input_validation"), .sr_issues(ref, "alpha"))
  # the sheets offer the new columns
  s <- suppressMessages(data_extraction_sheet("alpha", verbose = FALSE))
  expect_true(all(c("item_min", "item_max", "score_min_possible", "score_max_possible") %in% names(s)))
  expect_false("scale_min" %in% names(s))
  s <- suppressMessages(data_extraction_sheet("g", verbose = FALSE))
  expect_true(all(c("instrument", "score_min_possible", "score_max_possible") %in% names(s)))
})
