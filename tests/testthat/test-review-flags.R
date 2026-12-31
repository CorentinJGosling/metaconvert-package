## review_flags(): the flags of a data set as a list of rows to open, in order. Invented numbers.

.rf_dat <- data.frame(
  study_id = paste("Study", 1:8), outcome = rep(c("x", "y"), each = 4), n_exp = 30, n_nexp = 30,
  mean_exp = c(12.1, 13.4, 11.8, 12.6, 14.0, 12.9, 13.3, 12.2), mean_sd_exp = c(4.1, 4.4, 3.9, .8, 4.2, 4.0, 4.3, 3.8),
  mean_nexp = c(14.2, 14.9, 13.1, 17.4, 15.8, 14.1, 14.8, 13.9), mean_sd_nexp = c(4.3, 4.0, 4.1, .7, 4.5, 4.2, 4.4, 4.1))
.rf_cd <- function(d, ...) suppressWarnings(suppressMessages(convert_df(d, measure = "g", verbose = FALSE, ...)))

test_that("one line per row with an alert, the rows with alerts of several kinds first", {
  d <- .rf_dat; d$mean_exp[7] <- 40
  r <- review_flags(.rf_cd(d))
  expect_s3_class(r, "data.frame")
  expect_named(r, c("order", "scope", "pool", "rows", "study_id", "n_rows", "n_kinds", "kinds", "checks", "message"))
  expect_equal(r$order, seq_len(nrow(r)))
  expect_setequal(r$study_id, c("Study 4", "Study 7"))
  expect_equal(r$study_id[1], "Study 4")
  expect_true(all(diff(r$n_kinds) <= 0))
  expect_match(r$checks[1], "SD outlier", fixed = TRUE)
  expect_match(r$kinds[1], "dispersion", fixed = TRUE)
  expect_false(any(grepl("[INFO]", r$message, fixed = TRUE)))
})

test_that("the object, its summary and a summary read back from a file give the same list", {
  o <- .rf_cd(.rf_dat)
  a <- review_flags(o)
  s <- suppressMessages(summary(o))
  expect_identical(review_flags(s), a)
  f <- tempfile(fileext = ".csv"); on.exit(unlink(f))
  utils::write.csv(s[c("study_id", "flags_crude", "flags_adjusted")], f, row.names = FALSE)
  expect_identical(review_flags(utils::read.csv(f)), a)
  # the two columns pasted into one, with separators left alone
  p <- data.frame(study_id = s$study_id, flags = paste(s$flags_crude, s$flags_adjusted, sep = " ; "))
  expect_identical(review_flags(p)[c("study_id", "checks")], a[c("study_id", "checks")])
})

test_that("the rows come by kinds of alert, then the impossible values, then the number of findings", {
  s <- data.frame(study_id = c("a", "b", "c", "d", "e", "f"), flags = c(
    "[UNUSUAL] Large SMD: |g| = 3.4 (threshold: 3)",
    paste0("[DISCORDANT] Zero CI overlap between min and max estimates, x; [DISCORDANT] High dispersion across estimates: 2; ",
           "[DISCORDANT] Direction disagreement: min ES = -0.2, max ES = 0.2"),
    "[INFO] SE outlier, ratio method: SE = 2 (x)",
    "[UNUSUAL] Large SMD: |g| = 3.2 (threshold: 3); [UNUSUAL] SD outlier: spread = 0.2 is 6x below the pool median (1.2)",
    "[UNUSUAL] Large SMD: |g| = 3.1 (threshold: 3)", "[INVALID] ES outside its CI: 0.5 not within [0.6, 0.9]"))
  r <- review_flags(s, min_rows = 4)
  expect_equal(r$study_id, c("d", "f", "b", "a", "e"))
  expect_equal(r$n_kinds, c(2L, 1L, 1L, 1L, 1L))
  expect_equal(r$kinds[3], "methods")
})

test_that("a finding on a large part of a pool is said once", {
  d <- .rf_dat; d$mean_sd_exp <- d$mean_sd_nexp <- .4
  r <- review_flags(.rf_cd(d))
  expect_equal(r$scope[1], "meta-analysis")
  expect_equal(r$n_rows[1], 7L)
  expect_match(r$checks[1], "Large SMD", fixed = TRUE)
  expect_false(any(r$scope == "row" & grepl("Large SMD", r$checks)))
  # not with a higher share, nor in pools too small for min_rows
  expect_false("meta-analysis" %in% review_flags(.rf_cd(d), min_rows = 9)$scope)
  p <- review_flags(.rf_cd(d), pool = "outcome")
  expect_setequal(p$pool[1:2], c("x", "y")); expect_equal(sort(p$n_rows[1:2]), c(3L, 4L))
  # the pool is the flag_group of the object by default
  expect_identical(review_flags(.rf_cd(d, flag_options = list(flag_group = "outcome")))$pool[1:2], p$pool[1:2])
})

test_that("by = 'study' gathers the rows of a study", {
  d <- .rf_dat; d$study_id[7] <- "Study 4"; d$mean_exp[7] <- 40
  r <- review_flags(.rf_cd(d), by = "study")
  expect_equal(sum(r$study_id == "Study 4"), 1L)
  expect_equal(r$rows[r$study_id == "Study 4"], "4, 7")
  expect_equal(r$n_rows[r$study_id == "Study 4"], 2L)
})

test_that("the notes come last, each said once", {
  d <- cbind(.rf_dat, mean_pre_exp = 15.2, mean_pre_nexp = 15.1, mean_pre_sd_exp = 4.6, mean_pre_sd_nexp = 4.7)
  o <- .rf_cd(d)
  expect_false("note" %in% review_flags(o)$scope)
  r <- review_flags(o, notes = TRUE)
  k <- which(grepl("Default r_pre_post", r$checks, fixed = TRUE))
  expect_length(k, 1L); expect_equal(r$n_rows[k], 8L); expect_equal(r$scope[k], "note")
  expect_true(all(which(r$scope == "note") > max(c(0, which(r$scope != "note")))))
})

test_that("data without an alert give an empty list with the same columns", {
  r <- review_flags(.rf_cd(.rf_dat[-4, ]))
  expect_equal(nrow(r), 0L); expect_named(r, names(review_flags(.rf_cd(.rf_dat))))
})

test_that("the arguments are checked", {
  o <- .rf_cd(.rf_dat)
  expect_error(review_flags(1), "convert_df")
  expect_error(review_flags(data.frame(a = 1)), "no column of flags")
  expect_error(review_flags(o, pool = "zz"), "'zz'")
  expect_error(review_flags(o, min_share = 0), "min_share")
  expect_error(review_flags(o, min_rows = 1), "min_rows")
  expect_error(review_flags(o, notes = NA), "notes")
})

test_that("the messages of a cell are split and named", {
  m <- paste0("[INFO] Default r_pre_post = 0.8 used ('r_pre_post_exp' not provided by user); [UNUSUAL] Identical endpoint summary statistics ",
              "shared with A; B (row 2); [INVALID] n_exp = 1: the SD of a single participant")
  s <- .split_flags(c(m, NA, ""))
  expect_equal(lengths(s), c(3L, 0L, 0L))
  expect_equal(.flag_name(s[[1]]), c("Default r_pre_post", "Identical endpoint summary statistics", "Group of a single participant"))
  expect_equal(.flag_kind(.flag_name(s[[1]])[2:3]), c("copied", "size"))
  expect_equal(.flag_kind(c("SE outlier", "SD outlier", "ES outlier", "Low CI overlap between min/max estimates", "Direction outlier", "Zero SD")),
               c("interval", "dispersion", "effect", "methods", "direction", "dispersion"))
})

test_that("the checks of the values of a row and of the other studies have a name and a kind", {
  m <- c("[DISCORDANT] SDs and SEs of smaller groups: 'mean_sd_exp' = 0.42 and", "[DISCORDANT] Proportions of smaller groups: 'prop_cases_exp' = 0.4",
         "[UNUSUAL] SD of the change too large: 0.7 (from", "[UNUSUAL] Same means at the end point and for the change: 'mean_change_exp' =",
         "[DISCORDANT] Entered SMD that the means do not give: 'cohen_d' = 0.3", "[UNUSUAL] Study in another unit: the SD of the outcome",
         "[INFO] Ratio that is the inverse of that of the row: 0.5")
  n <- metaConvert:::.flag_name(m)
  expect_identical(n, c("Group sizes that the SDs and SEs do not give", "Group sizes that the proportions do not give", "SD of the change too large",
                        "Same means at the end point and for the change", "Entered SMD that the means do not give", "Study in another unit",
                        "Ratio of the other reference category"))
  expect_identical(metaConvert:::.flag_kind(n), c("size", "size", "dispersion", "copied", "methods", "effect", "direction"))
  expect_identical(metaConvert:::.flag_kind(c("Group of a single participant", "Extreme group size imbalance")), c("size", "size"))
})
