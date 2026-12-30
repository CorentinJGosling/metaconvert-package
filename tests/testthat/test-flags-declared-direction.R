## O: the sign of each effect against the direction of its scale, declared in 'higher_is'
## ("better" / "worse"). Invented numbers.

.od_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

# a symptom score: the exposed group is always lower, so better
.od <- data.frame(study_id = LETTERS[1:5], n_exp = 30, n_nexp = 30, mean_exp = c(20, 21, 19, 18, 17), mean_nexp = c(25, 24, 23, 22, 21),
                  mean_sd_exp = 8, mean_sd_nexp = 8, user_es_original_measure_crude = "g", user_es_crude = c(.61, .37, .5, .49, .48),
                  user_se_crude = .26, higher_is = "worse")
.od_msg <- "[UNUSUAL] Sign against the declared direction of the scale"

test_that("one entered effect of the other sign is named, and it alone", {
  expect_false(any(grepl("declared direction", .od_fl(.od))))
  d <- .od; d$user_es_crude[4] <- -.49
  f <- .od_fl(d)
  expect_equal(which(grepl(.od_msg, f, fixed = TRUE)), 4L)
  expect_match(f[4], "in 4 of the 5 rows of the pool that can be read", fixed = TRUE)
  # without the column, nothing
  expect_false(any(grepl("declared direction", .od_fl(d[names(d) != "higher_is"]))))
  # switched off
  expect_false(any(grepl("declared direction", .od_fl(d, flag_options = list(declared_direction = FALSE)))))
})

test_that("scales of two directions computed by the package without a reverse column are named", {
  d <- .od[c("study_id", "n_exp", "n_nexp", "mean_exp", "mean_nexp", "mean_sd_exp", "mean_sd_nexp", "higher_is")]
  expect_false(any(grepl("declared direction", .od_fl(d))))
  d$higher_is[2] <- "better"
  for (m in c("g", "md")) expect_equal(which(grepl(.od_msg, .od_fl(d, m), fixed = TRUE)), 2L, info = m)
  # and are not once the row is reversed
  d$reverse_means <- c(FALSE, TRUE, FALSE, FALSE, FALSE)
  expect_false(any(grepl("declared direction", .od_fl(d))))
})

test_that("a pool split evenly names all its rows, a single row or an effect near 0 none", {
  d <- .od[1:2, ]; d$user_es_crude[2] <- -.37
  expect_true(all(grepl("in as many rows of the pool (1)", .od_fl(d), fixed = TRUE)))
  expect_false(any(grepl("declared direction", .od_fl(d[1, ]))))
  d <- .od; d$user_es_crude[4] <- -.03
  expect_false(any(grepl("declared direction", .od_fl(d))))
})

test_that("a row whose end point and change point to opposite groups is not read", {
  d <- .od; d$user_es_crude[4] <- -.49
  d$mean_change_exp <- c(NA, NA, NA, 2, NA); d$mean_change_nexp <- c(NA, NA, NA, -1, NA)
  expect_false(any(grepl("declared direction", .od_fl(d))))
})

test_that("the pools are those of flag_group", {
  d <- rbind(.od, .od); d$study_id <- letters[1:10]; d$outcome <- rep(c("x", "y"), each = 5)
  d$user_es_crude[6:10] <- -d$user_es_crude[6:10]
  expect_false(any(grepl("declared direction", .od_fl(d, flag_options = list(flag_group = "outcome")))))
  expect_true(all(grepl(.od_msg, .od_fl(d), fixed = TRUE)))
})

test_that("other words are read, and one that cannot be read is named", {
  d <- .od; d$higher_is <- c("Worse", "higher = worse", " worse ", "WORSE", "pire"); d$user_es_crude[4] <- -.49
  expect_equal(which(grepl(.od_msg, .od_fl(d), fixed = TRUE)), 4L)
  d$higher_is[1] <- "xyz"
  f <- .od_fl(d)
  expect_match(f[1], "[UNUSUAL] Unrecognised 'higher_is' value 'xyz'", fixed = TRUE)
  expect_match(f[4], "in 3 of the 4 rows", fixed = TRUE)
})
