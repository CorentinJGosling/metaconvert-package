## D3 by instrument: the SD of a row against the median of the other rows of its instrument, from
## a ratio of 4, or of 3 when the root of the group size brings it back to the others (an SE
## entered as an SD). Invented numbers.

.si_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.si <- data.frame(study_id = LETTERS[1:4], n_exp = 20, n_nexp = 20, mean_exp = c(50, 51, 48, 49), mean_nexp = c(52, 53, 50, 49.5),
                  mean_sd_exp = c(10, 11, 9, 2.2), mean_sd_nexp = c(10.4, 11.2, 9.3, 2.3), instrument = "Scale X")
.si_msg <- "SD outlier among the rows of instrument"

test_that("an SE entered as an SD is named among the rows of its instrument", {
  f <- .si_fl(.si)
  expect_equal(which(grepl(.si_msg, f, fixed = TRUE)), 4L)
  expect_match(f[4], "[UNUSUAL] SD outlier among the rows of instrument 'Scale X': spread = 2.251 is 4.5x below their median (10.202)", fixed = TRUE)
  expect_match(f[4], "times the square root of the group size, it is 10.06", fixed = TRUE)
})

test_that("three rows are enough: the row is not in the median it is compared with", {
  f <- .si_fl(.si[c(1, 2, 4), ])
  expect_equal(which(grepl(.si_msg, f, fixed = TRUE)), 3L)
  expect_false(any(grepl(.si_msg, .si_fl(.si[c(1, 4), ]), fixed = TRUE)))
})

test_that("another instrument is not compared", {
  d <- .si; d$instrument[4] <- "Scale Y"
  expect_false(any(grepl(.si_msg, .si_fl(d), fixed = TRUE)))
})

test_that("a ratio of 3 to 4 needs the group size to explain it", {
  d <- .si; d$mean_sd_exp[4] <- d$mean_sd_nexp[4] <- 3.1      # 3.3x below; 3.1 x sqrt(20) = 13.9
  expect_match(.si_fl(d)[4], .si_msg, fixed = TRUE)
  d$n_exp <- d$n_nexp <- 90                                  # 3.1 x sqrt(90) = 29.4
  expect_false(any(grepl(.si_msg, .si_fl(d), fixed = TRUE)))
  d$mean_sd_exp[4] <- d$mean_sd_nexp[4] <- 2.1               # 4.9x below
  expect_match(.si_fl(d)[4], .si_msg, fixed = TRUE)
})

test_that("the SDs of the mean changes are compared with each other", {
  d <- data.frame(study_id = LETTERS[1:4], n_exp = 25, n_nexp = 25, mean_change_exp = c(-5, -6, -4, -5.5), mean_change_nexp = c(-2, -3, -1, -2.5),
                  mean_change_sd_exp = c(7, 7.4, 6.8, 1.4), mean_change_sd_nexp = c(7.1, 7.2, 6.5, 1.5), instrument = "Scale X")
  f <- .si_fl(d)
  expect_equal(which(grepl(.si_msg, f, fixed = TRUE)), 4L)
  expect_match(f[4], "spread of the changes = 1.451", fixed = TRUE)
})
