## The SE of an entered d or g: below the minimum of two independent groups (F5, from 0.7), and
## below the convention that the other rows of its pool share (PC). Invented numbers.

.sc_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.sc_g <- c(.3, .42, .25, .5, .35, .41); .sc_n <- c(20, 30, 25, 40, 22, 35)
.sc_se <- function(k = 1) k * sqrt(2 / .sc_n + .sc_g^2 / (4 * .sc_n))
.sc <- function(se) data.frame(study_id = letters[1:6], n_exp = .sc_n, n_nexp = .sc_n, user_es_original_measure_crude = "g",
                               user_es_crude = .sc_g, user_se_crude = round(se, 3))
.sc_msg <- "SE below that of the other rows of the pool"

test_that("an SE below the convention of its pool is named", {
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(.sc_se())), fixed = TRUE)))
  se <- .sc_se(); se[6] <- .8 * se[6]
  f <- .sc_fl(.sc(se))
  expect_equal(which(grepl(.sc_msg, f, fixed = TRUE)), 6L)
  expect_match(f[6], "is 0.80 times the SE of two independent groups of 35 and 35, while 5 of the 5 other rows are near 1.00 times theirs",
               fixed = TRUE)
})

test_that("the convention is that of the pool, not the textbook", {
  # a review of changes, whose SEs are 0.8 of those of two independent groups: nothing
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(.sc_se(.8))), fixed = TRUE)))
})

test_that("a pool without a convention, a pool of 3 rows and a wide SE are not read", {
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(.sc_se() * c(1, .85, 1.2, .9, 1.4, .8))), fixed = TRUE)))
  se <- .sc_se(); se[1] <- .8 * se[1]
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(se)[1:3, ]), fixed = TRUE)))
  se <- .sc_se(); se[6] <- 1.3 * se[6]
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(se)), fixed = TRUE)))
})

test_that("the rounding of the interval is allowed for", {
  # 0.17 wide intervals printed with one decimal
  n <- 400; g <- c(.3, .4, .2, .5, .3, .4); se <- sqrt(2 / n + g^2 / (4 * n))
  d <- data.frame(study_id = letters[1:6], n_exp = n, n_nexp = n, user_es_original_measure_crude = "g", user_es_crude = g,
                  user_ci_lo_crude = round(g - 1.96 * se, 1), user_ci_up_crude = round(g + 1.96 * se, 1))
  expect_false(any(grepl(.sc_msg, .sc_fl(d), fixed = TRUE)))
})

test_that("an SE under 0.7 of the minimum is named by the minimum, not twice", {
  se <- .sc_se(); se[6] <- .66 * se[6]
  f <- .sc_fl(.sc(se))[6]
  expect_match(f, "[UNUSUAL] SE below the minimum for two independent groups", fixed = TRUE)
  expect_false(grepl(.sc_msg, f, fixed = TRUE))
  expect_false(grepl("SE below the minimum", .sc_fl(.sc(se), flag_options = list(se_two_group_floor_margin = .6))[6], fixed = TRUE))
})

test_that("the options are checked and switch the check off", {
  se <- .sc_se(); se[6] <- .8 * se[6]
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(se), flag_options = list(se_convention = FALSE)), fixed = TRUE)))
  expect_false(any(grepl(.sc_msg, .sc_fl(.sc(se), flag_options = list(se_convention_gap = .3)), fixed = TRUE)))
  for (o in list(list(se_convention_share = 2), list(se_convention_gap = 1), list(se_convention_min_rows = 1), list(se_convention = "yes"))) {
    expect_warning(convert_df(.sc(se), measure = "g", verbose = FALSE, flag_options = o), names(o))
  }
})
