# The thresholds of an endpoint against a change estimate: 3.89 standard errors of the chance difference, 3.29 below
# 40 participants, and 2.58 for their direction. Invented numbers.
gt_flags <- function(base, n = 40, end = 10, ...) {
  # the exposed group is `base` above the other at baseline, and `end` above it at the end; every SD is 5
  d <- data.frame(study_id = "A", n_exp = n, n_nexp = n, mean_pre_exp = 30.01 + base, mean_pre_sd_exp = 5.01, mean_exp = 40.01 + end,
                  mean_sd_exp = 5.02, mean_pre_nexp = 30.01, mean_pre_sd_nexp = 5.03, mean_nexp = 40.01, mean_sd_nexp = 5.04,
                  r_pre_post_exp = 0.7, r_pre_post_nexp = 0.7)
  s <- summary(suppressWarnings(convert_df(d, measure = "g", verbose = FALSE)), flag_options = list(...))
  strsplit(s$flags_crude, "; ")[[1]]
}
gt_has <- function(x, what) any(grepl(what, x, fixed = TRUE))
gt_z <- function(base, n) qnorm(pt(base / (5.02 * sqrt(2 / n)), 2 * n - 2, lower.tail = FALSE), lower.tail = FALSE)

test_that("the defaults are read from 40 participants, and below", {
  o <- .default_flag_options()
  expect_equal(unlist(o[c("estimand_gap_z", "estimand_gap_z_small", "direction_gap_z")]),
               c(estimand_gap_z = 3.89, estimand_gap_z_small = 3.29, direction_gap_z = 2.58))
  gap <- "Endpoint and change estimates differ beyond chance"
  # 40 per group: 3.6 chance standard errors, then 4.3
  expect_true(gt_z(4.2, 40) > 3.4 && gt_z(4.2, 40) < 3.85)
  expect_gt(gt_z(5.2, 40), 4)
  expect_false(gt_has(gt_flags(4.2), gap))
  expect_true(gt_has(gt_flags(4.2, estimand_gap_z = 3.29), gap))
  expect_true(gt_has(gt_flags(5.2), gap))
  # 15 per group: 3, then 3.6
  expect_true(gt_z(6.3, 15) > 2.7 && gt_z(6.3, 15) < 3.25)
  expect_true(gt_z(7.7, 15) > 3.35 && gt_z(7.7, 15) < 3.85)
  expect_false(gt_has(gt_flags(6.3, n = 15), gap))
  expect_true(gt_has(gt_flags(6.3, n = 15, estimand_gap_z_small = 2.58), gap))
  expect_true(gt_has(gt_flags(7.7, n = 15), gap))
})

test_that("two opposite directions are still read at 2.58 standard errors, whatever the size", {
  # 40 per group, 1.5 points above at the end, 2 points of change below: 3 chance standard errors
  expect_true(gt_z(3.5, 40) > 2.7 && gt_z(3.5, 40) < 3.2)
  expect_true(gt_has(gt_flags(3.5, end = 1.5), "Direction disagreement"))
  expect_false(gt_has(gt_flags(3.5, end = 1.5, direction_gap_z = 3.29), "Direction disagreement"))
})
