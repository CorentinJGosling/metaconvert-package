# The ratio of the SDs of two arms: an alert from 7, unless the SDs follow their means. Invented numbers.
sr_flags <- function(s_e, s_n, m_e = 24, m_n = 26, pre = FALSE, n = 30, ...) {
  d <- data.frame(study_id = "A", n_exp = n, n_nexp = n, mean_exp = m_e, mean_sd_exp = s_e, mean_nexp = m_n, mean_sd_nexp = s_n)
  if (pre) names(d) <- sub("^mean_", "mean_pre_", names(d))
  if (pre) d <- cbind(d, mean_exp = 20, mean_sd_exp = 6.1, mean_nexp = 24, mean_sd_nexp = 6.3)
  o <- suppressWarnings(convert_df(d, measure = "g", verbose = FALSE, flag_options = list(...)))
  grepl("Extreme SD ratio", summary(o)$flags_crude)
}

test_that("a decimal point moved in the SD of one arm is an alert, also when the true SDs differ a little", {
  expect_true(sr_flags(64, 7.1))
  # 6.4 and 7.9: the first typed 64 gives 8.1, the second typed 79 gives 12.3
  expect_true(sr_flags(64, 7.9))
  expect_true(sr_flags(6.4, 79))
  expect_true(sr_flags(64, 7.9, pre = TRUE))
  expect_false(sr_flags(40, 7.1))
  expect_true(sr_flags(40, 7.1, sd_ratio_max = 5))
})

test_that("SDs that follow their means are not", {
  # a count of events: 0.4 (SD 0.9) against 5.2 (SD 8.1)
  expect_false(sr_flags(0.9, 8.1, m_e = 0.4, m_n = 5.2))
  expect_true(sr_flags(0.9, 8.1, m_e = 0.4, m_n = 5.2, sd_ratio_cv = 0))
  # means of two signs say nothing of the SDs
  expect_true(sr_flags(0.9, 8.1, m_e = -0.4, m_n = 5.2))
})

test_that("nor does a ratio that chance gives in very small groups", {
  expect_true(sr_flags(64, 7.1, n = 8))
  expect_false(sr_flags(64, 7.1, n = 4))
  # a decimal point moved is seen even there
  expect_true(sr_flags(710, 6.4, n = 4))
  # the p-value is that of the F test of two variances
  set.seed(2); a <- rnorm(5, 0, 10); b <- rnorm(6)
  p <- var.test(a, b)$p.value
  f <- metaConvert:::.sd_ratio_by_chance
  expect_identical(f(sd(a), sd(b), 5, 6), p >= 1e-4)
  expect_false(f(64, 7.1, NA, 30))
})
