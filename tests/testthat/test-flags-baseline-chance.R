# Two randomised groups that differ before the treatment by more than chance gives (V21, 2.0.4).
# All the numbers are invented.
bc_dat <- function(sd_e = 6, sd_n = 6.4, m_e = 41.2, m_n = 40.1, n = c(36, 34)) {
  data.frame(study_id = "A", n_exp = n[1], n_nexp = n[2],
             mean_pre_exp = m_e, mean_pre_sd_exp = sd_e, mean_pre_nexp = m_n, mean_pre_sd_nexp = sd_n,
             mean_exp = 36.3, mean_sd_exp = 6.1, mean_nexp = 38.9, mean_sd_nexp = 6.3)
}
bc_msg <- function(d, ...) {
  o <- convert_df(d, measure = "g", verbose = FALSE, flag_options = list(...))
  m <- strsplit(attr(o, "input_validation"), "; ")[[1]]
  m[grepl("baseline imbalance", m)]
}

test_that("an SE entered as the baseline SD is named", {
  m <- bc_msg(bc_dat(sd_e = 1.0, sd_n = 1.1, m_e = 41.2, m_n = 39.9))
  expect_match(m, "^\\[UNUSUAL\\] 'mean_pre_exp' vs 'mean_pre_nexp'")
  expect_match(m, "more than chance gives between randomised groups")
  expect_match(m, "are standard errors \\(read as such, the difference is an ordinary one, 0.21 SD\\)")
  expect_match(m, "not randomised")
})

test_that("an ordinary difference keeps its note, or nothing", {
  expect_length(bc_msg(bc_dat()), 0)
  m <- bc_msg(bc_dat(m_e = 43.5))
  expect_match(m, "^\\[INFO\\]")
  expect_match(m, "ANCOVA-adjusted statistics recommended")
})

test_that("a difference that SEs would not explain does not mention them", {
  m <- bc_msg(bc_dat(m_e = 71.2, m_n = 40.1, sd_e = 6, sd_n = 6.4))
  expect_match(m, "^\\[UNUSUAL\\]")
  expect_no_match(m, "standard errors")
})

test_that("the p-value is the one of the t test", {
  set.seed(1); a <- rnorm(36, 3); b <- rnorm(34, 2)
  p <- t.test(a, b, var.equal = TRUE)$p.value
  sp <- sqrt((35 * var(a) + 33 * var(b)) / 68)
  expect_equal(metaConvert:::.baseline_chance(abs(mean(a) - mean(b)) / sp, 36, 34), p)
})

test_that("baseline_chance_p sets the limit, and 0 keeps the note only", {
  d <- bc_dat(sd_e = 1.0, sd_n = 1.1, m_e = 41.2, m_n = 39.9)
  expect_match(bc_msg(d, baseline_chance_p = 0), "^\\[INFO\\]")
  expect_match(bc_msg(bc_dat(m_e = 43.6), baseline_chance_p = 0.05), "^\\[UNUSUAL\\]")
  expect_warning(convert_df(d, measure = "g", verbose = FALSE, flag_options = list(baseline_chance_p = 2)), "baseline_chance_p")
  o <- convert_df(d, measure = "g", verbose = FALSE)
  expect_warning(summary(o, flag_options = list(baseline_chance_p = 0.01)), "cannot reach the input-data checks")
})

test_that("the alert is about the unadjusted estimate", {
  s <- summary(convert_df(bc_dat(sd_e = 1.0, sd_n = 1.1, m_e = 41.2, m_n = 39.9), measure = "g", verbose = FALSE))
  expect_match(s$flags_crude, "more than chance gives")
  expect_no_match(s$flags_adjusted, "more than chance gives")
})

test_that("a difference that the rounding of the printed means can give is a note", {
  # 8 and 7, printed as integers, can be 7.5 and 7.49
  expect_match(bc_msg(bc_dat(m_e = 8, m_n = 7, sd_e = 3, sd_n = 3, n = c(300, 300))), "^\\[INFO\\]")
  expect_match(bc_msg(bc_dat(m_e = 8.1, m_n = 7, sd_e = 2.9, sd_n = 2.9, n = c(300, 300))), "^\\[UNUSUAL\\]")
})
